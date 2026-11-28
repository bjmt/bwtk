#include <limits.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "bigWig.h"
#include "bwCommon.h"
#ifdef BW_USE_LIBDEFLATE
#include "libdeflate.h"
#ifndef BW_DEFLATE_LEVEL
#define BW_DEFLATE_LEVEL 4
#endif
#endif

//zlib-compress len bytes of src into dst, which holds *sz bytes; *sz is set to the compressed size. Returns 0 on success.
static int bwCompress(bigWigFile_t *fp, void *dst, uLongf *sz, const void *src, uLong len) {
#ifdef BW_USE_LIBDEFLATE
    bwWriteBuffer_t *wb = fp->writeBuffer;
    size_t n;
    if(!wb->compressor) wb->compressor = libdeflate_alloc_compressor(BW_DEFLATE_LEVEL);
    if(wb->compressor) {
        n = libdeflate_zlib_compress(wb->compressor, src, len, dst, *sz);
        if(n) {
            *sz = n;
            return 0;
        }
    }
#endif
    return compress(dst, sz, src, len) != Z_OK;
}

/// @cond SKIP
struct val_t {
    uint32_t tid;
    uint32_t start;
    uint32_t nBases;
    float min, max, sum, sumsq;
    double scalar;
    struct val_t *next;
};
/// @endcond

//Create a chromList_t and attach it to a bigWigFile_t *. Returns NULL on error
//Note that chroms and lengths are duplicated, so you MUST free the input
chromList_t *bwCreateChromList(const char* const* chroms, const uint32_t *lengths, int64_t n) {
    int64_t i = 0;
    chromList_t *cl = calloc(1, sizeof(chromList_t));
    if(!cl) return NULL;

    cl->nKeys = n;
    cl->chrom = malloc(sizeof(char*)*n);
    cl->len = malloc(sizeof(uint32_t)*n);
    if(!cl->chrom) goto error;
    if(!cl->len) goto error;

    for(i=0; i<n; i++) {
        cl->len[i] = lengths[i];
        cl->chrom[i] = bwStrdup(chroms[i]);
        if(!cl->chrom[i]) goto error;
    }

    return cl;

error:
    if(i) {
        int64_t j;
        for(j=0; j<i; j++) free(cl->chrom[j]);
    }
    if(cl) {
        if(cl->chrom) free(cl->chrom);
        if(cl->len) free(cl->len);
        free(cl);
    }
    return NULL;
}

//If maxZooms == 0, then 0 is used (i.e., there are no zoom levels). If maxZooms < 0 or > 65535 then 10 is used.
//TODO allow changing bufSize and blockSize
int bwCreateHdr(bigWigFile_t *fp, int32_t maxZooms) {
    if(!fp->isWrite) return 1;
    bigWigHdr_t *hdr = calloc(1, sizeof(bigWigHdr_t));
    if(!hdr) return 2;

    hdr->version = 4;
    if(maxZooms < 0 || maxZooms > 65535) {
        hdr->nLevels = 10;
    } else {
        hdr->nLevels = maxZooms;
    }

    hdr->bufSize = 32768; //When the file is finalized this is reset if fp->writeBuffer->compressPsz is 0!
    hdr->minVal = DBL_MAX;
    hdr->maxVal = -DBL_MAX;
    fp->hdr = hdr;
    fp->writeBuffer->blockSize = 64;

    //Allocate the writeBuffer buffers
    fp->writeBuffer->compressPsz = compressBound(hdr->bufSize);
    fp->writeBuffer->compressP = malloc(fp->writeBuffer->compressPsz);
    if(!fp->writeBuffer->compressP) return 3;
    fp->writeBuffer->p = calloc(1,hdr->bufSize);
    if(!fp->writeBuffer->p) return 4;

    return 0;
}

//return 0 on success
static int writeAtPos(void *ptr, size_t sz, size_t nmemb, size_t pos, FILE *fp) {
    size_t curpos = ftell(fp);
    if(fseek(fp, pos, SEEK_SET)) return 1;
    if(fwrite(ptr, sz, nmemb, fp) != nmemb) return 2;
    if(fseek(fp, curpos, SEEK_SET)) return 3;
    return 0;
}

//We lose keySize bytes on error
static int writeChromList(FILE *fp, chromList_t *cl) {
    uint16_t k;
    uint32_t j, magic = CIRTREE_MAGIC;
    uint32_t nperblock = (cl->nKeys > 0x7FFF) ? 0x7FFF : cl->nKeys; //Items per leaf/non-leaf, there are no unsigned ints in java :(
    uint32_t nblocks, keySize = 0, valSize = 8; //In theory valSize could be optimized, in practice that'd be annoying
    uint64_t i, nonLeafEnd, leafSize, nextLeaf;
    uint8_t eight;
    int64_t i64;
    char *chrom;
    size_t l;

    if(cl->nKeys > 1073676289) {
        fprintf(stderr, "[writeChromList] Error: Currently only 1,073,676,289 contigs are supported. If you really need more then please post a request on github.\n");
        return 1;
    }
    nblocks = cl->nKeys/nperblock;
    nblocks += ((cl->nKeys % nperblock) > 0)?1:0;

    for(i64=0; i64<cl->nKeys; i64++) {
        l = strlen(cl->chrom[i64]);
        if(l>keySize) keySize = l;
    }
    l--; //We don't null terminate strings, because schiess mich tot
    chrom = calloc(keySize, sizeof(char));

    //Write the root node of a largely pointless tree
    if(fwrite(&magic, sizeof(uint32_t), 1, fp) != 1) return 1;
    if(fwrite(&nperblock, sizeof(uint32_t), 1, fp) != 1) return 2;
    if(fwrite(&keySize, sizeof(uint32_t), 1, fp) != 1) return 3;
    if(fwrite(&valSize, sizeof(uint32_t), 1, fp) != 1) return 4;
    if(fwrite(&(cl->nKeys), sizeof(uint64_t), 1, fp) != 1) return 5;

    //Padding?
    i=0;
    if(fwrite(&i, sizeof(uint64_t), 1, fp) != 1) return 6;

    //Do we need a non-leaf node?
    if(nblocks > 1) {
        eight = 0;
        if(fwrite(&eight, sizeof(uint8_t), 1, fp) != 1) return 7;
        if(fwrite(&eight, sizeof(uint8_t), 1, fp) != 1) return 8; //padding
        if(fwrite(&nblocks, sizeof(uint16_t), 1, fp) != 1) return 8;
        nonLeafEnd = ftell(fp) + nperblock * (keySize + 8);
        leafSize = nperblock * (keySize + 8) + 4;
        for(i=0; i<nblocks; i++) { //Why yes, this is pointless
            chrom = strncpy(chrom, cl->chrom[i * nperblock], keySize);
            nextLeaf = nonLeafEnd + i * leafSize;
            if(fwrite(chrom, keySize, 1, fp) != 1) return 9;
            if(fwrite(&nextLeaf, sizeof(uint64_t), 1, fp) != 1) return 10;
        }
        for(i=0; i<keySize; i++) chrom[i] = '\0';
        nextLeaf = 0;
        for(i=nblocks; i<nperblock; i++) {
            if(fwrite(chrom, keySize, 1, fp) != 1) return 9;
            if(fwrite(&nextLeaf, sizeof(uint64_t), 1, fp) != 1) return 10;
        }
    }

    //Write the leaves
    nextLeaf = 0;
    for(i=0, j=0; i<nblocks; i++) {
        eight = 1;
        if(fwrite(&eight, sizeof(uint8_t), 1, fp) != 1) return 11;
        eight = 0;
        if(fwrite(&eight, sizeof(uint8_t), 1, fp) != 1) return 12;
        if(cl->nKeys - j < nperblock) {
            k = cl->nKeys - j;
            if(fwrite(&k, sizeof(uint16_t), 1, fp) != 1) return 13;
        } else {
            if(fwrite(&nperblock, sizeof(uint16_t), 1, fp) != 1) return 13;
        }
        for(k=0; k<nperblock; k++) {
            if(j>=cl->nKeys) {
                if(chrom[0]) {
                    for(l=0; l<keySize; l++) chrom[l] = '\0';
                }
                if(fwrite(chrom, keySize, 1, fp) != 1) return 15;
                if(fwrite(&nextLeaf, sizeof(uint64_t), 1, fp) != 1) return 16;
            } else {
                chrom = strncpy(chrom, cl->chrom[j], keySize);
                if(fwrite(chrom, keySize, 1, fp) != 1) return 15;
                if(fwrite(&j, sizeof(uint32_t), 1, fp) != 1) return 16;
                if(fwrite(&(cl->len[j++]), sizeof(uint32_t), 1, fp) != 1) return 17;
            }
        }
    }

    free(chrom);
    return 0;
}

//returns 0 on success
//Still need to fill in indexOffset
int bwWriteHdr(bigWigFile_t *bw) {
    uint32_t magic = BIGWIG_MAGIC;
    uint16_t two = 4;
    FILE *fp;
    const uint8_t pbuff[58] = {0}; // 58 bytes of nothing
    const void *p = (const void *)&pbuff;
    if(!bw->isWrite) return 1;

    //The header itself, largely just reserving space...
    fp = bw->URL->x.fp;
    if(!fp) return 2;
    if(fseek(fp, 0, SEEK_SET)) return 3;
    if(fwrite(&magic, sizeof(uint32_t), 1, fp) != 1) return 4;
    if(fwrite(&two, sizeof(uint16_t), 1, fp) != 1) return 5;
    if(fwrite(p, sizeof(uint8_t), 58, fp) != 58) return 6;

    //Empty zoom headers
    if(bw->hdr->nLevels) {
        for(two=0; two<bw->hdr->nLevels; two++) {
            if(fwrite(p, sizeof(uint8_t), 24, fp) != 24) return 9;
        }
    }

    //Update summaryOffset and write an empty summary block
    bw->hdr->summaryOffset = ftell(fp);
    if(fwrite(p, sizeof(uint8_t), 40, fp) != 40) return 10;
    if(writeAtPos(&(bw->hdr->summaryOffset), sizeof(uint64_t), 1, 0x2c, fp)) return 11;

    //Write the chromosome list as a stupid freaking tree (because let's TREE ALL THE THINGS!!!)
    bw->hdr->ctOffset = ftell(fp);
    if(writeChromList(fp, bw->cl)) return 7;
    if(writeAtPos(&(bw->hdr->ctOffset), sizeof(uint64_t), 1, 0x8, fp)) return 8;

    //Update the dataOffset
    bw->hdr->dataOffset = ftell(fp);
    if(writeAtPos(&bw->hdr->dataOffset, sizeof(uint64_t), 1, 0x10, fp)) return 12;

    //Save space for the number of blocks
    if(fwrite(p, sizeof(uint8_t), 8, fp) != 8) return 13;

    return 0;
}

static int insertIndexNode(bigWigFile_t *fp, bwRTreeNode_t *leaf) {
    bwLL *l = malloc(sizeof(bwLL));
    if(!l) return 1;
    l->node = leaf;
    l->next = NULL;

    if(!fp->writeBuffer->firstIndexNode) {
        fp->writeBuffer->firstIndexNode = l;
    } else {
        fp->writeBuffer->currentIndexNode->next = l;
    }
    fp->writeBuffer->currentIndexNode = l;
    return 0;
}

//0 on success
static int appendIndexNodeEntry(bigWigFile_t *fp, uint32_t tid0, uint32_t tid1, uint32_t start, uint32_t end, uint64_t offset, uint64_t size) {
    bwLL *n = fp->writeBuffer->currentIndexNode;
    if(!n) return 1;
    if(n->node->nChildren >= fp->writeBuffer->blockSize) return 2;

    n->node->chrIdxStart[n->node->nChildren] = tid0;
    n->node->baseStart[n->node->nChildren] = start;
    n->node->chrIdxEnd[n->node->nChildren] = tid1;
    n->node->baseEnd[n->node->nChildren] = end;
    n->node->dataOffset[n->node->nChildren] = offset;
    n->node->x.size[n->node->nChildren] = size;
    n->node->nChildren++;
    return 0;
}

//Returns 0 on success
static int addIndexEntry(bigWigFile_t *fp, uint32_t tid0, uint32_t tid1, uint32_t start, uint32_t end, uint64_t offset, uint64_t size) {
    bwRTreeNode_t *node;

    if(appendIndexNodeEntry(fp, tid0, tid1, start, end, offset, size)) {
        //The last index node is full, we need to add a new one
        node = calloc(1, sizeof(bwRTreeNode_t));
        if(!node) return 1;

        //Allocate and set the fields
        node->isLeaf = 1;
        node->nChildren = 1;
        node->chrIdxStart = malloc(sizeof(uint32_t)*fp->writeBuffer->blockSize);
        if(!node->chrIdxStart) goto error;
        node->baseStart = malloc(sizeof(uint32_t)*fp->writeBuffer->blockSize);
        if(!node->baseStart) goto error;
        node->chrIdxEnd = malloc(sizeof(uint32_t)*fp->writeBuffer->blockSize);
        if(!node->chrIdxEnd) goto error;
        node->baseEnd = malloc(sizeof(uint32_t)*fp->writeBuffer->blockSize);
        if(!node->baseEnd) goto error;
        node->dataOffset = malloc(sizeof(uint64_t)*fp->writeBuffer->blockSize);
        if(!node->dataOffset) goto error;
        node->x.size = malloc(sizeof(uint64_t)*fp->writeBuffer->blockSize);
        if(!node->x.size) goto error;

        node->chrIdxStart[0] = tid0;
        node->baseStart[0] = start;
        node->chrIdxEnd[0] = tid1;
        node->baseEnd[0] = end;
        node->dataOffset[0] = offset;
        node->x.size[0] = size;

        if(insertIndexNode(fp, node)) goto error;
    }

    return 0;

error:
    if(node->chrIdxStart) free(node->chrIdxStart);
    if(node->baseStart) free(node->baseStart);
    if(node->chrIdxEnd) free(node->chrIdxEnd);
    if(node->baseEnd) free(node->baseEnd);
    if(node->dataOffset) free(node->dataOffset);
    if(node->x.size) free(node->x.size);
    return 2;
}

/*
 * TODO:
 *     The buffer size and compression sz need to be determined elsewhere (and p and compressP filled in!)
 */
static void zoomAddBlock(bigWigFile_t *fp);

static int flushBuffer(bigWigFile_t *fp) {
    bwWriteBuffer_t *wb = fp->writeBuffer;
    uLongf sz = wb->compressPsz;
    uint16_t nItems;
    if(!fp->writeBuffer->l) return 0;
    if(!wb->ltype) return 0;

    //Fill in the header
    if(!memcpy((char*)wb->p, &(wb->tid), sizeof(uint32_t))) return 1;
    if(!memcpy((char*)wb->p+4, &(wb->start), sizeof(uint32_t))) return 2;
    if(!memcpy((char*)wb->p+8, &(wb->end), sizeof(uint32_t))) return 3;
    if(!memcpy((char*)wb->p+12, &(wb->step), sizeof(uint32_t))) return 4;
    if(!memcpy((char*)wb->p+16, &(wb->span), sizeof(uint32_t))) return 5;
    if(!memcpy((char*)wb->p+20, &(wb->ltype), sizeof(uint8_t))) return 6;
    //1 byte padding
    //Determine the number of items
    switch(wb->ltype) {
    case 1:
        nItems = (wb->l-24)/12;
        break;
    case 2:
        nItems = (wb->l-24)/8;
        break;
    case 3:
        nItems = (wb->l-24)/4;
        break;
    default:
        return 7;
    }
    if(!memcpy((char*)wb->p+22, &nItems, sizeof(uint16_t))) return 8;

    if(fp->hdr->nLevels) zoomAddBlock(fp);

    if(sz) {
        //compress
        if(bwCompress(fp, wb->compressP, &sz, wb->p, wb->l)) return 9;

        //write the data to disk
        if(fwrite(wb->compressP, sizeof(uint8_t), sz, fp->URL->x.fp) != sz) return 10;
    } else {
        sz = wb->l;
        if(fwrite(wb->p, sizeof(uint8_t), wb->l, fp->URL->x.fp) != wb->l) return 10;
    }

    //Add an entry into the index
    if(addIndexEntry(fp, wb->tid, wb->tid, wb->start, wb->end, bwTell(fp)-sz, sz)) return 11;

    wb->nBlocks++;
    wb->l = 24;
    return 0;
}

static void updateStats(bigWigFile_t *fp, uint32_t span, float val) {
    //Not "else if": the first value is both the min and the max so far
    if(val < fp->hdr->minVal) fp->hdr->minVal = val;
    if(val > fp->hdr->maxVal) fp->hdr->maxVal = val;
    fp->hdr->nBasesCovered += span;
    fp->hdr->sumData += span*val;
    fp->hdr->sumSquared += span*pow(val,2);

    fp->writeBuffer->nEntries++;
    fp->writeBuffer->runningWidthSum += span;
}

//12 bytes per entry
int bwAddIntervals(bigWigFile_t *fp, const char* const* chrom, const uint32_t *start, const uint32_t *end, const float *values, uint32_t n) {
    uint32_t tid = 0, i;
    const char *lastChrom = NULL;
    bwWriteBuffer_t *wb = fp->writeBuffer;
    if(!n) return 0; //Not an error per se
    if(!fp->isWrite) return 1;
    if(!wb) return 2;

    //Flush if needed
    if(wb->ltype != 1) if(flushBuffer(fp)) return 3;
    if(wb->l+36 > fp->hdr->bufSize) if(flushBuffer(fp)) return 4;
    lastChrom = chrom[0];
    tid = bwGetTid(fp, chrom[0]);
    if(tid == (uint32_t) -1) return 5;
    if(tid != wb->tid) {
        if(flushBuffer(fp)) return 6;
        wb->tid = tid;
        wb->start = start[0];
        wb->end = end[0];
    }

    //Ensure that everything is set correctly
    wb->ltype = 1;
    if(wb->l <= 24) {
        wb->start = start[0];
        wb->span = 0;
        wb->step = 0;
    }
    if(!memcpy((char*)wb->p+wb->l, start, sizeof(uint32_t))) return 7;
    if(!memcpy((char*)wb->p+wb->l+4, end, sizeof(uint32_t))) return 8;
    if(!memcpy((char*)wb->p+wb->l+8, values, sizeof(float))) return 9;
    updateStats(fp, end[0]-start[0], values[0]);
    wb->l += 12;

    for(i=1; i<n; i++) {
        if(strcmp(chrom[i],lastChrom) != 0) {
            wb->end = end[i-1];
            flushBuffer(fp);
            lastChrom = chrom[i];
            tid = bwGetTid(fp, chrom[i]);
            if(tid == (uint32_t) -1) return 10;
            wb->tid = tid;
            wb->start = start[i];
        }
        if(wb->l+12 > fp->hdr->bufSize) { //12 bytes/entry
            wb->end = end[i-1];
            flushBuffer(fp);
            wb->start = start[i];
        }
        if(!memcpy((char*)wb->p+wb->l, &(start[i]), sizeof(uint32_t))) return 11;
        if(!memcpy((char*)wb->p+wb->l+4, &(end[i]), sizeof(uint32_t))) return 12;
        if(!memcpy((char*)wb->p+wb->l+8, &(values[i]), sizeof(float))) return 13;
        updateStats(fp, end[i]-start[i], values[i]);
        wb->l += 12;
    }
    wb->end = end[i-1];

    return 0;
}

int bwAppendIntervals(bigWigFile_t *fp, const uint32_t *start, const uint32_t *end, const float *values, uint32_t n) {
    uint32_t i;
    bwWriteBuffer_t *wb = fp->writeBuffer;
    if(!n) return 0;
    if(!fp->isWrite) return 1;
    if(!wb) return 2;
    if(wb->ltype != 1) return 3;

    for(i=0; i<n; i++) {
        if(wb->l+12 > fp->hdr->bufSize) {
            if(i>0) { //otherwise it's already set
                wb->end = end[i-1];
            }
            flushBuffer(fp);
            wb->start = start[i];
        }
        if(!memcpy((char*)wb->p+wb->l, &(start[i]), sizeof(uint32_t))) return 4;
        if(!memcpy((char*)wb->p+wb->l+4, &(end[i]), sizeof(uint32_t))) return 5;
        if(!memcpy((char*)wb->p+wb->l+8, &(values[i]), sizeof(float))) return 6;
        updateStats(fp, end[i]-start[i], values[i]);
        wb->l += 12;
    }
    wb->end = end[i-1];

    return 0;
}

//8 bytes per entry
int bwAddIntervalSpans(bigWigFile_t *fp, const char *chrom, const uint32_t *start, uint32_t span, const float *values, uint32_t n) {
    uint32_t i, tid;
    bwWriteBuffer_t *wb = fp->writeBuffer;
    if(!n) return 0;
    if(!fp->isWrite) return 1;
    if(!wb) return 2;
    if(wb->ltype != 2) if(flushBuffer(fp)) return 3;
    if(flushBuffer(fp)) return 4;

    tid = bwGetTid(fp, chrom);
    if(tid == (uint32_t) -1) return 5;
    wb->tid = tid;
    wb->start = start[0];
    wb->step = 0;
    wb->span = span;
    wb->ltype = 2;

    for(i=0; i<n; i++) {
        if(wb->l + 8 >= fp->hdr->bufSize) { //8 bytes/entry
            if(i) wb->end = start[i-1]+span;
            flushBuffer(fp);
            wb->start = start[i];
        }
        if(!memcpy((char*)wb->p+wb->l, &(start[i]), sizeof(uint32_t))) return 5;
        if(!memcpy((char*)wb->p+wb->l+4, &(values[i]), sizeof(float))) return 6;
        updateStats(fp, span, values[i]);
        wb->l += 8;
    }
    wb->end = start[n-1] + span;

    return 0;
}

int bwAppendIntervalSpans(bigWigFile_t *fp, const uint32_t *start, const float *values, uint32_t n) {
    uint32_t i;
    bwWriteBuffer_t *wb = fp->writeBuffer;
    if(!n) return 0;
    if(!fp->isWrite) return 1;
    if(!wb) return 2;
    if(wb->ltype != 2) return 3;

    for(i=0; i<n; i++) {
        if(wb->l + 8 >= fp->hdr->bufSize) {
            if(i) wb->end = start[i-1]+wb->span;
            flushBuffer(fp);
            wb->start = start[i];
        }
        if(!memcpy((char*)wb->p+wb->l, &(start[i]), sizeof(uint32_t))) return 4;
        if(!memcpy((char*)wb->p+wb->l+4, &(values[i]), sizeof(float))) return 5;
        updateStats(fp, wb->span, values[i]);
        wb->l += 8;
    }
    wb->end = start[n-1] + wb->span;

    return 0;
}

//4 bytes per entry
int bwAddIntervalSpanSteps(bigWigFile_t *fp, const char *chrom, uint32_t start, uint32_t span, uint32_t step, const float *values, uint32_t n) {
    uint32_t i, tid;
    bwWriteBuffer_t *wb = fp->writeBuffer;
    if(!n) return 0;
    if(!fp->isWrite) return 1;
    if(!wb) return 2;
    if(wb->ltype != 3) flushBuffer(fp);
    if(flushBuffer(fp)) return 3;

    tid = bwGetTid(fp, chrom);
    if(tid == (uint32_t) -1) return 4;
    wb->tid = tid;
    wb->start = start;
    wb->step = step;
    wb->span = span;
    wb->ltype = 3;

    for(i=0; i<n; i++) {
        if(wb->l + 4 >= fp->hdr->bufSize) {
            wb->end = wb->start + ((wb->l-24)>>2) * step;
            flushBuffer(fp);
            wb->start = wb->end;
        }
        if(!memcpy((char*)wb->p+wb->l, &(values[i]), sizeof(float))) return 5;
        updateStats(fp, wb->span, values[i]);
        wb->l += 4;
    }
    wb->end = wb->start + ((wb->l-24)>>2) * step;

    return 0;
}

int bwAppendIntervalSpanSteps(bigWigFile_t *fp, const float *values, uint32_t n) {
    uint32_t i;
    bwWriteBuffer_t *wb = fp->writeBuffer;
    if(!n) return 0;
    if(!fp->isWrite) return 1;
    if(!wb) return 2;
    if(wb->ltype != 3) return 3;

    for(i=0; i<n; i++) {
        if(wb->l + 4 >= fp->hdr->bufSize) {
            wb->end = wb->start + ((wb->l-24)>>2) * wb->step;
            flushBuffer(fp);
            wb->start = wb->end;
        }
        if(!memcpy((char*)wb->p+wb->l, &(values[i]), sizeof(float))) return 4;
        updateStats(fp, wb->span, values[i]);
        wb->l += 4;
    }
    wb->end = wb->start + ((wb->l-24)>>2) * wb->step;

    return 0;
}

//0 on success
int writeSummary(bigWigFile_t *fp) {
    if(writeAtPos(&(fp->hdr->nBasesCovered), sizeof(uint64_t), 1, fp->hdr->summaryOffset, fp->URL->x.fp)) return 1;
    if(writeAtPos(&(fp->hdr->minVal), sizeof(double), 1, fp->hdr->summaryOffset+8, fp->URL->x.fp)) return 2;
    if(writeAtPos(&(fp->hdr->maxVal), sizeof(double), 1, fp->hdr->summaryOffset+16, fp->URL->x.fp)) return 3;
    if(writeAtPos(&(fp->hdr->sumData), sizeof(double), 1, fp->hdr->summaryOffset+24, fp->URL->x.fp)) return 4;
    if(writeAtPos(&(fp->hdr->sumSquared), sizeof(double), 1, fp->hdr->summaryOffset+32, fp->URL->x.fp)) return 5;
    return 0;
}

static bwRTreeNode_t *makeEmptyNode(uint32_t blockSize) {
    bwRTreeNode_t *n = calloc(1, sizeof(bwRTreeNode_t));
    if(!n) return NULL;

    n->chrIdxStart = malloc(blockSize*sizeof(uint32_t));
    if(!n->chrIdxStart) goto error;
    n->baseStart = malloc(blockSize*sizeof(uint32_t));
    if(!n->baseStart) goto error;
    n->chrIdxEnd = malloc(blockSize*sizeof(uint32_t));
    if(!n->chrIdxEnd) goto error;
    n->baseEnd = malloc(blockSize*sizeof(uint32_t));
    if(!n->baseEnd) goto error;
    n->dataOffset = calloc(blockSize,sizeof(uint64_t)); //This MUST be 0 for node writing!
    if(!n->dataOffset) goto error;
    n->x.child = malloc(blockSize*sizeof(uint64_t));
    if(!n->x.child) goto error;

    return n;

error:
    if(n->chrIdxStart) free(n->chrIdxStart);
    if(n->baseStart) free(n->baseStart);
    if(n->chrIdxEnd) free(n->chrIdxEnd);
    if(n->baseEnd) free(n->baseEnd);
    if(n->dataOffset) free(n->dataOffset);
    if(n->x.child) free(n->x.child);
    free(n);
    return NULL;
}

//Returns 0 on success. This doesn't attempt to clean up!
static bwRTreeNode_t *addLeaves(bwLL **ll, uint64_t *sz, uint64_t toProcess, uint32_t blockSize) {
    uint32_t i;
    uint64_t foo;
    bwRTreeNode_t *n = makeEmptyNode(blockSize);
    if(!n) return NULL;

    if(toProcess <= blockSize) {
        for(i=0; i<toProcess; i++) {
            n->chrIdxStart[i] = (*ll)->node->chrIdxStart[0];
            n->baseStart[i] = (*ll)->node->baseStart[0];
            n->chrIdxEnd[i] = (*ll)->node->chrIdxEnd[(*ll)->node->nChildren-1];
            n->baseEnd[i] = (*ll)->node->baseEnd[(*ll)->node->nChildren-1];
            n->x.child[i] = (*ll)->node;
            *sz += 4 + 32*(*ll)->node->nChildren;
            *ll = (*ll)->next;
            n->nChildren++;
        }
    } else {
        for(i=0; i<blockSize; i++) {
            foo = ceil(((double) toProcess)/((double) blockSize-i));
            if(!ll) break;
            n->x.child[i] = addLeaves(ll, sz, foo, blockSize);
            if(!n->x.child[i]) goto error;
            n->chrIdxStart[i] = n->x.child[i]->chrIdxStart[0];
            n->baseStart[i] = n->x.child[i]->baseStart[0];
            n->chrIdxEnd[i] = n->x.child[i]->chrIdxEnd[n->x.child[i]->nChildren-1];
            n->baseEnd[i] = n->x.child[i]->baseEnd[n->x.child[i]->nChildren-1];
            n->nChildren++;
            toProcess -= foo;
        }
    }

    *sz += 4 + 24*n->nChildren;
    return n;

error:
    bwDestroyIndexNode(n);
    return NULL;
}

//Returns 1 on error
int writeIndexTreeNode(FILE *fp, bwRTreeNode_t *n, uint8_t *wrote, int level) {
    uint8_t one = 0;
    uint32_t i, j, vector[6] = {0, 0, 0, 0, 0, 0}; //The last 8 bytes are left as 0

    if(n->isLeaf) return 0;

    for(i=0; i<n->nChildren; i++) {
        if(n->dataOffset[i]) { //traverse into child
            if(n->isLeaf) return 0; //Only write leaves once!
            if(writeIndexTreeNode(fp, n->x.child[i], wrote, level+1)) return 1;
        } else {
            n->dataOffset[i] = ftell(fp);
            if(fwrite(&(n->x.child[i]->isLeaf), sizeof(uint8_t), 1, fp) != 1) return 1;
            if(fwrite(&one, sizeof(uint8_t), 1, fp) != 1) return 1; //one byte of padding
            if(fwrite(&(n->x.child[i]->nChildren), sizeof(uint16_t), 1, fp) != 1) return 1;
            for(j=0; j<n->x.child[i]->nChildren; j++) {
                vector[0] = n->x.child[i]->chrIdxStart[j];
                vector[1] = n->x.child[i]->baseStart[j];
                vector[2] = n->x.child[i]->chrIdxEnd[j];
                vector[3] = n->x.child[i]->baseEnd[j];
                if(n->x.child[i]->isLeaf) {
                    //Include the offset and size
                    if(fwrite(vector, sizeof(uint32_t), 4, fp) != 4) return 1;
                    if(fwrite(&(n->x.child[i]->dataOffset[j]), sizeof(uint64_t), 1, fp) != 1) return 1;
                    if(fwrite(&(n->x.child[i]->x.size[j]), sizeof(uint64_t), 1, fp) != 1) return 1;
                } else {
                    if(fwrite(vector, sizeof(uint32_t), 6, fp) != 6) return 1;
                }
            }
            *wrote = 1;
        }
    }

    return 0;
}

//returns 1 on success
int writeIndexOffsets(FILE *fp, bwRTreeNode_t *n, uint64_t offset) {
    uint32_t i;

    if(n->isLeaf) return 0;
    for(i=0; i<n->nChildren; i++) {
        if(writeIndexOffsets(fp, n->x.child[i], n->dataOffset[i])) return 1;
        if(writeAtPos(&(n->dataOffset[i]), sizeof(uint64_t), 1, offset+20+24*i, fp)) return 2;
    }
    return 0;
}

//Returns 0 on success
int writeIndexTree(bigWigFile_t *fp) {
    uint64_t offset;
    uint8_t wrote = 0;
    int rv;

    while((rv = writeIndexTreeNode(fp->URL->x.fp, fp->idx->root, &wrote, 0)) == 0) {
        if(!wrote) break;
        wrote = 0;
    }

    if(rv || wrote) return 1;

    //Save the file position
    offset = bwTell(fp);

    //Write the offsets
    if(writeIndexOffsets(fp->URL->x.fp, fp->idx->root, fp->idx->rootOffset)) return 2;

    //Move the file pointer back to the end
    bwSetPos(fp, offset);

    return 0;
}

//Returns 0 on success. The original state SHOULD be preserved on error
/// @cond SKIP
struct bwIndexEntry_t {
    uint32_t tid0, start, tid1, end;
    uint64_t offset, size;
};
/// @endcond

static int cmpIndexEntry(const void *a, const void *b) {
    const struct bwIndexEntry_t *x = a, *y = b;
    if(x->tid0 != y->tid0) return x->tid0 < y->tid0 ? -1 : 1;
    if(x->start != y->start) return x->start < y->start ? -1 : 1;
    if(x->offset != y->offset) return x->offset < y->offset ? -1 : 1;
    return 0;
}

//The R-tree needs the data blocks sorted, but they're indexed in the order written (e.g. chromosomes in another order than the chromosome list), so sort if needed. Returns 0 on success.
static int sortIndexEntries(bigWigFile_t *fp) {
    bwLL *ll;
    bwRTreeNode_t *node;
    struct bwIndexEntry_t *e;
    uint64_t n = 0, i;
    uint32_t j, lastTid = 0, lastStart = 0;
    int sorted = 1;

    for(ll = fp->writeBuffer->firstIndexNode; ll; ll = ll->next) {
        node = ll->node;
        for(j=0; j<node->nChildren; j++, n++) {
            if(n && (node->chrIdxStart[j] < lastTid || (node->chrIdxStart[j] == lastTid && node->baseStart[j] < lastStart))) sorted = 0;
            lastTid = node->chrIdxStart[j];
            lastStart = node->baseStart[j];
        }
    }
    if(sorted) return 0;

    e = malloc(n * sizeof(struct bwIndexEntry_t));
    if(!e) return 1;
    for(i = 0, ll = fp->writeBuffer->firstIndexNode; ll; ll = ll->next) {
        node = ll->node;
        for(j=0; j<node->nChildren; j++, i++) {
            e[i].tid0 = node->chrIdxStart[j];
            e[i].start = node->baseStart[j];
            e[i].tid1 = node->chrIdxEnd[j];
            e[i].end = node->baseEnd[j];
            e[i].offset = node->dataOffset[j];
            e[i].size = node->x.size[j];
        }
    }
    qsort(e, n, sizeof(struct bwIndexEntry_t), cmpIndexEntry);
    for(i = 0, ll = fp->writeBuffer->firstIndexNode; ll; ll = ll->next) {
        node = ll->node;
        for(j=0; j<node->nChildren; j++, i++) {
            node->chrIdxStart[j] = e[i].tid0;
            node->baseStart[j] = e[i].start;
            node->chrIdxEnd[j] = e[i].tid1;
            node->baseEnd[j] = e[i].end;
            node->dataOffset[j] = e[i].offset;
            node->x.size[j] = e[i].size;
        }
    }
    free(e);
    return 0;
}

int writeIndex(bigWigFile_t *fp) {
    uint32_t four = IDX_MAGIC;
    uint64_t idxSize = 0, foo;
    uint8_t one = 0;
    uint32_t i, vector[6] = {0, 0, 0, 0, 0, 0}; //The last 8 bytes are left as 0
    bwLL *ll = fp->writeBuffer->firstIndexNode, *p;
    bwRTreeNode_t *root = NULL;

    if(!fp->writeBuffer->nBlocks) return 0;
    fp->idx = malloc(sizeof(bwRTree_t));
    if(!fp->idx) return 2;
    fp->idx->root = root;

    //Update the file header to indicate the proper index position
    foo = bwTell(fp);
    if(writeAtPos(&foo, sizeof(uint64_t), 1, 0x18, fp->URL->x.fp)) return 3;

    if(sortIndexEntries(fp)) return 4;

    //Make the tree
    if(ll == fp->writeBuffer->currentIndexNode) {
        root = ll->node;
        idxSize = 4 + 24*root->nChildren;
    } else {
        root = addLeaves(&ll, &idxSize, ceil(((double)fp->writeBuffer->nBlocks)/fp->writeBuffer->blockSize), fp->writeBuffer->blockSize);
    }
    if(!root) return 4;
    fp->idx->root = root;

    ll = fp->writeBuffer->firstIndexNode;
    while(ll) {
        p = ll->next;
        free(ll);
        ll=p;
    }

    //write the header
    if(fwrite(&four, sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 5;
    if(fwrite(&(fp->writeBuffer->blockSize), sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 6;
    if(fwrite(&(fp->writeBuffer->nBlocks), sizeof(uint64_t), 1, fp->URL->x.fp) != 1) return 7;
    if(fwrite(&(root->chrIdxStart[0]), sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 8;
    if(fwrite(&(root->baseStart[0]), sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 9;
    if(fwrite(&(root->chrIdxEnd[root->nChildren-1]), sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 10;
    if(fwrite(&(root->baseEnd[root->nChildren-1]), sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 11;
    if(fwrite(&idxSize, sizeof(uint64_t), 1, fp->URL->x.fp) != 1) return 12;
    four = 1;
    if(fwrite(&four, sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 13;
    four = 0;
    if(fwrite(&four, sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 14; //padding
    fp->idx->rootOffset = bwTell(fp);

    //Write the root node, since writeIndexTree writes the children and fills in the offset
    if(fwrite(&(root->isLeaf), sizeof(uint8_t), 1, fp->URL->x.fp) != 1) return 16;
    if(fwrite(&one, sizeof(uint8_t), 1, fp->URL->x.fp) != 1) return 17; //one byte of padding
    if(fwrite(&(root->nChildren), sizeof(uint16_t), 1, fp->URL->x.fp) != 1) return 18;
    for(i=0; i<root->nChildren; i++) {
        vector[0] = root->chrIdxStart[i];
        vector[1] = root->baseStart[i];
        vector[2] = root->chrIdxEnd[i];
        vector[3] = root->baseEnd[i];
        if(root->isLeaf) {
            //Include the offset and size
            if(fwrite(vector, sizeof(uint32_t), 4, fp->URL->x.fp) != 4) return 19;
            if(fwrite(&(root->dataOffset[i]), sizeof(uint64_t), 1, fp->URL->x.fp) != 1) return 20;
            if(fwrite(&(root->x.size[i]), sizeof(uint64_t), 1, fp->URL->x.fp) != 1) return 21;
        } else {
            root->dataOffset[i] = 0; //FIXME: Something upstream is setting this to impossible values (e.g., 0x21?!?!?)
            if(fwrite(vector, sizeof(uint32_t), 6, fp->URL->x.fp) != 6) return 22;
        }
    }

    //Write each level
    if(writeIndexTree(fp)) return 23;

    return 0;
}

//Data blocks kept uncompressed until the zoom sizes are picked from the mean interval width so far.
#define ZOOM_HOLD_BLOCKS 64
//Coarser levels built beyond the requested number, in case the mean width grows after the sizes are picked.
#define ZOOM_SPARE_LEVELS 4

/// @cond SKIP
//Zoom levels are built while the data is written: level 0 from each data block, every other level from the one below it.
struct bwZoomBuilder_t {
    int state; //0: holding blocks, 1: building, 2: give up and read the data back in bwFinalize()
    uint32_t nWanted; //The number of zoom levels requested
    uint32_t first; //The first built level that gets written
    uint32_t nHeld, fed, lastTid, lastStart;
    void *held[ZOOM_HOLD_BLOCKS];
    double *sum, *sumsq; //Of the last record of each level
};
/// @endcond

void bwDestroyZoomBuilder(bwWriteBuffer_t *wb) {
    struct bwZoomBuilder_t *z = wb->zoom;
    uint32_t i;
    if(!z) return;
    for(i=0; i<z->nHeld; i++) free(z->held[i]);
    free(z->sum);
    free(z->sumsq);
    free(z);
    wb->zoom = NULL;
}

//The first zoom level's size (16x the mean interval width, at least 10, at most the largest chromosome), or 0 for no zoom levels
static uint32_t zoomBaseSize(bigWigFile_t *fp) {
    uint32_t zoom = 10, maxZoom = 0;
    double mean;
    int64_t i;
    if(!fp->writeBuffer->nEntries) return 0;
    mean = ((double) fp->writeBuffer->runningWidthSum)/(fp->writeBuffer->nEntries);
    //N.B., we must ALWAYS check that the zoom doesn't overflow a uint32_t!
    if(mean >= 268435456.0) return 0;
    if(16*(uint32_t) mean > zoom) zoom = 16*(uint32_t) mean;
    //There's no point in having a zoom level larger than the largest chromosome
    for(i=0; i<fp->cl->nKeys; i++) {
        if(fp->cl->len[i] > maxZoom) maxZoom = fp->cl->len[i];
    }
    if(zoom > maxZoom) zoom = maxZoom;
    return zoom;
}

//Free everything made by makeZoomLevels()
static void freeZoomLevels(bigWigFile_t *fp) {
    bwWriteBuffer_t *wb = fp->writeBuffer;
    bwZoomBuffer_t *zb, *next;
    uint32_t i;
    if(wb->firstZoomBuffer) {
        for(i=0; i<fp->hdr->nLevels; i++) {
            for(zb = wb->firstZoomBuffer[i]; zb; zb = next) {
                next = zb->next;
                free(zb->p);
                free(zb);
            }
        }
        free(wb->firstZoomBuffer);
    }
    free(wb->lastZoomBuffer);
    free(wb->nNodes);
    wb->firstZoomBuffer = wb->lastZoomBuffer = NULL;
    wb->nNodes = NULL;
    if(fp->hdr->zoomHdrs) {
        free(fp->hdr->zoomHdrs->level);
        free(fp->hdr->zoomHdrs->dataOffset);
        free(fp->hdr->zoomHdrs->indexOffset);
        if(fp->hdr->zoomHdrs->idx) {
            for(i=0; i<fp->hdr->nLevels; i++) {
                if(fp->hdr->zoomHdrs->idx[i]) bwDestroyIndex(fp->hdr->zoomHdrs->idx[i]);
            }
            free(fp->hdr->zoomHdrs->idx);
        }
        free(fp->hdr->zoomHdrs);
        fp->hdr->zoomHdrs = NULL;
    }
    fp->hdr->nLevels = 0;
    if(wb->zoom) {
        free(wb->zoom->sum);
        free(wb->zoom->sumsq);
        wb->zoom->sum = wb->zoom->sumsq = NULL;
    }
}

//Set up to nWanted zoom levels, each 4x the size of the last, starting at zoom. Returns 0 on success.
static int makeZoomLevels(bigWigFile_t *fp, uint32_t zoom, uint32_t nWanted) {
    uint32_t i, multiplier = 4, maxZoom = 0;
    uint16_t nLevels = 0;
    bwWriteBuffer_t *wb = fp->writeBuffer;

    if(nWanted > 65535) nWanted = 65535;
    fp->hdr->zoomHdrs = calloc(1, sizeof(bwZoomHdr_t));
    if(!fp->hdr->zoomHdrs) return 1;
    fp->hdr->zoomHdrs->level = malloc(nWanted * sizeof(uint32_t));
    fp->hdr->zoomHdrs->dataOffset = calloc(nWanted, sizeof(uint64_t));
    fp->hdr->zoomHdrs->indexOffset = calloc(nWanted, sizeof(uint64_t));
    fp->hdr->zoomHdrs->idx = calloc(nWanted, sizeof(bwRTree_t*));
    if(!fp->hdr->zoomHdrs->level || !fp->hdr->zoomHdrs->dataOffset || !fp->hdr->zoomHdrs->indexOffset || !fp->hdr->zoomHdrs->idx) goto error;

    for(i=0; i<fp->cl->nKeys; i++) {
        if(fp->cl->len[i] > maxZoom) maxZoom = fp->cl->len[i];
    }
    for(i=0; i<nWanted; i++) {
        if(zoom > maxZoom) break; //prevent absurdly large zoom levels
        fp->hdr->zoomHdrs->level[i] = zoom;
        nLevels++;
        if(((uint32_t)-1)/multiplier < zoom) break;
        zoom *= multiplier;
    }
    fp->hdr->nLevels = nLevels;

    wb->firstZoomBuffer = calloc(nLevels, sizeof(bwZoomBuffer_t*));
    wb->lastZoomBuffer = calloc(nLevels, sizeof(bwZoomBuffer_t*));
    wb->nNodes = calloc(nLevels, sizeof(uint64_t));
    if(!wb->firstZoomBuffer || !wb->lastZoomBuffer || !wb->nNodes) goto error;

    for(i=0; i<nLevels; i++) {
        wb->firstZoomBuffer[i] = calloc(1, sizeof(bwZoomBuffer_t));
        if(!wb->firstZoomBuffer[i]) goto error;
        wb->firstZoomBuffer[i]->p = calloc(fp->hdr->bufSize/32, 32);
        if(!wb->firstZoomBuffer[i]->p) goto error;
        wb->firstZoomBuffer[i]->m = fp->hdr->bufSize;
        ((uint32_t*)wb->firstZoomBuffer[i]->p)[2] = fp->hdr->zoomHdrs->level[i];
        if(fp->hdr->zoomHdrs->level[i] > fp->cl->len[0]) ((uint32_t*)wb->firstZoomBuffer[i]->p)[2] = fp->cl->len[0];
        wb->lastZoomBuffer[i] = wb->firstZoomBuffer[i];
    }
    if(wb->zoom) {
        wb->zoom->sum = calloc(nLevels, sizeof(double));
        wb->zoom->sumsq = calloc(nLevels, sizeof(double));
        if(!wb->zoom->sum || !wb->zoom->sumsq) goto error;
    }

    return 0;

error:
    freeZoomLevels(fp);
    return 1;
}

//Given an interval start, calculate the next one at a zoom level
void nextPos(bigWigFile_t *fp, uint32_t size, uint32_t *pos, uint32_t desiredTid) {
    uint32_t *tid = pos;
    uint32_t *start = pos+1;
    uint32_t *end = pos+2;
    *start += size;
    if(*start >= fp->cl->len[*tid]) {
        (*start) = 0;
        (*tid)++;
    }

    //prevent needless iteration when changing chromosomes
    if(*tid < desiredTid) {
        *tid = desiredTid;
        *start = 0;
    }

    (*end) = *start+size;
    if(*end > fp->cl->len[*tid]) (*end) = fp->cl->len[*tid];
}

//Return the number of bases two intervals overlap
uint32_t overlapsInterval(uint32_t tid0, uint32_t start0, uint32_t end0, uint32_t tid1, uint32_t start1, uint32_t end1) {
    if(tid0 != tid1) return 0;
    if(end0 <= start1) return 0;
    if(end1 <= start0) return 0;
    if(end0 <= end1) {
        if(start1 > start0) return end0-start1;
        return end0-start0;
    } else {
        if(start1 > start0) return end1-start1;
        return end1-start0;
    }
}

//Returns the number of bases of the interval written
uint32_t updateInterval(bigWigFile_t *fp, bwZoomBuffer_t *buffer, double *sum, double *sumsq, uint32_t size, uint32_t tid, uint32_t start, uint32_t end, float value) {
    uint32_t *p2, rv = 0, offset = 0;
    float *fp2;
    if(!buffer) return 0;
    p2 = (uint32_t*) buffer->p;
    fp2 = (float*) p2;

    //Make sure that we don't overflow a uint32_t by adding some huge value to start
    if(start + size < start) size = ((uint32_t) -1) - start;

    if(buffer->l) {
        offset = buffer->l/32;
    } else {
        p2[0] = tid;
        p2[1] = start;
        if(start+size < end) p2[2] = start+size;
        else p2[2] = end;
    }

    //Do we have any overlap with the previously added interval?
    if(offset) {
        rv = overlapsInterval(p2[8*(offset-1)], p2[8*(offset-1)+1], p2[8*(offset-1)+1] + size, tid, start, end);
        if(rv) {
            p2[8*(offset-1)+2] = start + rv;
            p2[8*(offset-1)+3] += rv;
            if(fp2[8*(offset-1)+4] > value) fp2[8*(offset-1)+4] = value;
            if(fp2[8*(offset-1)+5] < value) fp2[8*(offset-1)+5] = value;
            *sum += rv*value;
            *sumsq += rv*pow(value, 2.0);
            return rv;
        } else {
            fp2[8*(offset-1)+6] = *sum;
            fp2[8*(offset-1)+7] = *sumsq;
            *sum = 0.0;
            *sumsq = 0.0;
        }
    }

    //Check for space only after finishing the previous entry, otherwise a full buffer's last entry is never finished
    if(buffer->l+32 >= buffer->m) return 0;

    //If we move to a new interval then skip iterating over a bunch of obviously non-overlapping intervals
    if(offset && p2[8*offset+2] == 0) {
        p2[8*offset] = tid;
        p2[8*offset+1] = start;
        if(start+size < end) p2[8*offset+2] = start+size;
        else p2[8*offset+2] = end;
        //nextPos(fp, size, p2+8*offset, tid); //We can actually skip uncovered intervals
    }

    //Add a new entry
    while(!(rv = overlapsInterval(p2[8*offset], p2[8*offset+1], p2[8*offset+1] + size, tid, start, end))) {
        p2[8*offset] = tid;
        p2[8*offset+1] = start;
        if(start+size < end) p2[8*offset+2] = start+size;
        else p2[8*offset+2] = end;
        //nextPos(fp, size, p2+8*offset, tid);
    }
    p2[8*offset+3] = rv;
    fp2[8*offset+4] = value; //min
    fp2[8*offset+5] = value; //max
    *sum += rv * value;
    *sumsq += rv * pow(value,2.0);
    buffer->l += 32;
    return rv;
}

//Compress a finished zoom buffer in place so only the compressed block stays in memory. Returns 0 on success.
static int compressZoomBuffer(bigWigFile_t *fp, bwZoomBuffer_t *zb) {
    uLongf sz = fp->writeBuffer->compressPsz;
    uint32_t *p = (uint32_t*) zb->p, last;
    void *c;
    if(!zb->m) return 0; //Already compressed
    if(zb->l < 32) return 1;

    last = (zb->l - 32)>>2;
    zb->tid0 = p[0];
    zb->start0 = p[1];
    zb->tid1 = p[last];
    zb->end1 = p[last+2];

    if(bwCompress(fp, fp->writeBuffer->compressP, &sz, zb->p, zb->l)) return 2;
    c = malloc(sz);
    if(!c) return 3;
    memcpy(c, fp->writeBuffer->compressP, sz);
    free(zb->p);
    zb->p = c;
    zb->l = sz;
    zb->m = 0;
    return 0;
}

static int finishZoomBuffer(bigWigFile_t *fp, uint32_t k, bwZoomBuffer_t *zb);

//Add a finished record of level k-1 to level k (it's never split, so a record can end up a bit shorter than the zoom size). Returns 0 on success.
static int zoomAddRecord(bigWigFile_t *fp, uint32_t k, const uint32_t *rec) {
    bwWriteBuffer_t *wb = fp->writeBuffer;
    struct bwZoomBuilder_t *z = wb->zoom;
    bwZoomBuffer_t *zb = wb->lastZoomBuffer[k], *nb;
    const float *recf = (const float*) rec;
    uint32_t *r;
    float *rf;

    if(zb->l >= 32) {
        r = (uint32_t*) zb->p + 8*(zb->l/32-1);
        rf = (float*) r;
        if(r[0] == rec[0] && rec[2] <= (uint64_t) r[1] + fp->hdr->zoomHdrs->level[k]) {
            r[2] = rec[2];
            r[3] += rec[3];
            if(rf[4] > recf[4]) rf[4] = recf[4];
            if(rf[5] < recf[5]) rf[5] = recf[5];
            z->sum[k] += recf[6];
            z->sumsq[k] += recf[7];
            return 0;
        }
        rf[6] = z->sum[k];
        rf[7] = z->sumsq[k];
        if(zb->l + 32 > zb->m) {
            nb = calloc(1, sizeof(bwZoomBuffer_t));
            if(!nb) return 1;
            nb->m = fp->hdr->bufSize;
            nb->p = malloc(nb->m);
            if(!nb->p || finishZoomBuffer(fp, k, zb)) {
                free(nb->p);
                free(nb);
                return 1;
            }
            zb->next = nb;
            wb->lastZoomBuffer[k] = zb = nb;
            wb->nNodes[k]++;
        }
    }
    memcpy((char*) zb->p + zb->l, rec, 32);
    z->sum[k] = recf[6];
    z->sumsq[k] = recf[7];
    zb->l += 32;
    return 0;
}

//A level k buffer is full: add its records to level k+1, then compress it. Returns 0 on success.
static int finishZoomBuffer(bigWigFile_t *fp, uint32_t k, bwZoomBuffer_t *zb) {
    uint32_t i;
    if(k+1 < fp->hdr->nLevels) {
        for(i=0; i+32 <= zb->l; i+=32) {
            if(zoomAddRecord(fp, k+1, (uint32_t*) ((char*) zb->p + i))) return 1;
        }
    }
    return compressZoomBuffer(fp, zb);
}

//Returns 0 on success
static int addIntervalValue(bigWigFile_t *fp, uint32_t k, uint64_t *nEntries, double *sum, double *sumsq, bwZoomBuffer_t *buffer, uint32_t itemsPerSlot, uint32_t zoom, uint32_t tid, uint32_t start, uint32_t end, float value) {
    bwZoomBuffer_t *newBuffer = NULL;
    uint32_t rv;

    while(start < end) {
        rv = updateInterval(fp, buffer, sum, sumsq, zoom, tid, start, end, value);
        if(!rv) {
            //Allocate a new buffer
            newBuffer = calloc(1, sizeof(bwZoomBuffer_t));
            if(!newBuffer) return 1;
            newBuffer->p = calloc(itemsPerSlot, 32);
            if(!newBuffer->p) goto error;
            newBuffer->m = itemsPerSlot*32;
            memcpy(newBuffer->p, (unsigned char*)buffer->p+buffer->l-32, 4);
            memcpy((unsigned char*)newBuffer->p+4, (unsigned char*)buffer->p + buffer->l-28, 4);
            ((uint32_t*) newBuffer->p)[2] = ((uint32_t*) newBuffer->p)[1] + zoom;
            *sum = *sumsq = 0.0;
            rv = updateInterval(fp, newBuffer, sum, sumsq, zoom, tid, start, end, value);
            if(!rv) goto error;
            //The old buffer is finished, nothing else will be added to it
            if(finishZoomBuffer(fp, k, buffer)) goto error;
            buffer->next = newBuffer;
            buffer = buffer->next;
            *nEntries += 1;
        }
        start += rv;
    }

    return 0;

error:
    if(newBuffer) {
        if(newBuffer->m) free(newBuffer->p);
        free(newBuffer);
    }
    return 2;
}

//Add an interval to the first zoom level. Returns 0 on success.
static int zoomAddInterval(bigWigFile_t *fp, uint32_t tid, uint32_t s0, uint32_t e0, float value) {
    bwWriteBuffer_t *wb = fp->writeBuffer;
    struct bwZoomBuilder_t *z = wb->zoom;
    bwZoomBuffer_t *zb = wb->lastZoomBuffer[0];
    uint32_t size = fp->hdr->zoomHdrs->level[0];

    //Fast path: the interval lies entirely within the current zoom record, so just update it
    if(zb->l >= 32 && s0 < e0) {
        uint32_t *r = (uint32_t*) zb->p + 8*(zb->l/32-1);
        float *rf = (float*) r;
        if(r[0] == tid && s0 >= r[1] && (uint64_t) r[1] + size <= UINT32_MAX && (uint64_t) s0 + size <= UINT32_MAX && e0 <= r[1] + size) {
            uint32_t rv = e0 - s0;
            r[2] = s0 + rv;
            r[3] += rv;
            if(rf[4] > value) rf[4] = value;
            if(rf[5] < value) rf[5] = value;
            z->sum[0] += rv*value;
            z->sumsq[0] += rv*pow(value, 2.0);
            return 0;
        }
    }
    if(addIntervalValue(fp, 0, &(wb->nNodes[0]), z->sum, z->sumsq, zb, fp->hdr->bufSize/32, size, tid, s0, e0, value)) return 1;
    while(wb->lastZoomBuffer[0]->next) wb->lastZoomBuffer[0] = wb->lastZoomBuffer[0]->next;
    return 0;
}

//Add the items of an uncompressed data block to the first zoom level, the same way as reading them back would. Returns 0 on success.
static int zoomFeedBlock(bigWigFile_t *fp, const void *buf) {
    struct bwZoomBuilder_t *z = fp->writeBuffer->zoom;
    const uint32_t *h = (const uint32_t*) buf, *p = h + 6;
    const float *f = (const float*) p;
    uint32_t tid = h[0], bstart = h[1], step = h[3], span = h[4], i, start, end, len;
    uint8_t type = ((const uint8_t*) buf)[20];
    uint16_t nItems;
    float value;

    if(z->state == 2) return 0;
    memcpy(&nItems, (const char*) buf + 22, sizeof(uint16_t));
    //Zoom records must be sorted, so blocks out of order mean reading the data back in bwFinalize() instead
    if(type < 1 || type > 3 || tid >= fp->cl->nKeys || (z->fed && (tid < z->lastTid || (tid == z->lastTid && bstart < z->lastStart)))) {
        z->state = 2;
        return 0;
    }
    z->fed = 1;
    z->lastTid = tid;
    z->lastStart = bstart;
    len = fp->cl->len[tid];

    for(i=0; i<nItems; i++) {
        switch(type) {
        case 1:
            start = p[3*i];
            end = p[3*i+1];
            value = f[3*i+2];
            break;
        case 2:
            start = p[2*i];
            end = start + span;
            value = f[2*i+1];
            break;
        default:
            start = bstart + i*step;
            end = start + span;
            value = f[i];
            break;
        }
        //Reading back only returns items overlapping [0, len), and stops at the first one past the end
        if(start >= len) break;
        if(!end) continue;
        if(zoomAddInterval(fp, tid, start, end, value)) return 1;
    }
    return 0;
}

//Pick the zoom sizes from the intervals so far, then add the held blocks. Returns 0 on success.
static int zoomStart(bigWigFile_t *fp, uint32_t nLevels) {
    struct bwZoomBuilder_t *z = fp->writeBuffer->zoom;
    uint32_t zoom = zoomBaseSize(fp), i;
    int rv = 0;

    if(!zoom) return 1;
    if(makeZoomLevels(fp, zoom, nLevels)) return 1;
    z->state = 1;
    for(i=0; i<z->nHeld; i++) {
        if(!rv && zoomFeedBlock(fp, z->held[i])) rv = 1;
        free(z->held[i]);
    }
    z->nHeld = 0;
    return rv;
}

//Called by flushBuffer() with each data block before it's compressed
static void zoomAddBlock(bigWigFile_t *fp) {
    bwWriteBuffer_t *wb = fp->writeBuffer;
    struct bwZoomBuilder_t *z = wb->zoom;
    void *c;

    if(!z) {
        z = wb->zoom = calloc(1, sizeof(struct bwZoomBuilder_t));
        if(!z) return;
        z->nWanted = fp->hdr->nLevels;
    }
    if(z->state == 2) return;
    if(z->state == 1) {
        if(zoomFeedBlock(fp, wb->p)) z->state = 2;
        return;
    }
    c = malloc(wb->l);
    if(!c) {
        z->state = 2;
        return;
    }
    memcpy(c, wb->p, wb->l);
    z->held[z->nHeld++] = c;
    if(z->nHeld == ZOOM_HOLD_BLOCKS && zoomStart(fp, z->nWanted + ZOOM_SPARE_LEVELS)) z->state = 2;
}

//Data blocks decompressed at a time when the zoom levels have to be built by reading the data back.
#define ZOOM_BLOCKS_PER_ITERATION 64

//Finish the zoom levels and pick which ones to write. Normally they were built as the data was written, otherwise the data is read back. Returns 0 on success.
int constructZoomLevels(bigWigFile_t *fp) {
    bwWriteBuffer_t *wb = fp->writeBuffer;
    struct bwZoomBuilder_t *z = wb->zoom;
    bwOverlapIterator_t *it = NULL;
    uint32_t i, j, k, target;

    if(!z) {
        z = wb->zoom = calloc(1, sizeof(struct bwZoomBuilder_t));
        if(!z) return 1;
        z->nWanted = fp->hdr->nLevels;
        z->state = 2;
    }
    //Few enough blocks were written that none were added yet, so the zoom sizes come from all of the data
    if(z->state == 0 && zoomStart(fp, z->nWanted)) z->state = 2;
    if(z->state != 1) {
        for(i=0; i<z->nHeld; i++) free(z->held[i]);
        z->nHeld = 0;
        freeZoomLevels(fp);
        target = zoomBaseSize(fp);
        if(!target) return 0; //No zoom levels
        if(makeZoomLevels(fp, target, z->nWanted)) return 1;
        for(i=0; i<fp->cl->nKeys; i++) {
            it = bwOverlappingIntervalsIterator(fp, fp->cl->chrom[i], 0, fp->cl->len[i], ZOOM_BLOCKS_PER_ITERATION);
            if(!it) return 1;
            while(it->data != NULL) {
                for(j=0; j<it->intervals->l; j++) {
                    if(zoomAddInterval(fp, i, it->intervals->start[j], it->intervals->end[j], it->intervals->value[j])) goto error;
                }
                it = bwIteratorNext(it);
            }
            bwIteratorDestroy(it);
            it = NULL;
        }
    }

    //Finish the last record of each level, since nothing follows it to do so, then add the last buffer to the next level
    for(k=0; k<fp->hdr->nLevels; k++) {
        bwZoomBuffer_t *zb = wb->lastZoomBuffer[k];
        if(zb->l < 32) continue;
        ((float*) zb->p)[8*(zb->l/32-1)+6] = z->sum[k];
        ((float*) zb->p)[8*(zb->l/32-1)+7] = z->sumsq[k];
        if(k+1 == fp->hdr->nLevels) break;
        for(j=0; j+32 <= zb->l; j+=32) {
            if(zoomAddRecord(fp, k+1, (uint32_t*) ((char*) zb->p + j))) return 1;
        }
    }

    //The sizes were picked from the start of the data, so skip levels that are too fine for all of it
    z->first = 0;
    target = zoomBaseSize(fp);
    while(z->first+1 < fp->hdr->nLevels && 2*(uint64_t) fp->hdr->zoomHdrs->level[z->first] < target) z->first++;

    //Make an index for each zoom level
    for(i=0; i<fp->hdr->nLevels; i++) {
        fp->hdr->zoomHdrs->idx[i] = calloc(1, sizeof(bwRTree_t));
        if(!fp->hdr->zoomHdrs->idx[i]) return 1;
        fp->hdr->zoomHdrs->idx[i]->blockSize = wb->blockSize;
    }

    return 0;

error:
    if(it) bwIteratorDestroy(it);
    return 1;
}

int writeZoomLevels(bigWigFile_t *fp) {
    uint64_t offset1, offset2, idxSize = 0;
    uint32_t i, j, four = 0, vector[6] = {0, 0, 0, 0, 0, 0}; //The last 8 bytes are left as 0;
    uint8_t wrote, one = 0;
    uint16_t actualNLevels = 0;
    int rv;
    bwLL *ll, *p;
    bwRTreeNode_t *root;
    bwZoomBuffer_t *zb, *zb2;
    bwWriteBuffer_t *wb = fp->writeBuffer;
    uLongf sz;
    uint32_t first = wb->zoom ? wb->zoom->first : 0, nWanted = wb->zoom ? wb->zoom->nWanted : fp->hdr->nLevels;

    for(i=first; i<fp->hdr->nLevels && actualNLevels < nWanted; i++) {
        if(i > first) {
            //Is this a duplicate level?
            if(fp->writeBuffer->nNodes[i] == fp->writeBuffer->nNodes[i-1]) break;
        }
        actualNLevels++;
        idxSize = 0; //This used to carry over between levels

        //reserve a uint32_t for the number of blocks
        fp->hdr->zoomHdrs->dataOffset[i] = bwTell(fp);
        fp->writeBuffer->nBlocks = 0;
        fp->writeBuffer->l = 24;
        if(fwrite(&four, sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 1;
        zb = fp->writeBuffer->firstZoomBuffer[i];
        fp->writeBuffer->firstIndexNode = NULL;
        fp->writeBuffer->currentIndexNode = NULL;
        while(zb) {
            //Full buffers were compressed as they filled, this handles the last one of each level
            if(compressZoomBuffer(fp, zb)) return 2;
            sz = zb->l;

            //write the data to disk
            if(fwrite(zb->p, sizeof(uint8_t), sz, fp->URL->x.fp) != sz) return 3;

            //Add an entry into the index
            if(addIndexEntry(fp, zb->tid0, zb->tid1, zb->start0, zb->end1, bwTell(fp)-sz, sz)) return 4;

            wb->nBlocks++;
            wb->l = 24;
            zb = zb->next;
        }
        if(writeAtPos(&(wb->nBlocks), sizeof(uint32_t), 1, fp->hdr->zoomHdrs->dataOffset[i], fp->URL->x.fp)) return 5;

        //Make the tree
        ll = fp->writeBuffer->firstIndexNode;
        if(ll == fp->writeBuffer->currentIndexNode) {
            root = ll->node;
            idxSize = 4 + 24*root->nChildren;
        } else {
            root = addLeaves(&ll, &idxSize, ceil(((double)fp->writeBuffer->nBlocks)/fp->writeBuffer->blockSize), fp->writeBuffer->blockSize);
        }
        if(!root) return 4;
        fp->hdr->zoomHdrs->idx[i]->root = root;

        ll = fp->writeBuffer->firstIndexNode;
        while(ll) {
            p = ll->next;
            free(ll);
            ll=p;
        }


        //write the index
        wrote = 0;
        fp->hdr->zoomHdrs->indexOffset[i] = bwTell(fp);
        four = IDX_MAGIC;
        if(fwrite(&four, sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 1;
        root = fp->hdr->zoomHdrs->idx[i]->root;
        if(fwrite(&(fp->writeBuffer->blockSize), sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 6;
        if(fwrite(&(fp->writeBuffer->nBlocks), sizeof(uint64_t), 1, fp->URL->x.fp) != 1) return 7;
        if(fwrite(&(root->chrIdxStart[0]), sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 8;
        if(fwrite(&(root->baseStart[0]), sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 9;
        if(fwrite(&(root->chrIdxEnd[root->nChildren-1]), sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 10;
        if(fwrite(&(root->baseEnd[root->nChildren-1]), sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 11;
        if(fwrite(&idxSize, sizeof(uint64_t), 1, fp->URL->x.fp) != 1) return 12;
        four = fp->hdr->bufSize/32;
        if(fwrite(&four, sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 13;
        four = 0;
        if(fwrite(&four, sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 14; //padding
        fp->hdr->zoomHdrs->idx[i]->rootOffset = bwTell(fp);

        //Write the root node, since writeIndexTree writes the children and fills in the offset
        offset1 = bwTell(fp);
        if(fwrite(&(root->isLeaf), sizeof(uint8_t), 1, fp->URL->x.fp) != 1) return 16;
        if(fwrite(&one, sizeof(uint8_t), 1, fp->URL->x.fp) != 1) return 17; //one byte of padding
        if(fwrite(&(root->nChildren), sizeof(uint16_t), 1, fp->URL->x.fp) != 1) return 18;
        for(j=0; j<root->nChildren; j++) {
            vector[0] = root->chrIdxStart[j];
            vector[1] = root->baseStart[j];
            vector[2] = root->chrIdxEnd[j];
            vector[3] = root->baseEnd[j];
            if(root->isLeaf) {
                //Include the offset and size
                if(fwrite(vector, sizeof(uint32_t), 4, fp->URL->x.fp) != 4) return 19;
                if(fwrite(&(root->dataOffset[j]), sizeof(uint64_t), 1, fp->URL->x.fp) != 1) return 20;
                if(fwrite(&(root->x.size[j]), sizeof(uint64_t), 1, fp->URL->x.fp) != 1) return 21;
            } else {
                if(fwrite(vector, sizeof(uint32_t), 6, fp->URL->x.fp) != 6) return 22;
            }
        }

        while((rv = writeIndexTreeNode(fp->URL->x.fp, fp->hdr->zoomHdrs->idx[i]->root, &wrote, 0)) == 0) {
            if(!wrote) break;
            wrote = 0;
        }

        if(rv || wrote) return 6;

        //Save the file position
        offset2 = bwTell(fp);

        //Write the offsets
        if(writeIndexOffsets(fp->URL->x.fp, root, offset1)) return 2;

        //Move the file pointer back to the end
        bwSetPos(fp, offset2);


        //Free the linked list
        zb = fp->writeBuffer->firstZoomBuffer[i];
        while(zb) {
            if(zb->p) free(zb->p);
            zb2 = zb->next;
            free(zb);
            zb = zb2;
        }
        fp->writeBuffer->firstZoomBuffer[i] = NULL;
    }

    //Free unused zoom levels
    for(i=0; i<fp->hdr->nLevels; i++) {
        if(i >= first && i < first+actualNLevels) continue;
        zb = fp->writeBuffer->firstZoomBuffer[i];
        while(zb) {
            if(zb->p) free(zb->p);
            zb2 = zb->next;
            free(zb);
            zb = zb2;
        }
        fp->writeBuffer->firstZoomBuffer[i] = NULL;
    }

    //Write the zoom headers to disk
    offset1 = bwTell(fp);
    if(bwSetPos(fp, 0x40)) return 7;
    four = 0;
    for(i=first; i<first+actualNLevels; i++) {
        if(fwrite(&(fp->hdr->zoomHdrs->level[i]), sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 8;
        if(fwrite(&four, sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 9;
        if(fwrite(&(fp->hdr->zoomHdrs->dataOffset[i]), sizeof(uint64_t), 1, fp->URL->x.fp) != 1) return 10;
        if(fwrite(&(fp->hdr->zoomHdrs->indexOffset[i]), sizeof(uint64_t), 1, fp->URL->x.fp) != 1) return 11;
    }

    //Write the number of levels if needed
    if(bwSetPos(fp, 0x6)) return 12;
    if(fwrite(&actualNLevels, sizeof(uint16_t), 1, fp->URL->x.fp) != 1) return 13;

    if(bwSetPos(fp, offset1)) return 14;

    return 0;
}

//0 on success
int bwFinalize(bigWigFile_t *fp) {
    uint32_t four;
    uint64_t offset;
    if(!fp->isWrite) return 0;

    //Flush the buffer
    if(flushBuffer(fp)) return 1; //Valgrind reports a problem here!

    //Update the data section with the number of blocks written
    if(fp->hdr) {
        if(writeAtPos(&(fp->writeBuffer->nBlocks), sizeof(uint64_t), 1, fp->hdr->dataOffset, fp->URL->x.fp)) return 2;
    } else {
        //The header wasn't written!
        return 1;
    }

    //write the bufferSize
    if(fp->hdr->bufSize) {
        if(writeAtPos(&(fp->hdr->bufSize), sizeof(uint32_t), 1, 0x34, fp->URL->x.fp)) return 2;
    }

    //write the summary information
    if(writeSummary(fp)) return 3;

    //Convert the linked-list to a tree and write to disk
    if(writeIndex(fp)) return 4;

    //Zoom level stuff here?
    if(fp->hdr->nLevels && fp->writeBuffer->nBlocks) {
        offset = bwTell(fp);
        if(constructZoomLevels(fp)) return 6;
        bwSetPos(fp, offset);
        if(fp->hdr->nLevels) {
            if(writeZoomLevels(fp)) return 7; //This write nLevels as well
        } else {
            uint16_t zero = 0;
            if(writeAtPos(&zero, sizeof(uint16_t), 1, 0x6, fp->URL->x.fp)) return 7;
        }
    }

    //write magic at the end of the file
    four = BIGWIG_MAGIC;
    if(fwrite(&four, sizeof(uint32_t), 1, fp->URL->x.fp) != 1) return 9;

    return 0;
}

/*
data chunk:
uint64_t number of blocks (2 / 110851)
some blocks

an uncompressed data block (24 byte header)
uint32_t Tid	0-4
uint32_t start	4-8
uint32_t end	8-12
uint32_t step	12-16
uint32_t span	16-20
uint8_t type	20
uint8_t padding
uint16_t nItems	22
nItems of:
    type 1: //12 bytes
        uint32_t start
        uint32_t end
        float value
    type 2: //8 bytes
        uint32_t start
        float value
    type 3: //4 bytes
        float value

data block index header
uint32_t magic
uint32_t blockSize (256 in the example) maximum number of children
uint64_t number of blocks (2 / 110851)
uint32_t startTid
uint32_t startPos
uint32_t endTid
uint32_t endPos
uint64_t index size? (0x1E7 / 0x1AF0401F) index address?
uint32_t itemsPerBlock (1 / 1) 1024 for zoom headers 1024 for zoom headers
uint32_t padding

data block index node non-leaf (4 bytes + 24*nChildren)
uint8_t isLeaf
uint8_t padding
uint16_t nChildren (2, 256)
uint32_t startTid
uint32_t startPos
uint32_t endTid
uint32_t endPos
uint64_t dataOffset (0x1AF05853, 0x1AF07057)

data block index node leaf (4 bytes + 32*nChildren)
uint8_t isLeaf
uint8_t padding
uint16_t nChildren (2)
uint32_t startTid
uint32_t startPos
uint32_t endTid
uint32_t endPos
uint64_t dataOffset (0x198, 0x1CF)
uint64_t dataSize (55, 24)

zoom data block
uint32_t number of blocks (10519766)
some data blocks
*/
