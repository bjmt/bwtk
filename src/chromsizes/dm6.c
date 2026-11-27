/*
 *   bwtk: bigWig Toolkit
 *   Copyright (C) 2025  Benjamin Jean-Marie Tremblay
 *
 *   This program is free software: you can redistribute it and/or modify
 *   it under the terms of the GNU General Public License as published by
 *   the Free Software Foundation, either version 3 of the License, or
 *   (at your option) any later version.
 *
 *   This program is distributed in the hope that it will be useful,
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *   GNU General Public License for more details.
 *
 *   You should have received a copy of the GNU General Public License
 *   along with this program.  If not, see <https://www.gnu.org/licenses/>.
 *
 */

// BDGP6/dm6 primary chromosomes (sizes from UCSC dm6.chrom.sizes)

static const char * const dm6_ensembl[] = { "2L", "2R", "3L", "3R", "4", "X", "Y", "mitochondrion_genome" };
static const char * const dm6_ucsc[] = { "chr2L", "chr2R", "chr3L", "chr3R", "chr4", "chrX", "chrY", "chrM" };
static const uint32_t dm6_sizes[] = { 23513712, 25286936, 28110227, 32079331, 1348131, 23542271, 3667352, 19524 };
static const preset_t preset_dm6 = { "dm6", 8, dm6_ensembl, dm6_ucsc, dm6_sizes };
