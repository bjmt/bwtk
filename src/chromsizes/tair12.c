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

// TAIR12 chromosomes: Col-CC.v2 nuclear sizes (GenBank GCA_028009825.2), organelles as in TAIR10

static const char * const tair12_ensembl[] = { "1", "2", "3", "4", "5", "Mt", "Pt" };
static const char * const tair12_ucsc[] = { "chr1", "chr2", "chr3", "chr4", "chr5", "chrM", "chrC" };
static const uint32_t tair12_sizes[] = { 32637894, 27782540, 26149336, 25768865, 30142610, 366924, 154478 };
static const preset_t preset_tair12 = { "tair12", 7, tair12_ensembl, tair12_ucsc, tair12_sizes };
