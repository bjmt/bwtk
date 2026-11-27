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

// TAIR10 chromosomes

static const char * const tair10_ensembl[] = { "1", "2", "3", "4", "5", "Mt", "Pt" };
static const char * const tair10_ucsc[] = { "chr1", "chr2", "chr3", "chr4", "chr5", "chrM", "chrC" };
static const uint32_t tair10_sizes[] = { 30427671, 19698289, 23459830, 18585056, 26975502, 366924, 154478 };
static const preset_t preset_tair10 = { "tair10", 7, tair10_ensembl, tair10_ucsc, tair10_sizes };
