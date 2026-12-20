/*
Copyright (C) 2010 Christian Kothe
Converted from C++ to C in December 2026

This program is free software; you can redistribute it and/or
modify it under the terms of the GNU General Public License
as published by the Free Software Foundation; either version 2
of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, write to the Free Software
Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
*/

#ifndef CHANNELMAPS_H
#define CHANNELMAPS_H

#define FS_GRID_RES 21

typedef float fs_grid[FS_GRID_RES][FS_GRID_RES];

enum fs_channel_id {
	FS_FL, FS_FCL, FS_FC, FS_FCR, FS_FR,
	FS_SFL, FS_SFR, FS_SCL, FS_SCR, FS_SBL, FS_SBR,
	FS_BL, FS_BCL, FS_BC, FS_BCR, FS_BR,
	FS_LFE
};

struct fs_layout {
	const char *name;
	unsigned int channels;
	const enum fs_channel_id *ids;
	const float *xsf;
	const float *ysf;
	const fs_grid *const *alloc;
};

extern const struct fs_layout fs_layouts[];
extern const unsigned int fs_layout_count;

#endif
