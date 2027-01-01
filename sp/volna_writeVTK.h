#ifndef VOLNA_WRITEVTK_H
#define VOLNA_WRITEVTK_H

#include "op_seq.h"

void WriteMeshToVTKBinary(const char* filename, op_dat nodeCoords, int nnode, op_map cellsToNodes, int ncell, op_dat values);
void WriteMeshToVTKAscii(const char* filename, op_dat nodeCoords, int nnode, op_map cellsToNodes, int ncell, op_dat values);

#endif
