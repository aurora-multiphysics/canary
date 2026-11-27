#!/usr/bin/env python3
"""Add the 'terminal_plane_insulator' sideset to the HIVE oval coil mesh.

The coil terminals, coil_in and coil_out, lie in the terminal_plane boundary of the
vacuum. The electric potential of the A-V formulation is defined on the whole mesh but
only solved for in the coil; it is held at zero everywhere else, including on the
terminal plane. It must not be held at zero on the nodes the terminal plane shares with
the edges of the coil terminals, so the Dirichlet condition cannot be applied on
terminal_plane itself. This script adds a sideset made of the faces of terminal_plane
that do not touch the coil, which covers every other node of the terminal plane.

Usage: add_insulator_sideset.py input.e output.e

Only scipy is needed, so it runs anywhere the MOOSE Python environment does. The mesh is
otherwise copied unchanged.
"""

import sys

import numpy as np
from scipy.io import netcdf_file

NEW_SIDESET = "terminal_plane_insulator"
SOURCE_SIDESET = "terminal_plane"
COIL_BLOCK = "coil"

# Exodus side numbering of a TETRA4, as zero-based local node indices
TET_SIDES = [[0, 1, 3], [1, 2, 3], [0, 3, 2], [0, 2, 1]]


def names(var):
    """Decode an Exodus character array of names."""
    return [b"".join(row).decode().rstrip("\x00") for row in var.data]


def encode(name, length):
    """Encode a name as an Exodus character array row."""
    row = np.zeros(length, dtype="S1")
    row[: len(name)] = np.frombuffer(name.encode(), dtype="S1")
    return row


def main(source, target):
    src = netcdf_file(source, "r", mmap=False)
    blocks = names(src.variables["eb_names"])
    sidesets = names(src.variables["ss_names"])
    if NEW_SIDESET in sidesets:
        sys.exit(f"{source} already has a '{NEW_SIDESET}' sideset")

    # Global, zero-based connectivity of every element, in Exodus element order
    connect = [src.variables[f"connect{i + 1}"] for i in range(len(blocks))]
    if any(c.elem_type.decode().upper() not in ("TETRA", "TETRA4") for c in connect):
        sys.exit("Only meshes of linear tetrahedra are supported")
    elements = np.concatenate([c.data - 1 for c in connect])
    coil_nodes = set(np.unique(connect[blocks.index(COIL_BLOCK)].data - 1))

    # Faces of the terminal plane that do not touch the coil
    i = sidesets.index(SOURCE_SIDESET) + 1
    elem = src.variables[f"elem_ss{i}"].data
    side = src.variables[f"side_ss{i}"].data
    keep = [
        not coil_nodes.intersection(elements[e - 1][TET_SIDES[s - 1]])
        for e, s in zip(elem, side)
    ]
    new_elem, new_side = elem[keep], side[keep]
    print(f"{SOURCE_SIDESET}: {len(elem)} faces, {len(new_elem)} not touching the coil")

    out = netcdf_file(target, "w", version=src.version_byte)
    for key, value in src._attributes.items():
        setattr(out, key, value)

    n_sidesets = len(sidesets) + 1
    # The record (unlimited) dimension has to be created first
    for dim, size in sorted(src.dimensions.items(), key=lambda item: item[1] is not None):
        out.createDimension(dim, n_sidesets if dim == "num_side_sets" else size)
    new_dim = f"num_side_ss{n_sidesets}"
    out.createDimension(new_dim, len(new_elem))

    for name, var in src.variables.items():
        data = var.data
        if name == "ss_names":
            data = np.vstack([data, encode(NEW_SIDESET, data.shape[1])])
        elif name == "ss_status":
            data = np.append(data, 1).astype(data.dtype)
        elif name == "ss_prop1":
            data = np.append(data, data.max() + 1).astype(data.dtype)
        copy = out.createVariable(name, var.typecode(), var.dimensions)
        copy[:] = data
        for key, value in var._attributes.items():
            setattr(copy, key, value)

    for name, data in (("elem", new_elem), ("side", new_side)):
        reference = src.variables[f"{name}_ss{i}"]
        var = out.createVariable(f"{name}_ss{n_sidesets}", reference.typecode(), (new_dim,))
        var[:] = data

    out.close()
    src.close()


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
