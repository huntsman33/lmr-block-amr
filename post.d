/**
 * post.d: post-processing of runs with in-loop AMR. Compiled into lmr with
 * -version=amr.
 *
 *   H6  amr_snapshot_layout()   FlowSolution (flowsolution.d): the block layout
 *                               of the snapshot being read
 *
 * Each snapshot of an in-loop run holds its own leaf blocks (regrid.d writes
 * their grids and amr-forest.json into the snapshot directory), while the
 * simulation's config and blocks.list describe the base blocks. FlowSolution
 * is what lmr's post-processing commands read snapshots with (snapshot2vtk,
 * probe-flow, extract-line, slice-flow, compute-norms, and Lua's
 * FlowSolution), so with this hook they all read an adapted snapshot as it
 * is: its number of blocks, each with the leaf's grid from the snapshot, every
 * leaf structured with block_size cells, and the settings of its base block.
 */

module lmr.amr.post;

import std.conv;
import std.file;
import std.format;
import std.json;

import lmr.lmrconfig : snapshotDirectory;

/// The block layout of an adapted snapshot (adapted is false for a snapshot with the base blocks).
struct AmrSnapshotLayout {
    bool adapted;
    size_t nBlocks;
    int cellsPerBlock;
    int[] cellsOfBlock; // per block, if its "blocks" list gives them sizes of their own (run blocks, §19)
}

/**
 * H6: if snapshot `snapshot` of the simulation in `dir` holds AMR leaf blocks,
 * describe them, and point the config's "block_N" entries at each leaf's base
 * block (the settings FlowSolution reads per block, such as omegaz), with
 * "nfluidblock" set to the number of leaves. Otherwise return a layout with
 * adapted false and leave cfg alone.
 */
AmrSnapshotLayout amr_snapshot_layout(int snapshot, string dir, ref JSONValue cfg)
{
    AmrSnapshotLayout L;
    string fname = snapshotDirectory(snapshot) ~ "/amr-forest.json";
    if (dir != ".") fname = dir ~ "/" ~ fname;
    if (!exists(fname)) return L;
    auto fj = parseJSON(readText(fname));
    if (!("adapted" in fj) || fj["adapted"].type != JSONType.true_) return L;
    auto leaves = fj["leaves"].array;
    immutable long nbase = cfg["nfluidblock"].integer;
    JSONValue[] base;
    foreach (b; 0 .. nbase) base ~= cfg["block_" ~ to!string(b)];
    foreach (ib, lv; leaves) {
        immutable long r = lv.array[0].integer;
        if (r < 0 || r >= nbase) {
            throw new Exception(format("%s: leaf %d belongs to base block %d, but the config has %d.",
                                       fname, ib, r, nbase));
        }
        cfg["block_" ~ to!string(ib)] = base[r];
    }
    cfg["nfluidblock"] = cast(long) leaves.length;
    L.adapted = true;
    L.nBlocks = leaves.length;
    L.cellsPerBlock = 1;
    foreach (v; fj["block_size"].array) L.cellsPerBlock *= to!int(v.integer);
    if ("blocks" in fj) {
        // Run blocks: blocks are not leaves. Each takes the settings of its base block, and has its own size.
        auto blocks = fj["blocks"].array;
        foreach (ib, bv; blocks) {
            auto a = bv.array;
            cfg["block_" ~ to!string(ib)] = base[a[0].integer];
            L.cellsOfBlock ~= to!int(a[5].integer * a[6].integer * a[7].integer);
        }
        cfg["nfluidblock"] = cast(long) blocks.length;
        L.nBlocks = blocks.length;
    }
    return L;
}
