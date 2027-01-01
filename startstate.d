/**
 * startstate.d: the initial state at the refined levels, as prep evaluated it (config.amr.exact_start,
 * EILMER_PATCH_AMR.md §23).
 *
 * At step 0 the base mesh is refined around the initial state's jumps. Where that state is a function of
 * position, prep (lua/amr.lua) has evaluated it on the cells of the leaves near its jumps, at every level:
 *   <sim>/amr/start/root-NNNN/boxes.json   block_size, and [level, i, j, k] of each leaf whose children are stored
 *   <sim>/amr/start/root-NNNN/box-MMMMMM   the children's cells, a box of twice block_size cells per direction
 *                                          at level + 1, in the format of a fluid file
 * A new leaf found here takes these cells; any other is transferred from the coarser cells under it.
 */

module lmr.amr.startstate;

import std.conv;
import std.file;
import std.format;
import std.json;
import std.path;

import geom;

import lmr.amr.forest;
import lmr.amr.simfiles;
import lmr.amr.transfer;

class StartStates {
public:
    /// Read the lists of boxes of every base block. fmt and vars are those of the run's fluid files.
    this(string simDir, string fmt, const string[] vars, const Forest F)
    {
        this.fmt = fmt;
        this.nvars = vars.length;
        foreach (r; F.roots) {
            auto dir = buildPath(simDir, "amr", "start", format("root-%04d", r.id));
            auto list = buildPath(dir, "boxes.json");
            if (!exists(list)) continue;
            auto j = readJSON(list);
            foreach (d; 0 .. F.dim) {
                if (j["block_size"][d].integer != F.bs[d]) {
                    throw new Exception(format("AMR: %s is for another block_size; run lmr prep-sim again.", list));
                }
            }
            foreach (n, b; j["boxes"].array) {
                boxOf[LeafKey(r.id, to!int(b[0].integer), b[1].integer, b[2].integer, b[3].integer)] =
                    buildPath(dir, format("box-%06d", n) ~ gzExt(fmt));
            }
        }
        if (boxOf.length > 0 && readFluidVariables(simDir) != vars) {
            throw new Exception("AMR: the initial fluid files hold other variables than the run; run lmr prep-sim again.");
        }
    }

    /// The number of leaves with states here.
    size_t length() const { return boxOf.length; }

    /**
     * The cells of leaf L, whose grid is g, as data[var][cell] with the geometry worked out from g; null if
     * prep did not evaluate it. Keeps nothing, so that threads may call it at once.
     */
    double[][] leaf(const Forest F, const Leaf L, StructuredGrid g, const VarIndex vi,
                    bool axisymmetric, bool trueCentroids) const
    {
        if (L.level == 0) return null;
        auto file = LeafKey(L.root, L.level - 1, L.idx[0] / 2, L.idx[1] / 2, L.idx[2] / 2) in boxOf;
        if (file is null) return null;
        int[3] n = 1, nb = 1, off = 0;
        foreach (d; 0 .. F.dim) {
            n[d] = F.bs[d];
            nb[d] = 2 * n[d];
            off[d] = (L.idx[d] % 2 == 1) ? n[d] : 0;
        }
        auto box = readFluidFile(*file, fmt, nvars, cast(size_t) nb[0] * nb[1] * nb[2]);
        auto data = new double[][](nvars, F.cellsPerLeaf());
        foreach (k; 0 .. n[2]) foreach (j; 0 .. n[1]) foreach (i; 0 .. n[0]) {
            immutable size_t dst = i + n[0] * (j + cast(size_t) n[1] * k);
            immutable size_t src = (off[0] + i) + nb[0] * ((off[1] + j) + cast(size_t) nb[1] * (off[2] + k));
            foreach (v; 0 .. nvars) data[v][dst] = box[v][src];
        }
        setGeometry(F, g, data, vi, axisymmetric, trueCentroids);
        return data;
    }

private:
    string fmt;
    size_t nvars;
    string[LeafKey] boxOf; // by the leaf whose children the file holds
}
