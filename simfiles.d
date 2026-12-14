/**
 * simfiles.d: read and write the pieces of an lmrsim directory that offline
 * adaptation touches.
 *
 * This module deliberately does not link against the lmr core. The file
 * names and formats follow src/lmr/lmr.cfg, lmrconfig.d and blockio.d at
 * e8d014b5:
 *   - grids:     <sim>/grid/grid-NNNN[.gz] and <sim>/snapshots/SSSS/grid-NNNN[.gz]
 *   - fields:    <sim>/snapshots/SSSS/fluid-NNNN[.gz], variable-major, one value
 *                per line ("%.18e") for gziptext, raw doubles for rawbinary
 *   - variables: <sim>/snapshots/fluid.metadata
 *
 * Part of the block-structured AMR package (Stage A, offline adaptation).
 */

module lmr.amr.simfiles;

import std.algorithm;
import std.array;
import std.conv;
import std.file;
import std.format;
import std.json;
import std.path;
import std.stdio;
import std.string;

import gzip;
import geom;

immutable string blkFmt = "%04d";
immutable string snapFmt = "%04d";
immutable string dblFmt = "%.18e";

string gzExt(string fmt) { return (fmt == "gziptext") ? ".gz" : ""; }

string snapshotDir(string simDir, int snap)
{
    return buildPath(simDir, "snapshots", format(snapFmt, snap));
}

string gridFile(string simDir, int snap, int blk, string fmt)
{
    return buildPath(snapshotDir(simDir, snap), "grid-" ~ format(blkFmt, blk) ~ gzExt(fmt));
}

string staticGridFile(string simDir, int blk, string fmt)
{
    return buildPath(simDir, "grid", "grid-" ~ format(blkFmt, blk) ~ gzExt(fmt));
}

string gridMetadataFile(string simDir, int blk)
{
    return buildPath(simDir, "grid", "grid-" ~ format(blkFmt, blk) ~ ".metadata");
}

string fluidFile(string simDir, int snap, int blk, string fmt)
{
    return buildPath(snapshotDir(simDir, snap), "fluid-" ~ format(blkFmt, blk) ~ gzExt(fmt));
}

/// Snapshot indices present under <sim>/snapshots, sorted.
int[] snapshotIndices(string simDir)
{
    int[] idx;
    auto top = buildPath(simDir, "snapshots");
    if (!exists(top)) return idx;
    foreach (e; dirEntries(top, SpanMode.shallow)) {
        if (!e.isDir) continue;
        auto name = baseName(e.name);
        if (name.length > 0 && name.all!(c => c >= '0' && c <= '9')) idx ~= to!int(name);
    }
    sort(idx);
    return idx;
}

/// Variable names from snapshots/fluid.metadata (a small YAML file).
string[] readFluidVariables(string simDir)
{
    string[] vars;
    bool inList = false;
    foreach (line; readText(buildPath(simDir, "snapshots", "fluid.metadata")).splitLines()) {
        auto s = line.strip();
        if (s.startsWith("variables:")) { inList = true; continue; }
        if (inList) {
            if (s.startsWith("- ")) {
                vars ~= s[2 .. $].strip().strip("'\"");
            } else if (s.length > 0) {
                inList = false;
            }
        }
    }
    if (vars.length == 0) throw new Exception("No variables found in fluid.metadata");
    return vars;
}

/// Returns data[var][cell].
double[][] readFluidFile(string fname, string fmt, size_t nvars, size_t ncells)
{
    auto data = new double[][](nvars, ncells);
    if (fmt == "rawbinary") {
        auto f = File(fname, "rb");
        foreach (v; 0 .. nvars) f.rawRead(data[v]);
        f.close();
    } else {
        auto byLine = new GzipByLine(fname);
        foreach (v; 0 .. nvars) {
            foreach (c; 0 .. ncells) {
                if (byLine.empty) throw new Exception("Premature end of " ~ fname);
                data[v][c] = to!double(byLine.front.strip());
                byLine.popFront();
            }
        }
    }
    return data;
}

void writeFluidFile(string fname, string fmt, const double[][] data)
{
    if (fmt == "rawbinary") {
        auto f = File(fname, "wb");
        foreach (v; data) f.rawWrite(v);
        f.close();
    } else {
        auto f = new GzipOut(fname);
        auto w = appender!string();
        foreach (v; data) {
            foreach (x; v) { formattedWrite(w, dblFmt ~ "\n", x); }
            f.compress(w.data);
            w = appender!string();
        }
        f.finish();
    }
}

StructuredGrid readStructuredGrid(string fname, string fmt)
{
    return new StructuredGrid(fname, fmt);
}

void writeStructuredGrid(StructuredGrid g, string fname, string fmt)
{
    if (fmt == "rawbinary") {
        g.write_to_raw_binary_file(fname);
    } else {
        g.write_to_gzip_file(fname);
    }
}

JSONValue readJSON(string fname) { return parseJSON(readText(fname)); }

void writeJSON(string fname, JSONValue v) { std.file.write(fname, v.toPrettyString() ~ "\n"); }

/// std.json values share their object storage when copied; this gives an independent copy.
/// A copy of v that shares nothing with it (objects and arrays copied all the way down).
JSONValue deepCopy(const JSONValue v)
{
    final switch (v.type) {
    case JSONType.object:
        JSONValue[string] o;
        foreach (k, x; v.object) o[k] = deepCopy(x);
        return JSONValue(o);
    case JSONType.array:
        JSONValue[] a;
        a.length = v.array.length;
        foreach (i, x; v.array) a[i] = deepCopy(x);
        return JSONValue(a);
    case JSONType.string: return JSONValue(v.str);
    case JSONType.integer: return JSONValue(v.integer);
    case JSONType.uinteger: return JSONValue(v.uinteger);
    case JSONType.float_: return JSONValue(v.floating);
    case JSONType.true_: return JSONValue(true);
    case JSONType.false_: return JSONValue(false);
    case JSONType.null_: return JSONValue(null);
    }
}

/// Lines of blocks.list: "indx type label ncells".
void writeBlocksList(string fname, string[] labels, size_t[] ncells)
{
    auto w = appender!string();
    w.put("# indx type label ncells\n");
    foreach (i, lab; labels) formattedWrite(w, "%4d structured_grid %s %d\n", i, lab, ncells[i]);
    std.file.write(fname, w.data);
}

/// Every block on MPI task 0. The mapped-cell search used at coarse-fine joins
/// only finds cells in local blocks (mapped_cell_copy.d), so Stage A keeps all
/// blocks on one task.
void writeMpimap(string fname, size_t nblocks)
{
    auto w = appender!string();
    w.put("# indx mpiTask\n");
    foreach (i; 0 .. nblocks) formattedWrite(w, "%4d %4d\n", i, 0);
    std.file.write(fname, w.data);
}
