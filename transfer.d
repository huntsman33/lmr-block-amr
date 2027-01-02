/**
 * transfer.d: the old solution, the refinement sensor, and transfer of the
 * solution onto a new leaf set (EILMER_PATCH_AMR.md §3 "Zero-change first stage",
 * EILMER_AMR_PLAN.md §3.4 and requirements R6, R9, R10, R14).
 *
 * The old solution is a list of OldBlocks, each a box of cells at one level in
 * its root's fcu frame. On the first adaptation they are the unsplit base
 * blocks (level 0, any multiple of block_size); afterwards they are the leaves.
 *
 * Transfer, for each new cell:
 *   - same or finer than the old cell (refinement): minmod-limited linear
 *     reconstruction in index space within the old block, falling back to
 *     injection if the result is not finite and positive in rho, p, T and e.
 *     Across the block's edges the slopes use its ghost cells where the old
 *     solution has them (OldBlock.ghosts); without, they are zero there;
 *   - coarser (coarsening): rho is volume-weighted, other variables are
 *     mass-weighted, and e is set so that total energy is conserved.
 * In 3D the children of a cell of a curved grid do not have quite its volume. What is conserved
 * is then mass, momentum and energy per volume, so that a uniform state stays uniform (§24).
 * Geometry variables (pos.*, vol) are recomputed from the new grid with the
 * same geom routines as FluidFVCell, because lmr reads 'vol' back on restart
 * (fvcellio.d) and does not recompute it.
 */

module lmr.amr.transfer;

import std.algorithm;
import std.array;
import std.conv;
import std.format;
import std.math;
import std.stdio;

import geom;
import nm.number;

import lmr.amr.forest;

/**
 * Cells per leaf, per direction, if the linear transfer is to treat leaf edges inside an old run block
 * as block edges (no slope across them, as for a block of one leaf); 0: off. For tests only: merged
 * runs then give exactly the solution of unmerged ones (regrid.d, LMR_AMR_LEAF_EDGE_SLOPES).
 */
__gshared int[3] transferLeafEdgeCells = [0, 0, 0];

class OldBlock {
    int id;          // block id in the input simulation
    int root;
    int level;
    long[3] lo;      // fcu
    int[3] nc;       // cells per direction (1 for inactive directions)
    double[][] data; // [var][cell]
    double[] sensor; // per cell
    bool[6] interfaceFace; // faces (geom order) that join another block, as opposed to physical boundaries

    bool ghosts;     // data also holds the nearest ghost cells of every face, after the cells (regrid.d)

    size_t ncells() const { return cast(size_t) nc[0] * nc[1] * nc[2]; }
    size_t cellIndex(const int[3] c) const { return c[0] + nc[0] * (c[1] + cast(size_t) nc[1] * c[2]); }

    /// Cells of face f's layer.
    size_t layerCells(int f) const { return ncells() / nc[f / 2]; }

    /// The ghost cells in data: one layer behind each of the 2 dim faces.
    size_t nghosts(int dim) const
    {
        size_t n = 0;
        foreach (f; 0 .. 2 * dim) n += layerCells(f);
        return n;
    }

    /// Index in data of the ghost cell behind face f next to cell c.
    size_t ghostIndex(int f, const int[3] c) const
    {
        size_t n = ncells();
        foreach (g; 0 .. f) n += layerCells(g);
        immutable int a = (f / 2 == 0) ? 1 : 0, b = (f / 2 == 2) ? 1 : 2;
        return n + c[a] + cast(size_t) nc[a] * c[b];
    }
}

/// Names of the variables that the transfer treats specially.
struct VarIndex {
    long rho = -1, p = -1, T = -1, e = -1, vol = -1;
    long[3] pos = [-1, -1, -1];
    long[3] vel = [-1, -1, -1];
    long[] massf;
    bool[] isGeometry;

    this(const string[] vars)
    {
        isGeometry.length = vars.length;
        foreach (i, v; vars) {
            switch (v) {
            case "rho": rho = i; break;
            case "p": p = i; break;
            case "T": T = i; break;
            case "e": e = i; break;
            case "vol": vol = i; isGeometry[i] = true; break;
            case "pos.x": pos[0] = i; isGeometry[i] = true; break;
            case "pos.y": pos[1] = i; isGeometry[i] = true; break;
            case "pos.z": pos[2] = i; isGeometry[i] = true; break;
            case "vel.x": vel[0] = i; break;
            case "vel.y": vel[1] = i; break;
            case "vel.z": vel[2] = i; break;
            default:
                if (v.startsWith("massf-")) massf ~= i;
            }
        }
        if (rho < 0 || p < 0 || vol < 0) {
            throw new Exception("The snapshot must contain rho, p and vol.");
        }
    }
}

class OldSolution {
    const Forest F;
    OldBlock[][] byRoot;
    OldBlock[] blocks;
    private OldBlock lastHit;

    this(const Forest F, OldBlock[] blocks)
    {
        this.F = F;
        this.blocks = blocks;
        byRoot.length = F.roots.length;
        foreach (b; blocks) byRoot[b.root] ~= b;
    }

    /// The old block and cell containing point hp, given in half-fcu.
    bool find(int root, const long[3] hp, out OldBlock ob, out int[3] ci)
    {
        // Read the cache once: transfers run in parallel and share this object.
        auto hit = lastHit;
        if (hit !is null && hit.root == root && contains(hit, hp, ci)) {
            ob = hit;
            return true;
        }
        foreach (b; byRoot[root]) {
            if (contains(b, hp, ci)) {
                ob = b;
                lastHit = b;
                return true;
            }
        }
        return false;
    }

    private bool contains(OldBlock b, const long[3] hp, out int[3] ci) const
    {
        immutable long cs = F.cellSize(b.level);
        foreach (d; 0 .. 3) {
            if (d >= F.dim) { ci[d] = 0; continue; }
            immutable long rel = hp[d] - 2 * b.lo[d];
            if (rel < 0 || rel >= 2 * b.nc[d] * cs) return false;
            ci[d] = cast(int)(rel / (2 * cs));
        }
        return true;
    }
}

/**
 * Pressure-jump sensor per cell: the largest |p_n - p_c| / min(p_n, p_c)
 * over the cell's faces inside the block (R6, R14). addCrossBlockSensor
 * then adds the faces on the block's joins with other blocks.
 */
void computePressureJumpSensor(OldBlock b, long pIdx, int dim)
{
    b.sensor.length = b.ncells();
    b.sensor[] = 0.0;
    auto p = b.data[pIdx];
    foreach (k; 0 .. b.nc[2]) {
        foreach (j; 0 .. b.nc[1]) {
            foreach (i; 0 .. b.nc[0]) {
                int[3] c = [i, j, k];
                immutable size_t ic = b.cellIndex(c);
                double s = 0.0;
                foreach (d; 0 .. dim) {
                    foreach (step; [-1, 1]) {
                        int[3] n = c;
                        n[d] += step;
                        if (n[d] < 0 || n[d] >= b.nc[d]) continue;
                        immutable double pn = p[b.cellIndex(n)];
                        s = max(s, fabs(pn - p[ic]) / min(pn, p[ic]));
                    }
                }
                b.sensor[ic] = s;
            }
        }
    }
}

/**
 * Extend the sensor across the faces where blocks join. For each cell on such
 * a face, the cell centre is reflected through the face centre, and the old
 * cell that contains that point (in whichever block holds it, at any level or
 * across base-block joins) supplies the neighbour value. grids[i] is the grid
 * of blocks[i].
 */
void addCrossBlockSensor(OldBlock[] blocks, StructuredGrid[] grids, long sIdx, int dim)
{
    foreach (g; grids) g.sort_cells_into_bins();
    foreach (bi, b; blocks) {
        auto g = grids[bi];
        foreach (f; 0 .. 2 * dim) {
            if (!b.interfaceFace[f]) continue;
            immutable int fd = f / 2;
            immutable bool plus = (f % 2) == 1;
            foreach (k; 0 .. b.nc[2]) {
                foreach (j; 0 .. b.nc[1]) {
                    foreach (i; 0 .. b.nc[0]) {
                        int[3] c = [i, j, k];
                        if (c[fd] != (plus ? b.nc[fd] - 1 : 0)) continue;
                        // Cell centre and face centre from the cell's vertices.
                        double[3] cc = 0.0, fc = 0.0;
                        int ncv = 0, nfv = 0;
                        foreach (dk; 0 .. (dim == 3 ? 2 : 1)) {
                            foreach (dj; 0 .. 2) {
                                foreach (di; 0 .. 2) {
                                    int[3] o = [di, dj, dk];
                                    auto v = g.vertices[g.single_index(i + di, j + dj, k + dk)];
                                    cc[0] += v.x.re; cc[1] += v.y.re; cc[2] += v.z.re; ++ncv;
                                    if (o[fd] == (plus ? 1 : 0)) { fc[0] += v.x.re; fc[1] += v.y.re; fc[2] += v.z.re; ++nfv; }
                                }
                            }
                        }
                        auto q = Vector3(2.0 * fc[0] / nfv - cc[0] / ncv, 2.0 * fc[1] / nfv - cc[1] / ncv,
                                         2.0 * fc[2] / nfv - cc[2] / ncv);
                        immutable size_t ic = b.cellIndex(c);
                        immutable double pc = b.data[sIdx][ic];
                        foreach (oi, ob; blocks) {
                            if (oi == bi) continue;
                            size_t idx; bool found;
                            grids[oi].find_enclosing_cell(q, idx, found);
                            if (!found) continue;
                            immutable double pn = ob.data[sIdx][idx];
                            b.sensor[ic] = max(b.sensor[ic], fabs(pn - pc) / min(pn, pc));
                            break;
                        }
                    }
                }
            }
        }
    }
}

private double minmod(double a, double b)
{
    if (a * b <= 0.0) return 0.0;
    return (fabs(a) < fabs(b)) ? a : b;
}

/// Centre of cell c of a box at the given level and origin, in half-fcu.
long[3] cellCentreHalf(const Forest F, const long[3] lo, int level, const int[3] c)
{
    long[3] hp = 0;
    immutable long cs = F.cellSize(level);
    foreach (d; 0 .. F.dim) hp[d] = 2 * lo[d] + (2 * c[d] + 1) * cs;
    return hp;
}

/// Maximum sensor value over the old cells that a leaf covers.
double leafSensorMax(const Forest F, OldSolution S, const Leaf L)
{
    double smax = 0.0;
    auto lo = F.leafLo(L);
    // The leaf's cells, or the old cells under them if the old cells are finer.
    int[3] n = 1;
    foreach (d; 0 .. F.dim) n[d] = F.bs[d];
    foreach (k; 0 .. n[2]) {
        foreach (j; 0 .. n[1]) {
            foreach (i; 0 .. n[0]) {
                OldBlock ob; int[3] ci;
                auto hp = cellCentreHalf(F, lo, L.level, [i, j, k]);
                if (!S.find(L.root, hp, ob, ci)) throw new Exception(format("No old cell under leaf %s", L));
                if (ob.level <= L.level) {
                    smax = max(smax, ob.sensor[ob.cellIndex(ci)]);
                } else {
                    // Old cells are finer: visit all of them under this cell.
                    immutable long ratio = 1L << (ob.level - L.level);
                    immutable long csOld = F.cellSize(ob.level);
                    foreach (c2; 0 .. (F.dim == 3 ? ratio : 1)) {
                        foreach (b2; 0 .. ratio) {
                            foreach (a2; 0 .. ratio) {
                                long[3] sub = [a2, b2, c2];
                                long[3] hq = 0;
                                foreach (d; 0 .. F.dim) {
                                    hq[d] = 2 * (lo[d] + [i, j, k][d] * F.cellSize(L.level)) + (2 * sub[d] + 1) * csOld;
                                }
                                OldBlock ob2; int[3] ci2;
                                if (!S.find(L.root, hq, ob2, ci2)) throw new Exception("No old cell under leaf cell");
                                smax = max(smax, ob2.sensor[ob2.cellIndex(ci2)]);
                            }
                        }
                    }
                }
            }
        }
    }
    return smax;
}

struct TransferStats {
    size_t injected, linear, averaged, fallbacks, unconserved;
}

/**
 * Transfer the old solution onto leaf L, whose grid is g. Returns data[var][cell]
 * with the geometry variables recomputed from g.
 */
double[][] transferToLeaf(const Forest F, OldSolution S, const Leaf L, StructuredGrid g,
                          const string[] vars, const VarIndex vi, bool linear,
                          bool axisymmetric, bool trueCentroids, ref TransferStats stats)
{
    immutable size_t nvars = vars.length;
    immutable size_t ncells = F.cellsPerLeaf();
    auto out_ = new double[][](nvars, ncells);
    auto lo = F.leafLo(L);
    immutable long cs = F.cellSize(L.level);
    int[3] n = 1;
    foreach (d; 0 .. F.dim) n[d] = F.bs[d];
    double[] val; val.length = nvars;
    // Conservation groups: the new cells refined from one old cell, or one new cell
    // coarsened from several. Each gets the old mass, momentum and total energy.
    ConsGroup[] groups;
    size_t[size_t] groupOfParent; // key: old block id * 2^32 + old cell index

    foreach (k; 0 .. n[2]) {
        foreach (j; 0 .. n[1]) {
            foreach (i; 0 .. n[0]) {
                int[3] c = [i, j, k];
                immutable size_t ic = i + n[0] * (j + cast(size_t) n[1] * k);
                auto hp = cellCentreHalf(F, lo, L.level, c);
                OldBlock ob; int[3] ci;
                if (!S.find(L.root, hp, ob, ci)) throw new Exception(format("No old cell for leaf %s cell %s", L, c));
                if (ob.level <= L.level) {
                    immutable size_t io = ob.cellIndex(ci);
                    foreach (v; 0 .. nvars) val[v] = ob.data[v][io];
                    if (linear && ob.level < L.level) {
                        auto lin = val.dup;
                        immutable long csOld = F.cellSize(ob.level);
                        foreach (d; 0 .. F.dim) {
                            immutable double offset = cast(double)(hp[d] - (2 * ob.lo[d] + (2 * ci[d] + 1) * csOld))
                                / (2.0 * csOld);
                            int[3] cm = ci, cp = ci;
                            cm[d] -= 1; cp[d] += 1;
                            immutable bool offLow = cm[d] < 0, offHigh = cp[d] >= ob.nc[d];
                            if ((offLow || offHigh) && (!ob.ghosts || transferLeafEdgeCells[d] > 0)) continue;
                            if (transferLeafEdgeCells[d] > 0 && (cm[d] / transferLeafEdgeCells[d] != ci[d] / transferLeafEdgeCells[d]
                                                                 || cp[d] / transferLeafEdgeCells[d] != ci[d] / transferLeafEdgeCells[d])) continue;
                            immutable size_t im = offLow ? ob.ghostIndex(2 * d, ci) : ob.cellIndex(cm),
                                ip = offHigh ? ob.ghostIndex(2 * d + 1, ci) : ob.cellIndex(cp);
                            if (isNaN(ob.data[vi.rho][im]) || isNaN(ob.data[vi.rho][ip])) continue; // no ghost cell there
                            foreach (v; 0 .. nvars) {
                                if (vi.isGeometry[v]) continue;
                                immutable double u0 = ob.data[v][io];
                                lin[v] += minmod(ob.data[v][ip] - u0, u0 - ob.data[v][im]) * offset;
                            }
                        }
                        if (physical(lin, vi)) {
                            val[] = lin[];
                            ++stats.linear;
                        } else {
                            ++stats.fallbacks;
                        }
                    } else {
                        ++stats.injected;
                    }
                    if (ob.level < L.level) {
                        immutable size_t key = (cast(size_t) ob.id << 32) + io;
                        if (auto gp = key in groupOfParent) {
                            groups[*gp].cells ~= ic;
                        } else {
                            ConsGroup grp;
                            grp.cells ~= ic;
                            cellConserved(ob.data, io, vi, grp.mass, grp.mom, grp.energy);
                            grp.oldVolume = ob.data[vi.vol][io];
                            groupOfParent[key] = groups.length;
                            groups ~= grp;
                        }
                    }
                } else {
                    ConsGroup grp;
                    grp.cells ~= ic;
                    averageOldCells(F, S, L, lo, cs, c, ob.level, vi, val, grp);
                    groups ~= grp;
                    ++stats.averaged;
                }
                normaliseMassFractions(val, vi);
                foreach (v; 0 .. nvars) out_[v][ic] = val[v];
            }
        }
    }
    setGeometry(F, g, out_, vi, axisymmetric, trueCentroids);
    foreach (ref grp; groups) {
        if (F.dim == 3) scaleToNewVolume(out_, grp, vi);
        if (!conserveGroup(out_, grp, vi)) ++stats.unconserved;
    }
    return out_;
}

/// New cells that together carry the conserved quantities of some old cells.
struct ConsGroup {
    size_t[] cells;
    double mass = 0.0, energy = 0.0;
    double[3] mom = [0.0, 0.0, 0.0];
    double oldVolume = 0.0; // of the old cells
}

/// Scale the group's conserved quantities by its new cells' volume over the old ones' (left alone if they
/// agree to round-off, as on any grid of parallelepipeds).
void scaleToNewVolume(const double[][] data, ref ConsGroup grp, const VarIndex vi)
{
    double v = 0.0;
    foreach (c; grp.cells) v += data[vi.vol][c];
    if (!(grp.oldVolume > 0.0) || fabs(v / grp.oldVolume - 1.0) < 1.0e-12) return;
    immutable double s = v / grp.oldVolume;
    grp.mass *= s;
    grp.energy *= s;
    foreach (ref m; grp.mom) m *= s;
}

/// Mass, momentum and total energy (rho * vol * (e + |v|^2/2)) of cell c.
private void cellConserved(const double[][] data, size_t c, const VarIndex vi,
                           out double mass, out double[3] mom, out double energy)
{
    immutable double m = data[vi.rho][c] * data[vi.vol][c];
    mass = m;
    double ke = 0.0;
    foreach (d; 0 .. 3) {
        mom[d] = 0.0;
        if (vi.vel[d] < 0) continue;
        immutable double u = data[vi.vel[d]][c];
        mom[d] = m * u;
        ke += 0.5 * u * u;
    }
    energy = (vi.e >= 0) ? m * (data[vi.e][c] + ke) : 0.0;
}

/**
 * Adjust the group's new cells so they carry exactly the group's mass
 * (density scaled), momentum (a common velocity shift) and total energy (a
 * common shift of e, or a scaling of e if a shift would make one negative).
 * The volumes must already be set. Returns false if the energy could not be
 * matched with positive e (the cells are then left with the matched mass and
 * momentum only).
 */
bool conserveGroup(double[][] data, const ref ConsGroup grp, const VarIndex vi)
{
    double m = 0.0;
    foreach (c; grp.cells) m += data[vi.rho][c] * data[vi.vol][c];
    if (!(m > 0.0) || !(grp.mass > 0.0)) return false;
    immutable double scale = grp.mass / m;
    foreach (c; grp.cells) data[vi.rho][c] *= scale;
    foreach (d; 0 .. 3) {
        if (vi.vel[d] < 0) continue;
        double p = 0.0;
        foreach (c; grp.cells) p += data[vi.rho][c] * data[vi.vol][c] * data[vi.vel[d]][c];
        immutable double du = (grp.mom[d] - p) / grp.mass;
        foreach (c; grp.cells) data[vi.vel[d]][c] += du;
    }
    if (vi.e < 0) return true;
    double ke = 0.0, ei = 0.0;
    foreach (c; grp.cells) {
        immutable double mc = data[vi.rho][c] * data[vi.vol][c];
        double k2 = 0.0;
        foreach (d; 0 .. 3) if (vi.vel[d] >= 0) k2 += 0.5 * data[vi.vel[d]][c] ^^ 2;
        ke += mc * k2;
        ei += mc * data[vi.e][c];
    }
    immutable double de = (grp.energy - ke - ei) / grp.mass;
    bool ok = true;
    foreach (c; grp.cells) if (!(data[vi.e][c] + de > 0.0)) ok = false;
    if (ok) {
        foreach (c; grp.cells) data[vi.e][c] += de;
        return true;
    }
    immutable double target = grp.energy - ke;
    if (!(target > 0.0) || !(ei > 0.0)) return false;
    foreach (c; grp.cells) data[vi.e][c] *= target / ei;
    return true;
}

private bool physical(const double[] val, const VarIndex vi)
{
    foreach (x; val) if (!isFinite(x)) return false;
    foreach (idx; [vi.rho, vi.p, vi.T, vi.e]) {
        if (idx >= 0 && !(val[idx] > 0.0)) return false;
    }
    return true;
}

private void normaliseMassFractions(double[] val, const VarIndex vi)
{
    if (vi.massf.length == 0) return;
    double sum = 0.0;
    foreach (idx; vi.massf) { val[idx] = max(0.0, val[idx]); sum += val[idx]; }
    if (sum > 0.0) foreach (idx; vi.massf) val[idx] /= sum;
}

/// Conservative average of the old cells under new cell c (coarsening).
private void averageOldCells(const Forest F, OldSolution S, const Leaf L, const long[3] lo, long cs,
                             const int[3] c, int oldLevel, const VarIndex vi, double[] val, ref ConsGroup grp)
{
    immutable size_t nvars = val.length;
    immutable long csOld = F.cellSize(oldLevel);
    immutable long ratio = cs / csOld;
    double vsum = 0.0, msum = 0.0, Esum = 0.0;
    double[3] momSum = 0.0;
    auto acc = new double[](nvars);
    acc[] = 0.0;
    foreach (c2; 0 .. (F.dim == 3 ? ratio : 1)) {
        foreach (b2; 0 .. ratio) {
            foreach (a2; 0 .. ratio) {
                long[3] sub = [a2, b2, c2];
                long[3] hq = 0;
                foreach (d; 0 .. F.dim) hq[d] = 2 * (lo[d] + c[d] * cs) + (2 * sub[d] + 1) * csOld;
                OldBlock ob; int[3] ci;
                if (!S.find(L.root, hq, ob, ci)) throw new Exception("No old cell under new cell");
                immutable size_t io = ob.cellIndex(ci);
                immutable double vol = ob.data[vi.vol][io];
                immutable double rho = ob.data[vi.rho][io];
                immutable double m = rho * vol;
                vsum += vol;
                msum += m;
                double ke = 0.0;
                foreach (d; 0 .. 3) {
                    if (vi.vel[d] < 0) continue;
                    immutable double u = ob.data[vi.vel[d]][io];
                    momSum[d] += m * u;
                    ke += 0.5 * u * u;
                }
                if (vi.e >= 0) Esum += m * (ob.data[vi.e][io] + ke);
                double gm, ge; double[3] gp;
                cellConserved(ob.data, io, vi, gm, gp, ge);
                grp.mass += gm; grp.energy += ge; grp.oldVolume += vol;
                foreach (d; 0 .. 3) grp.mom[d] += gp[d];
                foreach (v; 0 .. nvars) {
                    if (v == vi.rho) acc[v] += vol * rho;
                    else acc[v] += m * ob.data[v][io];
                }
            }
        }
    }
    foreach (v; 0 .. nvars) val[v] = (v == vi.rho) ? acc[v] / vsum : acc[v] / msum;
    double ke = 0.0;
    foreach (d; 0 .. 3) {
        if (vi.vel[d] < 0) continue;
        val[vi.vel[d]] = momSum[d] / msum;
        ke += 0.5 * val[vi.vel[d]] ^^ 2;
    }
    if (vi.e >= 0) val[vi.e] = Esum / msum - ke;
}

/// Cell centroids and volumes from the leaf grid, as FluidFVCell computes them.
void setGeometry(const Forest F, StructuredGrid g, double[][] data, const VarIndex vi,
                 bool axisymmetric, bool trueCentroids)
{
    immutable size_t nic = g.niv - 1, njc = g.njv - 1, nkc = (F.dim == 3) ? g.nkv - 1 : 1;
    foreach (k; 0 .. nkc) {
        foreach (j; 0 .. njc) {
            foreach (i; 0 .. nic) {
                immutable size_t ic = i + nic * (j + njc * k);
                Vector3 centroid;
                number vol;
                if (F.dim == 2) {
                    number area, iL, jL, minL;
                    xyplane_quad_cell_properties(g.vertices[g.single_index(i, j)], g.vertices[g.single_index(i+1, j)],
                                                 g.vertices[g.single_index(i+1, j+1)], g.vertices[g.single_index(i, j+1)],
                                                 centroid, area, iL, jL, minL);
                    vol = axisymmetric ? area * centroid.y : area;
                } else {
                    number iL, jL, kL;
                    hex_cell_properties(g.vertices[g.single_index(i, j, k)], g.vertices[g.single_index(i+1, j, k)],
                                        g.vertices[g.single_index(i+1, j+1, k)], g.vertices[g.single_index(i, j+1, k)],
                                        g.vertices[g.single_index(i, j, k+1)], g.vertices[g.single_index(i+1, j, k+1)],
                                        g.vertices[g.single_index(i+1, j+1, k+1)], g.vertices[g.single_index(i, j+1, k+1)],
                                        trueCentroids, centroid, vol, iL, jL, kL);
                }
                if (!(vol.re > 0.0)) {
                    throw new Exception(format("Non-positive volume %g in a new leaf cell (%d,%d,%d).", vol.re, i, j, k));
                }
                if (vi.pos[0] >= 0) data[vi.pos[0]][ic] = centroid.x.re;
                if (vi.pos[1] >= 0) data[vi.pos[1]][ic] = centroid.y.re;
                if (vi.pos[2] >= 0) data[vi.pos[2]][ic] = centroid.z.re;
                data[vi.vol][ic] = vol.re;
            }
        }
    }
}

/// Total mass, sum(rho * vol), of a data block.
double totalMass(const double[][] data, const VarIndex vi)
{
    double m = 0.0;
    foreach (c; 0 .. data[vi.rho].length) m += data[vi.rho][c] * data[vi.vol][c];
    return m;
}
