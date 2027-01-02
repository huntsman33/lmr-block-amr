/**
 * coarsefine.d: conservative coarse-fine joins between leaf blocks
 * (EILMER_PATCH_AMR.md §4.3). Compiled into lmr with -version=amr.
 *
 * A coarse-fine join is the face of a coarse leaf that is covered by the faces
 * of 2^(d-1) leaves one level finer. Three effects replace Stage A's
 * one-cell mapped copy there:
 *
 *   amr_prolong   (ghost-cell effect, fine side): each fine ghost cell lies
 *                 inside one coarse cell. It gets that cell's state plus a
 *                 limited linear correction, in the coarse block's index
 *                 space, so the 2^d ghost cells inside a coarse cell average
 *                 back to it.
 *   amr_restrict  (ghost-cell effect, coarse side): each coarse ghost cell
 *                 gets the conservative average of the 2^d fine cells it
 *                 covers (mass, momentum and total energy over true volumes).
 *   amr_reflux    (boundary-flux effect, coarse side): the coarse face flux is
 *                 replaced by the area-weighted sum of the fine face fluxes,
 *                 so whatever leaves a fine cell enters the coarse cell.
 *
 * The coarse face is matched to its fine faces on first use (geometry is not yet
 * computed when boundary conditions are built), by the corners that the 2^(d-1) fine
 * faces covering it share with it. (Their own midpoints would do on flat faces only: on
 * a 3D curved one they can lie nearer to another coarse face, where cells are thin.) Each
 * effect reads only interior cells and faces of other blocks, never their
 * ghost cells, so the result does not depend on the order in which blocks
 * apply their boundary conditions. Under MPI a partner on another rank is
 * read through this rank's proxy of it, kept current by halo.d; the reflux
 * then waits for the flux exchange (hook H11) instead of acting among the
 * post-flux actions.
 *
 * The boundary condition itself keeps the type "exchange_using_mapped_cells",
 * so the core treats it as an exchange: the faces are reconstructed across,
 * left out of the mass balance and frozen in the NK preconditioner.
 */

module lmr.amr.coarsefine;

import std.algorithm;
import std.conv;
import std.format;
import std.json;
import std.math;
import std.stdio;

import gas;
import geom;
import nm.number;
import ntypes.complex;
import util.json_helper;

import lmr.bc;
import lmr.flowstate;
import lmr.fluidblock;
import lmr.fluidfvcell;
import lmr.fvinterface;
import lmr.globalconfig;
import lmr.globaldata;
import lmr.sfluidblock;
import lmr.amr.halo : amrPartnerBlock, amrBlockIsLocal;
import core.atomic : atomicOp;
import core.time : MonoTime;

// --- Timing (LMR_AMR_VERBOSE): time and items (ghost cells or faces) per kind of effect ---

enum EffectKind { prolong, restrict, reflux }
__gshared bool amrTimeEffects;

/// True while a subcycled step (subcycle.d, hook H8) is in progress: coarse faces then keep
/// their own fluxes, and the flux registers below correct the coarse cells afterwards.
__gshared bool amrSubcycleActive;
shared long[3] amrEffectNs;
shared long[3] amrEffectItems;

private void addEffectTime(EffectKind k, MonoTime t0, size_t items)
{
    atomicOp!"+="(amrEffectNs[k], (MonoTime.currTime - t0).total!"nsecs");
    atomicOp!"+="(amrEffectItems[k], cast(long) items);
}

// --- Factories, called from the core factories (bc hooks) ---

/// The AMR ghost-cell effect named in jsonData, or null if it is not one of ours.
GhostCellEffect make_amr_GCE_from_json(JSONValue jsonData, int blk_id, int boundary)
{
    switch (jsonData["type"].str) {
    case "amr_prolong":
        return new GhostCellAmrProlong(blk_id, boundary, getJSONint(jsonData, "other_block", -1),
                                       face_index(getJSONstring(jsonData, "other_face", "none")));
    case "amr_restrict":
        return new GhostCellAmrRestrict(blk_id, boundary, otherBlocks(jsonData), otherFaces(jsonData));
    case "amr_copy":
        return new GhostCellAmrCopy(blk_id, boundary, otherBlocks(jsonData), otherFaces(jsonData));
    default:
        return null;
    }
}

/// The AMR boundary-flux effect named in jsonData, or null if it is not one of ours.
BoundaryFluxEffect make_amr_BFE_from_json(JSONValue jsonData, int blk_id, int boundary)
{
    switch (jsonData["type"].str) {
    case "amr_reflux":
        return new BFE_AmrReflux(blk_id, boundary, otherBlocks(jsonData), otherFaces(jsonData));
    default:
        return null;
    }
}

private int[] otherBlocks(JSONValue j)
{
    int[] ids;
    foreach (v; j["other_blocks"].array) ids ~= to!int(v.integer);
    return ids;
}

private int[] otherFaces(JSONValue j)
{
    int[] fs;
    foreach (v; j["other_faces"].array) fs ~= to!int(face_index(v.str));
    return fs;
}

// --- Geometry of a join ---

/// +1 for the east, north and top faces of a structured block; -1 for the others.
int outwardSign(int face) { return (face % 2 == 1) ? 1 : -1; }

/**
 * Cells per leaf, per direction, if prolongation is to treat leaf edges inside a coarse run block
 * as block edges (zero tangential slope there, as for a block of one leaf); 0: off. For tests only:
 * merged runs then give exactly the solution of unmerged ones (regrid.d, LMR_AMR_LEAF_EDGE_SLOPES).
 */
__gshared int[3] amrLeafEdgeCells = [0, 0, 0];

/// The structured block with this id: local, or this rank's proxy of a remote one (halo.d).
SFluidBlock localStructuredBlock(int id, string who)
{
    auto sb = amrPartnerBlock(id);
    if (sb is null) {
        throw new Error(format("%s: block %d is neither on this process nor proxied here " ~
                               "(coarse-fine joins across MPI ranks need a transient run).", who, id));
    }
    return sb;
}

/// The interior cell `depth` layers in from boundary face f (depth 0 touches f).
FluidFVCell cellBehind(SFluidBlock blk, int boundary, FVInterface f, size_t depth)
{
    immutable int s = outwardSign(boundary);
    FluidFVCell c0 = (s == 1) ? f.left_cell : f.right_cell;
    if (depth == 0) return c0;
    auto ijk = blk.to_ijk_indices_for_cell(c0.id);
    immutable int d = boundary / 2;
    immutable size_t[3] n = [blk.nic, blk.njc, blk.nkc];
    immutable long idx = cast(long) ijk[d] - s * cast(long) depth;
    if (idx < 0 || idx >= n[d]) {
        throw new Error(format("AMR coarse-fine join: block %d has too few cells across face %s " ~
                               "(needs %d).", blk.id, face_name[boundary], depth + 1));
    }
    ijk[d] = cast(size_t) idx;
    return blk.get_cell(ijk[0], ijk[1], ijk[2]);
}

/// The two ghost cells of boundary face f, nearest first.
FluidFVCell[2] ghostsOf(int boundary, FVInterface f)
{
    auto lst = (outwardSign(boundary) == 1) ? f.right_cells : f.left_cells;
    if (lst.length < 2) throw new Error("AMR coarse-fine join: expected two ghost-cell layers.");
    return [lst[0], lst[1]];
}

/// Index of the face in faces whose midpoint is nearest p.
size_t nearestFace(FVInterface[] faces, const Vector3 p)
{
    size_t best = 0;
    double dbest = double.infinity;
    foreach (i, f; faces) {
        immutable double dd = distance_between(f.pos, p).re;
        if (dd < dbest) { dbest = dd; best = i; }
    }
    return best;
}

/**
 * How the faces of a fine block's boundary lie in the coarse faces they are parts of: for each face, in the
 * order of bc.faces, the midpoint of its coarse face, and the corner it shares with that face. Worked out
 * from the fine block alone: its faces come in groups of 2 per direction, from the block's edge.
 */
struct FineFaceParents {
    Vector3[] midpoint;
    Vector3[] corner;
}

FineFaceParents parentFaces(SFluidBlock fine, int boundary)
{
    FineFaceParents r;
    immutable int dim = fine.myConfig.dimensions, dn = boundary / 2;
    immutable size_t[3] n = [fine.nic, fine.njc, fine.nkc];
    foreach (ff; fine.bc[boundary].faces) {
        auto ijk = fine.to_ijk_indices_for_cell(cellBehind(fine, boundary, ff, 0).id);
        size_t[3] lo = 0, own = 0; // vertex indices: the group's first corner, and the one this face has
        lo[dn] = own[dn] = (outwardSign(boundary) == 1) ? n[dn] : 0;
        int[2] dt; int nt = 0;
        foreach (d; 0 .. dim) {
            if (d == dn) continue;
            dt[nt++] = d;
            lo[d] = ijk[d] - ijk[d] % 2;
            own[d] = lo[d] + 2 * (ijk[d] % 2);
        }
        Vector3 mid = Vector3(0.0, 0.0, 0.0);
        foreach (q; 0 .. 1 << nt) {
            size_t[3] v = lo;
            foreach (t; 0 .. nt) v[dt[t]] += 2 * ((q >> t) & 1);
            mid += fine.get_vtx(v[0], v[1], v[2]).pos[0];
        }
        mid *= 1.0 / (1 << nt);
        r.midpoint ~= mid;
        r.corner ~= Vector3(fine.get_vtx(own[0], own[1], own[2]).pos[0]);
    }
    return r;
}

/// A coarse boundary face and the fine boundary faces that cover it.
struct JoinFace {
    FVInterface coarse;
    FVInterface[] fine;
    SFluidBlock[] fineBlk;
    int[] fineBoundary;
}

/**
 * Match every face on boundary `cface` of the coarse block with the faces of
 * the fine blocks (boundaries fineFaces) that cover it. Each coarse face must
 * receive exactly 2^(d-1) fine faces.
 */
JoinFace[] buildCoarseJoin(SFluidBlock coarse, int cface, int[] fineIds, int[] fineFaces, string who)
{
    auto cfaces = coarse.bc[cface].faces;
    auto joins = new JoinFace[](cfaces.length);
    foreach (i, f; cfaces) joins[i].coarse = f;
    foreach (k, fid; fineIds) {
        auto fb = localStructuredBlock(fid, who);
        auto parents = parentFaces(fb, fineFaces[k]);
        foreach (fi, ff; fb.bc[fineFaces[k]].faces) {
            auto i = nearestFace(cfaces, parents.midpoint[fi]);
            joins[i].fine ~= ff;
            joins[i].fineBlk ~= fb;
            joins[i].fineBoundary ~= fineFaces[k];
        }
    }
    immutable size_t nChildren = 1 << (coarse.myConfig.dimensions - 1);
    foreach (i, ref j; joins) {
        if (j.fine.length != nChildren) {
            throw new Error(format("%s: block %d face %s, boundary face %d has %d fine faces, expected %d.",
                                   who, coarse.id, face_name[cface], i, j.fine.length, nChildren));
        }
    }
    return joins;
}

// --- Prolongation (fine side) ---

private enum nq = 5; // rho, vel.x, vel.y, vel.z, p

private void primitives(const ref FlowState fs, ref number[nq] q)
{
    q[0] = fs.gas.rho;
    q[1] = fs.vel.x; q[2] = fs.vel.y; q[3] = fs.vel.z;
    q[4] = fs.gas.p;
}

/// The limited slope (per cell) from backward and forward differences a and b.
/// Van Albada as in onedinterp.d (Johnston), with the same epsilon scaling.
private number limitedSlope(number a, number b, number qq, double epsVA)
{
    number eps = qq * epsVA;
    number s = (a * b + fabs(a * b) + eps) / (a * a + b * b + eps);
    return s * 0.5 * (a + b);
}

/// The coarse cell behind one coarse face, with the neighbours that give its slopes.
private struct ProlongStencil {
    FluidFVCell c;
    // nbr[d][0] is the neighbour in the -d direction and nbr[d][1] in +d; null where there is
    // none inside the coarse block. In the face-normal direction the face side is `across`.
    FluidFVCell[2][3] nbr;
    FluidFVCell[] across;  // fine cells beyond the coarse face (2^d, restricted for the slope)
    int acrossSide;        // 0 or 1: which side of the normal direction is the face
    int dn;                // normal direction
}

private struct ProlongTarget {
    FluidFVCell ghost;
    size_t stencil;
    double[3] off; // offset of the ghost centre from the coarse centre, in coarse cells per direction
}

class GhostCellAmrProlong : GhostCellEffect {
public:
    /// Find the partner blocks' cells and faces now (otherwise done on first use).
    void prepare() { if (!ready) build(); }

    int coarseId;
    int coarseFace;

    this(int id, int boundary, int coarseId, int coarseFace)
    {
        super(id, boundary, "AmrProlong");
        this.coarseId = coarseId;
        this.coarseFace = coarseFace;
    }

    override string toString() const
    {
        return format("AmrProlong(coarse_block=%d, coarse_face=%s)", coarseId, face_name[coarseFace]);
    }

    override void apply_unstructured_grid(double t, int gtl, int ftl)
    {
        throw new Error("AmrProlong is only for structured blocks.");
    }

    override void apply_for_interface_unstructured_grid(double t, int gtl, int ftl, FVInterface f)
    {
        throw new Error("AmrProlong is only for structured blocks.");
    }

    // The NK preconditioner freezes exchange boundaries; nothing to do per face.
    override void apply_for_interface_structured_grid(double t, int gtl, int ftl, FVInterface f) {}

    override void apply_structured_grid(double t, int gtl, int ftl)
    {
        if (!ready) build();
        immutable MonoTime t0 = amrTimeEffects ? MonoTime.currTime : MonoTime.zero;
        scope(exit) if (amrTimeEffects) addEffectTime(EffectKind.prolong, t0, targets.length);
        auto gm = blk.myConfig.gmodel;
        immutable double epsVA = blk.myConfig.epsilon_van_albada;
        immutable int dim = blk.myConfig.dimensions;
        // Mass fractions and the temperatures of the energy modes have slopes too.
        immutable size_t nsp = (gm.n_species > 1) ? gm.n_species : 0, nmd = gm.n_modes, nx = nsp + nmd;
        void extras(FlowState* fs, number[] x)
        {
            foreach (i; 0 .. nsp) x[i] = fs.gas.massf[i];
            foreach (i; 0 .. nmd) x[nsp + i] = fs.gas.T_modes[i];
        }
        if (nx > 0 && xslope.length != stencils.length * dim * nx) {
            xslope.length = stencils.length * dim * nx;
            xc.length = nx; xm.length = nx; xp.length = nx;
        }
        // Slopes per stencil.
        foreach (si, ref st; stencils) {
            if (nx > 0) extras(st.c.fs, xc);
            number[nq] qc, qm, qp;
            primitives(*(st.c.fs), qc);
            number qq0 = fmax(1e-12, fabs(qc[0]));
            number qqv = fmax(1e-12, abs(st.c.fs.vel) + st.c.fs.gas.a);
            number qq4 = fmax(1e-12, fabs(qc[4]));
            foreach (d; 0 .. dim) {
                bool haveM, haveP;
                if (d == st.dn) {
                    number[nq] qa;
                    acrossAverage(st.across, gtl, qa);
                    if (st.acrossSide == 1) {
                        qp = qa; haveP = true;
                        if (st.nbr[d][0] !is null) { primitives(*(st.nbr[d][0].fs), qm); haveM = true; }
                    } else {
                        qm = qa; haveM = true;
                        if (st.nbr[d][1] !is null) { primitives(*(st.nbr[d][1].fs), qp); haveP = true; }
                    }
                } else {
                    if (st.nbr[d][0] !is null) { primitives(*(st.nbr[d][0].fs), qm); haveM = true; }
                    if (st.nbr[d][1] !is null) { primitives(*(st.nbr[d][1].fs), qp); haveP = true; }
                }
                foreach (v; 0 .. nq) {
                    if (haveM && haveP) {
                        number qq = (v == 0) ? qq0 : ((v == 4) ? qq4 : qqv);
                        slope[si][d][v] = limitedSlope(qc[v] - qm[v], qp[v] - qc[v], qq, epsVA);
                    } else {
                        // At the coarse block's edge: no limiter partner, so first order across it.
                        slope[si][d][v] = 0.0;
                    }
                }
                if (nx > 0) {
                    auto xs = xslope[(si * dim + d) * nx .. (si * dim + d + 1) * nx];
                    if (!(haveM && haveP)) { xs[] = to!number(0.0); continue; }
                    void side(int sd, number[] x)
                    {
                        if (d == st.dn && sd == st.acrossSide) {
                            x[] = to!number(0.0);
                            number mass = 0.0;
                            foreach (c; st.across) {
                                number m = c.fs.gas.rho * c.volume[gtl];
                                foreach (i; 0 .. nsp) x[i] += m * c.fs.gas.massf[i];
                                foreach (i; 0 .. nmd) x[nsp + i] += m * c.fs.gas.T_modes[i];
                                mass += m;
                            }
                            foreach (ref v; x) v /= mass;
                        } else {
                            extras(st.nbr[d][sd].fs, x);
                        }
                    }
                    side(0, xm);
                    side(1, xp);
                    foreach (i; 0 .. nx) {
                        number q = (i < nsp) ? to!number(1.0) : fmax(1e-12, fabs(xc[i]));
                        xs[i] = limitedSlope(xc[i] - xm[i], xp[i] - xc[i], q, epsVA);
                    }
                }
            }
        }
        // Ghost states.
        foreach (ref tg; targets) {
            auto st = &stencils[tg.stencil];
            auto gfs = tg.ghost.fs;
            gfs.copy_values_from(*(st.c.fs));
            number[nq] q;
            primitives(*(st.c.fs), q);
            foreach (d; 0 .. dim) {
                foreach (v; 0 .. nq) q[v] += slope[tg.stencil][d][v] * tg.off[d];
            }
            if (!(q[0].re > 0.0) || !(q[4].re > 0.0)) continue; // keep the injected state
            gfs.gas.rho = q[0];
            gfs.vel.set(q[1], q[2], q[3]);
            gfs.gas.p = q[4];
            if (nx > 0) {
                number sum = 0.0;
                foreach (i; 0 .. nx) {
                    number x = (i < nsp) ? gfs.gas.massf[i] : gfs.gas.T_modes[i - nsp];
                    number x0 = x;
                    foreach (d; 0 .. dim) x += xslope[(tg.stencil * dim + d) * nx + i] * tg.off[d];
                    if (i < nsp) {
                        x = fmax(0.0, x);
                        gfs.gas.massf[i] = x;
                        sum += x;
                    } else {
                        gfs.gas.T_modes[i - nsp] = (x.re > 0.0) ? x : x0;
                    }
                }
                foreach (i; 0 .. nsp) {
                    gfs.gas.massf[i] /= sum;
                    gfs.gas.rho_s[i] = gfs.gas.massf[i] * gfs.gas.rho;
                }
            }
            try {
                gm.update_thermo_from_rhop(gfs.gas);
                gm.update_sound_speed(gfs.gas);
                if (blk.myConfig.viscous) gm.update_trans_coeffs(gfs.gas);
            } catch (Exception e) {
                gfs.copy_values_from(*(st.c.fs));
            }
        }
    }

private:
    bool ready;
    ProlongStencil[] stencils;
    ProlongTarget[] targets;
    number[nq][3][] slope;
    number[] xslope, xc, xm, xp; // species and energy modes (none for a single-species gas)

    /// Volume-weighted primitives of the fine cells beyond the coarse face (for the slope only).
    void acrossAverage(FluidFVCell[] cells, int gtl, ref number[nq] qa)
    {
        foreach (v; 0 .. nq) qa[v] = 0.0;
        number vol = 0.0;
        foreach (c; cells) {
            number[nq] q;
            primitives(*(c.fs), q);
            number w = c.volume[gtl];
            foreach (v; 0 .. nq) qa[v] += w * q[v];
            vol += w;
        }
        foreach (v; 0 .. nq) qa[v] /= vol;
    }

    void build()
    {
        auto fine = cast(SFluidBlock) blk;
        if (fine is null) throw new Error("AmrProlong: block is not structured.");
        auto coarse = localStructuredBlock(coarseId, "AmrProlong");
        immutable int dim = blk.myConfig.dimensions;
        immutable int dn = coarseFace / 2;
        immutable int sigma = outwardSign(coarseFace);
        auto cfaces = coarse.bc[coarseFace].faces;
        size_t[size_t] stencilOfCoarseFace;
        immutable size_t[3] cn = [coarse.nic, coarse.njc, coarse.nkc];
        auto parents = parentFaces(fine, which_boundary);
        foreach (fi, ff; blk.bc[which_boundary].faces) {
            immutable size_t ci = nearestFace(cfaces, parents.midpoint[fi]);
            auto pf = cfaces[ci];
            size_t si;
            if (auto p = ci in stencilOfCoarseFace) {
                si = *p;
            } else {
                ProlongStencil st;
                st.c = cellBehind(coarse, coarseFace, pf, 0);
                st.dn = dn;
                st.acrossSide = (sigma == 1) ? 1 : 0;
                auto ijk = coarse.to_ijk_indices_for_cell(st.c.id);
                foreach (d; 0 .. dim) {
                    foreach (side; 0 .. 2) {
                        long idx = cast(long) ijk[d] + (side == 0 ? -1 : 1);
                        if (idx < 0 || idx >= cn[d]) continue;
                        if (amrLeafEdgeCells[d] > 0 && idx / amrLeafEdgeCells[d] != cast(long) ijk[d] / amrLeafEdgeCells[d]) continue;
                        size_t[3] q = ijk;
                        q[d] = cast(size_t) idx;
                        st.nbr[d][side] = coarse.get_cell(q[0], q[1], q[2]);
                    }
                }
                st.nbr[dn][st.acrossSide] = null;
                si = stencils.length;
                stencils ~= st;
                stencilOfCoarseFace[ci] = si;
            }
            // Fine cells beyond this coarse face: two layers behind each fine face covering it.
            foreach (d2; 0 .. 2) stencils[si].across ~= cellBehind(fine, which_boundary, ff, d2);
            // The two ghosts of this fine face sit inside the coarse cell: the nearer one
            // a quarter cell from the coarse centre towards the face, the other a quarter away.
            auto st = &stencils[si];
            auto g = ghostsOf(which_boundary, ff);
            // Across the face, the ghosts lie towards the coarse face's corner that the fine face shares.
            double[3] towards = 0.0;
            {
                auto ijk = coarse.to_ijk_indices_for_cell(st.c.id);
                double best = double.infinity;
                foreach (q; 0 .. 1 << dim) {
                    size_t[3] v = ijk;
                    foreach (d; 0 .. dim) v[d] += (q >> d) & 1;
                    if (((q >> dn) & 1) != (sigma == 1 ? 1 : 0)) continue;
                    immutable double dist = distance_between(coarse.get_vtx(v[0], v[1], v[2]).pos[0], parents.corner[fi]).re;
                    if (dist >= best) continue;
                    best = dist;
                    foreach (d; 0 .. dim) towards[d] = ((q >> d) & 1) ? 0.25 : -0.25;
                }
            }
            foreach (layer; 0 .. 2) {
                ProlongTarget tg;
                tg.ghost = g[layer];
                tg.stencil = si;
                tg.off[] = 0.0;
                tg.off[dn] = (layer == 0 ? 0.25 : -0.25) * sigma;
                foreach (d; 0 .. dim) {
                    if (d != dn) tg.off[d] = towards[d];
                }
                targets ~= tg;
            }
        }
        immutable size_t nAcross = 2 * (1 << (dim - 1));
        foreach (ref st; stencils) {
            if (st.across.length != nAcross) {
                throw new Error(format("AmrProlong: block %d face %s: a coarse cell of block %d has %d fine " ~
                                       "cells across its face, expected %d.", blk.id, face_name[which_boundary],
                                       coarseId, st.across.length, nAcross));
            }
        }
        slope.length = stencils.length;
        ready = true;
    }
}

// --- Restriction (coarse side) ---

/**
 * Set dst to the conservative average of the cells: density over volume;
 * velocity, mass fractions, mode energies and turbulence over mass; and the
 * internal energy from the averaged total energy. dst must already hold a
 * sensible state (its temperatures seed the thermodynamic update). msp and
 * mmod are workspace of at least the number of species and of energy modes.
 */
void conservativeAverage(ref FlowState dst, FluidFVCell[] cells, int gtl, GasModel gm, bool viscous,
                         number[] msp, number[] mmod)
{
    immutable size_t nsp = dst.gas.massf.length;
    immutable size_t nmodes = dst.gas.u_modes.length;
    assert(msp.length >= nsp && mmod.length >= nmodes, "conservativeAverage: workspace too small");
    number vol = 0.0, mass = 0.0, etot = 0.0;
    number mx = 0.0, my = 0.0, mz = 0.0;
    foreach (i; 0 .. nsp) msp[i] = 0.0;
    foreach (i; 0 .. nmodes) mmod[i] = 0.0;
    number mut = 0.0, kt = 0.0, S = 0.0;
    version(turbulence) { number[2] mturb; mturb[0] = 0.0; mturb[1] = 0.0; }
    foreach (c; cells) {
        auto fs = c.fs;
        number V = c.volume[gtl];
        number m = fs.gas.rho * V;
        vol += V;
        mass += m;
        mx += m * fs.vel.x; my += m * fs.vel.y; mz += m * fs.vel.z;
        number e = fs.gas.u + 0.5 * (fs.vel.x * fs.vel.x + fs.vel.y * fs.vel.y + fs.vel.z * fs.vel.z);
        foreach (i; 0 .. nmodes) e += fs.gas.u_modes[i];
        etot += m * e;
        foreach (i; 0 .. nsp) msp[i] += m * fs.gas.massf[i];
        foreach (i; 0 .. nmodes) mmod[i] += m * fs.gas.u_modes[i];
        version(turbulence) { foreach (i; 0 .. 2) mturb[i] += m * fs.turb[i]; }
        mut += V * fs.mu_t; kt += V * fs.k_t; S += V * fs.S;
    }
    dst.gas.rho = mass / vol;
    dst.vel.set(mx / mass, my / mass, mz / mass);
    number ke = 0.5 * (dst.vel.x * dst.vel.x + dst.vel.y * dst.vel.y + dst.vel.z * dst.vel.z);
    number umodes = 0.0;
    foreach (i; 0 .. nmodes) { dst.gas.u_modes[i] = mmod[i] / mass; umodes += dst.gas.u_modes[i]; }
    dst.gas.u = etot / mass - ke - umodes;
    foreach (i; 0 .. nsp) dst.gas.massf[i] = msp[i] / mass;
    version(turbulence) { foreach (i; 0 .. 2) dst.turb[i] = mturb[i] / mass; }
    dst.mu_t = mut / vol; dst.k_t = kt / vol; dst.S = S / vol;
    gm.update_thermo_from_rhou(dst.gas);
    gm.update_sound_speed(dst.gas);
    if (viscous) gm.update_trans_coeffs(dst.gas);
}

class GhostCellAmrRestrict : GhostCellEffect {
public:
    /// Find the partner blocks' cells and faces now (otherwise done on first use).
    void prepare() { if (!ready) build(); }

    int[] fineIds;
    int[] fineFaces;

    this(int id, int boundary, int[] fineIds, int[] fineFaces)
    {
        super(id, boundary, "AmrRestrict");
        if (fineIds.length != fineFaces.length || fineIds.length == 0) {
            throw new Error("AmrRestrict: other_blocks and other_faces must be non-empty and of equal length.");
        }
        this.fineIds = fineIds.dup;
        this.fineFaces = fineFaces.dup;
    }

    override string toString() const
    {
        return format("AmrRestrict(fine_blocks=%s)", fineIds);
    }

    override void apply_unstructured_grid(double t, int gtl, int ftl)
    {
        throw new Error("AmrRestrict is only for structured blocks.");
    }

    override void apply_for_interface_unstructured_grid(double t, int gtl, int ftl, FVInterface f)
    {
        throw new Error("AmrRestrict is only for structured blocks.");
    }

    override void apply_for_interface_structured_grid(double t, int gtl, int ftl, FVInterface f) {}

    override void apply_structured_grid(double t, int gtl, int ftl)
    {
        if (!ready) build();
        immutable MonoTime t0 = amrTimeEffects ? MonoTime.currTime : MonoTime.zero;
        scope(exit) if (amrTimeEffects) addEffectTime(EffectKind.restrict, t0, 2 * ghosts.length);
        auto gm = blk.myConfig.gmodel;
        immutable bool viscous = blk.myConfig.viscous;
        foreach (i, ref g; ghosts) {
            foreach (layer; 0 .. 2) {
                auto gfs = g[layer].fs;
                auto src = sources[i][layer];
                // Seed with a fine cell's state, so the update starts from sensible temperatures.
                gfs.copy_values_from(*(src[0].fs));
                try {
                    conservativeAverage(*gfs, src, gtl, gm, viscous, wsp, wmod);
                } catch (Exception e) {
                    gfs.copy_values_from(*(src[0].fs));
                }
            }
        }
    }

private:
    bool ready;
    FluidFVCell[2][] ghosts;
    FluidFVCell[][2][] sources; // per coarse face, per ghost layer: the fine cells it covers
    number[] wsp, wmod;         // workspace for conservativeAverage

    void build()
    {
        auto coarse = cast(SFluidBlock) blk;
        if (coarse is null) throw new Error("AmrRestrict: block is not structured.");
        auto joins = buildCoarseJoin(coarse, which_boundary, fineIds, fineFaces, "AmrRestrict");
        ghosts.length = joins.length;
        sources.length = joins.length;
        wsp.length = blk.myConfig.gmodel.n_species;
        wmod.length = blk.myConfig.gmodel.n_modes;
        foreach (i, ref j; joins) {
            ghosts[i] = ghostsOf(which_boundary, j.coarse);
            foreach (k, ff; j.fine) {
                foreach (layer; 0 .. 2) {
                    // Coarse ghost layer n covers fine depths 2n and 2n+1.
                    foreach (d2; 0 .. 2) {
                        sources[i][layer] ~= cellBehind(j.fineBlk[k], j.fineBoundary[k], ff, 2 * layer + d2);
                    }
                }
            }
        }
        ready = true;
    }
}

// --- Same-level copy (run blocks, EILMER_PATCH_AMR.md §19) ---

/**
 * A face whose same-level neighbours do not match it whole (a run block next to smaller blocks of
 * its level, or the reverse): each ghost cell, two layers deep, takes the flow state of the partner
 * cell in its place, as a full-face copy does, from whichever partner block lies across that part of
 * the face. Its geometry is copied once (prepare, before the stencils are worked out). Both sides
 * then compute the same face fluxes from the same data, so the join conserves without refluxing.
 * As with a full-face copy, the ghost cells are marked interior to the domain, and the core's later
 * exchanges reach them through hooks H15-H17 (halo.d): viscous gradients (so the viscous fluxes at
 * the face are two-sided and the same on both sides), shock detector values, and mu_t and k_t.
 */
class GhostCellAmrCopy : GhostCellEffect {
public:
    /// Match the ghost cells with their partner cells and copy their geometry now.
    void prepare() { if (!ready) build(); }

    /// Copy the partner cells' geometry into the ghost cells again (after the block's geometry was
    /// computed afresh, which extrapolates every ghost cell).
    void refreshGeometry()
    {
        if (!ready) { build(); return; }
        foreach (i, g; ghosts) g.copy_values_from(sources[i], CopyDataOption.grid);
    }

    int[] otherIds;
    int[] otherFaces;

    this(int id, int boundary, int[] otherIds, int[] otherFaces)
    {
        super(id, boundary, "AmrCopy");
        if (otherIds.length != otherFaces.length || otherIds.length == 0) {
            throw new Error("AmrCopy: other_blocks and other_faces must be non-empty and of equal length.");
        }
        this.otherIds = otherIds.dup;
        this.otherFaces = otherFaces.dup;
    }

    override string toString() const
    {
        return format("AmrCopy(other_blocks=%s)", otherIds);
    }

    override void apply_unstructured_grid(double t, int gtl, int ftl)
    {
        throw new Error("AmrCopy is only for structured blocks.");
    }

    override void apply_for_interface_unstructured_grid(double t, int gtl, int ftl, FVInterface f)
    {
        throw new Error("AmrCopy is only for structured blocks.");
    }

    override void apply_for_interface_structured_grid(double t, int gtl, int ftl, FVInterface f) {}

    override void apply_structured_grid(double t, int gtl, int ftl)
    {
        if (!ready) build();
        foreach (i, g; ghosts) g.fs.copy_values_from(*(sources[i].fs));
    }

    /// H15: the partner cells' viscous gradients, as exchange_viscous_gradient_phase2 gives a full-face copy.
    void copyGradients()
    {
        if (!ready) build();
        foreach (i, g; ghosts) g.grad.copy_values_from(*(sources[i].grad));
    }

    /// H16: the partner cells' shock detector values.
    void copyShock()
    {
        if (!ready) build();
        foreach (i, g; ghosts) g.fs.S = sources[i].fs.S;
    }

    /// H17: the partner cells' turbulent viscosity and conductivity.
    void copyTurbulentTransprops()
    {
        if (!ready) build();
        foreach (i, g; ghosts) { g.fs.mu_t = sources[i].fs.mu_t; g.fs.k_t = sources[i].fs.k_t; }
    }

    /// The partner cells behind the ghost cells (for the halo, which fills remote ones).
    const(FluidFVCell)[] partnerCells() { if (!ready) build(); return sources; }

    /// Test switch LMR_AMR_CHECK_COPY_FLUX=1 (halo.d): the largest difference, relative to the larger
    /// value, between a flux of this join's faces and the same flux of the partner face in its place.
    /// Both sides compute it from the same data, so it is zero up to round-off. Partners on other MPI
    /// ranks are skipped (their proxies compute no fluxes); that rank checks the same pair.
    double fluxMismatch()
    {
        if (!ready) build();
        double worst = 0.0;
        foreach (pr; pairs) {
            foreach (q; 0 .. pr[0].F.length) {
                immutable double a = pr[0].F[q].re, b = pr[1].F[q].re;
                immutable double scale = fmax(fabs(a), fabs(b));
                if (scale > 0.0) worst = fmax(worst, fabs(a - b) / scale);
            }
        }
        return worst;
    }

private:
    bool ready;
    FluidFVCell[] ghosts, sources;
    FVInterface[2][] pairs; // each face of this join and the partner face in its place, if that is on this rank

    void build()
    {
        auto me = cast(SFluidBlock) blk;
        if (me is null) throw new Error("AmrCopy: block is not structured.");
        // The partners' faces on their joined boundaries, with their blocks.
        FVInterface[] pfaces;
        SFluidBlock[] pblk;
        int[] pbnd;
        foreach (k, id; otherIds) {
            auto ob = localStructuredBlock(id, "AmrCopy");
            foreach (f; ob.bc[otherFaces[k]].faces) { pfaces ~= f; pblk ~= ob; pbnd ~= otherFaces[k]; }
        }
        ghosts.length = 0;
        sources.length = 0;
        foreach (ff; blk.bc[which_boundary].faces) {
            immutable size_t j = nearestFace(pfaces, ff.pos);
            // The faces coincide: their midpoints agree to round-off of the face size.
            immutable double tol = 1.0e-6 * fmax(ff.length.re, 1.0e-300);
            if (distance_between(pfaces[j].pos, ff.pos).re > tol) {
                throw new Error(format("AmrCopy: block %d face %s has no matching face on blocks %s.",
                                       blk.id, face_name[which_boundary], otherIds));
            }
            if (amrBlockIsLocal(pblk[j].id)) pairs ~= [ff, pfaces[j]];
            auto g = ghostsOf(which_boundary, ff);
            foreach (layer; 0 .. 2) {
                auto src = cellBehind(pblk[j], pbnd[j], pfaces[j], layer);
                g[layer].copy_values_from(src, CopyDataOption.grid);
                g[layer].is_interior_to_domain = true; // as a full-face copy marks its ghost cells
                ghosts ~= g[layer];
                sources ~= src;
            }
        }
        ready = true;
    }
}

// --- Refluxing (coarse side) ---

class BFE_AmrReflux : BoundaryFluxEffect {
public:
    /// Find the partner blocks' cells and faces now (otherwise done on first use).
    void prepare() { if (!ready) build(); }

    int[] fineIds;
    int[] fineFaces;

    this(int id, int boundary, int[] fineIds, int[] fineFaces)
    {
        super(id, boundary, "AmrReflux");
        if (fineIds.length != fineFaces.length || fineIds.length == 0) {
            throw new Error("AmrReflux: other_blocks and other_faces must be non-empty and of equal length.");
        }
        this.fineIds = fineIds.dup;
        this.fineFaces = fineFaces.dup;
    }

    override string toString() const
    {
        return format("AmrReflux(fine_blocks=%s)", fineIds);
    }

    override void apply_unstructured_grid(double t, int gtl, int ftl)
    {
        throw new Error("AmrReflux is only for structured blocks.");
    }

    override void apply_for_interface_unstructured_grid(double t, int gtl, int ftl, FVInterface f)
    {
        throw new Error("AmrReflux is only for structured blocks.");
    }

    // In the NK preconditioner the coarse face keeps its own flux (its local dependence).
    override void apply_for_interface_structured_grid(double t, int gtl, int ftl, FVInterface f) {}

    override void apply_structured_grid(double t, int gtl, int ftl)
    {
        // Under MPI the fine fluxes of remote partners arrive later (hook H11), which refluxes.
        if (GlobalConfig.in_mpi_context || (amrSubcycleActive && deferred)) return;
        reflux(gtl);
    }

    /// Subcycling: the fine partners step with a smaller time step than this block, so the
    /// join is corrected from the flux registers after the step instead of refluxed now.
    bool deferred;

    // --- Flux registers for subcycling (subcycle.d) ---
    // Over one step of the coarse level, cInt holds the time integral of each coarse
    // face's flux times its area, and fInt that of the fine faces covering it (over the
    // fine substeps). correct() then puts the difference into the coarse cells, so
    // what left the fine cells is what entered the coarse ones.

    /// The coarse block's cells that correct() changes.
    FluidFVCell[] correctedCells()
    {
        if (!ready) build();
        FluidFVCell[] cells;
        foreach (ref j; joins) cells ~= cellBehind(cast(SFluidBlock) blk, which_boundary, j.coarse, 0);
        return cells;
    }

    void clearRegisters()
    {
        if (!ready) build();
        immutable size_t nq = joins.length ? joins[0].coarse.F.length : 0;
        if (cInt.length != joins.length) { cInt.length = joins.length; fInt.length = joins.length; }
        foreach (i; 0 .. joins.length) {
            cInt[i].length = nq; fInt[i].length = nq;
            cInt[i][] = to!number(0.0); fInt[i][] = to!number(0.0);
        }
    }

    /// Add w times the coarse faces' fluxes (w: the stage's weight times the coarse time step).
    void recordCoarse(int gtl, double w)
    {
        foreach (i, ref j; joins) {
            number wa = w * j.coarse.area[gtl];
            foreach (q; 0 .. cInt[i].length) cInt[i][q] += wa * j.coarse.F[q];
        }
    }

    /// Add w times the fine faces' fluxes (w: the stage's weight times the fine time step).
    void recordFine(int gtl, double w)
    {
        foreach (i, ref j; joins) {
            foreach (k, ff; j.fine) {
                number wa = w * sign[i][k] * ff.area[gtl];
                foreach (q; 0 .. fInt[i].length) fInt[i][q] += wa * ff.F[q];
            }
        }
    }

    /// Put the difference of the integrated fluxes into U[0] of the coarse cells (not decoded).
    void correct(int gtl)
    {
        immutable double s = outwardSign(which_boundary);
        foreach (i, ref j; joins) {
            auto c = cellBehind(cast(SFluidBlock) blk, which_boundary, j.coarse, 0);
            number vinv = 1.0 / c.volume[gtl];
            auto U = c.U[0];
            foreach (q; 0 .. cInt[i].length) U[q] -= s * (fInt[i][q] - cInt[i][q]) * vinv;
        }
    }

    /// Replace each coarse face flux by the area-weighted sum of the fine face fluxes.
    void reflux(int gtl)
    {
        if (!ready) build();
        immutable MonoTime t0 = amrTimeEffects ? MonoTime.currTime : MonoTime.zero;
        scope(exit) if (amrTimeEffects) addEffectTime(EffectKind.reflux, t0, joins.length);
        foreach (i, ref j; joins) {
            auto F = j.coarse.F;
            foreach (q; 0 .. F.length) F[q] = 0.0;
            number Ac = j.coarse.area[gtl];
            foreach (k, ff; j.fine) {
                number w = sign[i][k] * ff.area[gtl] / Ac;
                foreach (q; 0 .. F.length) F[q] += w * ff.F[q];
            }
        }
    }

private:
    bool ready;
    JoinFace[] joins;
    double[][] sign; // +1 where the fine face normal points the same way as the coarse one
    number[][] cInt, fInt; // flux registers (subcycling), per join and conserved quantity

    void build()
    {
        auto coarse = cast(SFluidBlock) blk;
        if (coarse is null) throw new Error("AmrReflux: block is not structured.");
        joins = buildCoarseJoin(coarse, which_boundary, fineIds, fineFaces, "AmrReflux");
        sign.length = joins.length;
        foreach (i, ref j; joins) {
            foreach (ff; j.fine) sign[i] ~= (dot(j.coarse.n, ff.n).re >= 0.0) ? 1.0 : -1.0;
        }
        ready = true;
    }
}
