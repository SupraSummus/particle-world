//! Corrections coarse to fine: a correction crosses a bond an iteration, so
//! what is far moves late, and a trunk is rubber. Awake matter is grouped,
//! at each level, by the cells of the grids particles are found by, and by
//! what is bonded together within each, anew each step: so a group is a
//! function of where matter is and what holds it, not of how it was
//! generated. A group moves as a rigid piece, and turns. Each substep, a
//! cycle over the levels (a V-cycle: down settling, up correcting) finds
//! the groups' moves that best settle what is unsettled, linearised;
//! then each particle settles its own (sim.rs).
//!
//! What is settled is a substep's: the particles as near where they would
//! go as their constraints let them. Each constraint is the particles'
//! own, strained as far and as stiff as their iterations take it to be,
//! lest the two fight (README.md).

use std::sync::atomic::{AtomicBool, Ordering::Relaxed};

use super::{Edge, Point, Poses, spread};
use crate::turn::{Mat, V3, add, dot, sub, turned};
use crate::{Bond, NONE};

type V6 = [f64; 6];
type M6 = [[f64; 6]; 6];

/**
 * The finest groups' cells, 2^FIRST finest cells wide, 2 m: what is nearer
 * each particle settles well enough on its own. Twice as wide, a post 4 m
 * high was a group or two, and its own iterations too slow for it.
 */
const FIRST: u8 = 3;

/** Each level's groups, coarsest last. */
pub(super) struct Groups {
    levels: Vec<Level>,
    /** Of each awake particle's edges, those that may move groups: bonds between groups, and contacts. Particle `i`'s are `edges[from[i]..from[i + 1]]`. */
    from: Vec<usize>,
    edges: Vec<u32>,
}

struct Level {
    /** The group of each awake particle. */
    of: Vec<u32>,
    /** Each group's centre of mass, as the step began. */
    centre: Vec<[f64; 3]>,
    /** Its block of the linearised system: its inertia, and the bonds out of it; contacts pressed in are added each substep. And inverted. */
    block: Vec<M6>,
    inverse: Vec<M6>,
    /** The group of the next level each is in, and how it moves as that one does. */
    up: Vec<u32>,
    carry: Vec<M6>,
    /** The blocks joining it to its neighbours, by neighbour. */
    off: Vec<Vec<(u32, M6)>>,
}

/** The awake particles' masses, inertias about the world's axes, and constraints: what the groups are made of. */
pub(super) struct Matter<'a> {
    pub awake: usize,
    pub w: &'a [f32],
    /** How easily each turns, the way it turns most easily. */
    pub nimble: &'a [f32],
    pub inertia: &'a [Mat],
    /** Each one's friction. */
    pub mu: &'a [f32],
    pub edges: &'a [Vec<Edge>],
    pub bonds: &'a [Option<Bond>],
    pub h: f32,
    pub substeps: usize,
    pub threads: usize,
}

impl Matter<'_> {
    /** Whether particle `i` is bonded to any: one bonded to none is of no group. */
    fn bonded(&self, i: usize) -> bool {
        self.edges[i].iter().any(|e| e.bond != NONE)
    }

    /**
     * The bond `e` of particle `i`, as its group takes it, `at` where the
     * particles are: what the particles settle (Poses::strain), as `i`
     * sees it. From its centre to where the bond holds; how far its point
     * is from the other's, and how it is turned past where the other
     * holds it; and how stiff the bond is, pulled and turned: as one
     * iteration takes it to be to the two. Pulled along the line between
     * them, they only move; across it, and turned, they turn too, as
     * easily as they turn the way they turn most easily: so never
     * stiffer to a group than to its particles.
     */
    fn hold(&self, at: &Poses, i: usize, e: &Edge) -> (V3, V3, V3, [[f64; 3]; 3], f64) {
        let (j, bond) = (e.other as usize, self.bonds[e.bond as usize].as_ref().expect("a bond"));
        let (ra, rb, apart, off) = if e.first { at.strain(bond, i, j) } else { at.strain(bond, j, i) };
        let (ri, rj, side) = if e.first { (ra, rb, 1.0) } else { (rb, ra, -1.0) };
        let stiff = |give: f32, compliance: f32| 1.0 / (f64::from(give) + f64::from(compliance) / f64::from(self.h * self.h));
        let (give, turning) = (self.w[i] + self.w[j], self.nimble[i] + self.nimble[j]);
        let along = stiff(give, bond.compliance);
        let across = stiff(give + dot(ri, ri) * self.nimble[i] + dot(rj, rj) * self.nimble[j], bond.compliance);
        let between = sub(ri, rj);
        let n = between.map(|c| f64::from(c) / f64::from(dot(between, between).sqrt()).max(1e-9));
        let pulled = std::array::from_fn(|a| std::array::from_fn(|b| (along - across) * n[a] * n[b] + if a == b { across } else { 0.0 }));
        (ri, apart.map(|c| c * side), off.map(|c| c * side), pulled, stiff(turning, bond.twist))
    }
}

impl Groups {
    /** The groups of `matter`, `poses` where it is; `at` in fixed point: the cells they are in. */
    pub(super) fn new(matter: &Matter, poses: &Poses, at: &[crate::Pos]) -> Groups {
        let (n, x) = (matter.awake, &poses.x);
        // Cells are as wide as a power of two units: which one is a shift (World::cell).
        let cell = |i: usize, level: u8| {
            let bits = ((crate::size(level) * crate::UNIT) as i64).trailing_zeros();
            at[i].map(|p| p >> bits)
        };
        let mut bonded: Vec<(usize, usize)> = (0..n)
            .flat_map(|i| {
                matter.edges[i]
                    .iter()
                    .filter(move |e| e.bond != NONE && i < e.other as usize && (e.other as usize) < n)
                    .map(move |e| (i, e.other as usize))
            })
            .collect();
        let mut levels: Vec<Level> = Vec::new();
        let mut count = n;
        // Joined as each level's cells join them, coarser ones joining more.
        let mut root: Vec<usize> = (0..n).collect();
        for level in FIRST..=crate::ROOT {
            fn find(root: &mut [usize], mut i: usize) -> usize {
                while root[i] != i {
                    root[i] = root[root[i]];
                    i = root[i];
                }
                i
            }
            for &(i, j) in &bonded {
                if cell(i, level) == cell(j, level) {
                    let (a, b) = (find(&mut root, i), find(&mut root, j));
                    root[a.max(b)] = a.min(b);
                }
            }
            let mut label = vec![u32::MAX; n];
            let mut of = vec![0u32; n];
            let mut groups = 0;
            for (i, of) in of.iter_mut().enumerate() {
                let r = find(&mut root, i);
                if label[r] == u32::MAX {
                    label[r] = groups;
                    groups += 1;
                }
                *of = label[r];
            }
            // Pairs already together stay so above.
            bonded.retain(|&(i, j)| of[i] != of[j]);
            if groups as usize == count {
                continue;
            }
            count = groups as usize;
            let next = match levels.last_mut() {
                None => Level::new(matter, poses, of, count),
                Some(below) => Level::above(below, matter, x, of, count),
            };
            levels.push(next);
            // All bonded together that ever will be: coarser cells join no more.
            if bonded.is_empty() {
                break;
            }
        }

        let (mut from, mut edges) = (vec![0], Vec::new());
        if let Some(finest) = levels.first() {
            for i in 0..n {
                let between = |e: &Edge| e.bond == NONE || (e.other as usize) >= n || finest.of[i] != finest.of[e.other as usize];
                edges.extend(matter.edges[i].iter().enumerate().filter(|(_, e)| between(e)).map(|(k, _)| k as u32));
                from.push(edges.len());
            }
        }
        Groups { levels, from, edges }
    }

    /**
     * Moves the awake particles `at`, where they would go, by their
     * groups, coarsest first: each level's moves that best settle what
     * the moves before left unsettled. `touches`: where each pair meets.
     */
    pub(super) fn correct(
        &self,
        matter: &Matter,
        at: &mut Poses,
        was: (&[V3], &[Mat]),
        touches: &[Vec<Point>],
        broken: &[Vec<AtomicBool>],
    ) {
        let Some(finest) = self.levels.first() else { return };
        // About where each group is now: a particle alone does not turn.
        let centre = finest.centres(matter, &at.x);
        // What is unsettled, a force on each particle's group, and a turn
        // about its centre; and how stiff its contacts pressed in now are,
        // the other end held: found on threads.
        let poses = &*at;
        let each = |i: usize| {
            let (x, centre) = (&poses.x, centre[finest.of[i] as usize]);
            let (mut f, mut pressed) = ([0.0; 6], None);
            // A particle bonded to none is of no group: it settles its own.
            if !matter.bonded(i) {
                return (f, pressed);
            }
            // Not bonds within a group: one pulls its ends alike and opposite, no force on the group, nor a turn.
            for &k in &self.edges[self.from[i]..self.from[i + 1]] {
                let e = &matter.edges[i][k as usize];
                if broken[i][k as usize].load(Relaxed) {
                    continue;
                }
                if e.bond != NONE {
                    // Pulled back to where the other's point is, and turned back to as the other holds it.
                    let (ri, apart, turned, stiff, stiff_turn) = matter.hold(poses, i, e);
                    let pull: [f64; 3] = std::array::from_fn(|a| -(0..3).map(|b| stiff[a][b] * f64::from(apart[b])).sum::<f64>());
                    let twist = cross(arm(add(x[i], ri, 1.0), centre), pull);
                    (0..3).for_each(|a| (f[a], f[a + 3]) = (f[a] + pull[a], f[a + 3] + twist[a] - stiff_turn * f64::from(turned[a])));
                    continue;
                }
                // Where two meet, what particles ask (Poses::close), as stiff as their own iteration takes
                // it to be: pushed out; and held from sliding, if friction is enough to hold it; else
                // pushed against its sliding too, by as much as it is pushed out, times friction.
                let j = e.other as usize;
                for point in &touches[e.pair as usize] {
                    let (n, ri, rj, _) = poses.touch(i, j, point, e.first);
                    let ends = ((i, ri), (j, rj));
                    let Some(push) = poses.close(matter.w, ends.0, ends.1, n.map(|c| -c * point.depth), 0.0, f32::MAX) else { continue };
                    let slid = poses.slid(was, point, e.first, ends.0, ends.1, n);
                    let (far, mu) = (dot(slid, slid).sqrt(), matter.mu[i].min(matter.mu[j]));
                    let rub = poses.close(matter.w, ends.0, ends.1, slid, 0.0, mu * push.hard).filter(|rub| rub.hard < mu * push.hard);
                    let (n, along) = (n.map(f64::from), slid.map(|c| f64::from(c / far.max(1e-9))));
                    let from = arm(add(x[i], ri, 1.0), centre);
                    let block = pressed.get_or_insert([[0.0; 6]; 6]);
                    // Pushed `way`, so stiff, by how far it is along `by`: `far`, less as its group moves.
                    let mut pushed = |stiff: f32, far: f32, way: [f64; 3], by: [f64; 3]| {
                        let (stiff, lever) = (f64::from(stiff), lever(from, way));
                        (0..6).for_each(|a| f[a] += stiff * f64::from(far) * lever[a]);
                        add_point(block, &std::array::from_fn(|a| std::array::from_fn(|b| stiff * way[a] * by[b])), from, from);
                    };
                    let out = push.hard / point.depth;
                    match rub {
                        Some(rub) => {
                            pushed(out, point.depth, n, n);
                            pushed(rub.hard / far, -far, along, along);
                        }
                        None => pushed(out, point.depth, std::array::from_fn(|a| n[a] - f64::from(mu) * along[a]), n),
                    }
                }
            }
            (f, pressed)
        };
        let found: Vec<(V6, Option<M6>)> = spread(matter.threads, matter.awake, 256, each);
        let mut rest: Vec<V6> = vec![[0.0; 6]; centre.len()];
        // Each level's blocks with the contacts pressed in now: a contact
        // left out, groups would press into what it meets, and what is
        // pushed out again would fly off.
        let mut pressed: Vec<Option<M6>> = vec![None; centre.len()];
        for (i, (f, k)) in found.iter().enumerate() {
            let g = finest.of[i] as usize;
            (0..6).for_each(|a| rest[g][a] += f[a]);
            if let Some(k) = k {
                let into = pressed[g].get_or_insert([[0.0; 6]; 6]);
                (0..6).for_each(|r| (0..6).for_each(|c| into[r][c] += k[r][c]));
            }
        }
        // Up the levels, each group's moved as the group it is in moves;
        // only the blocks of groups pressed are changed, and inverted anew.
        let mut blocks: Vec<Vec<Option<(M6, M6)>>> = Vec::with_capacity(self.levels.len());
        for (k, level) in self.levels.iter().enumerate() {
            let changed = pressed.iter().enumerate().map(|(g, p)| {
                p.map(|p| {
                    let b: M6 = std::array::from_fn(|r| std::array::from_fn(|c| level.block[g][r][c] + p[r][c]));
                    (b, inverse(&b))
                })
            });
            blocks.push(changed.collect());
            if let Some(next) = self.levels.get(k + 1) {
                let mut up: Vec<Option<M6>> = vec![None; next.centre.len()];
                for (g, p) in pressed.iter().enumerate() {
                    if let Some(p) = p {
                        let m = product(&transposed(&level.carry[g]), &product(p, &level.carry[g]));
                        let into = up[level.up[g] as usize].get_or_insert([[0.0; 6]; 6]);
                        (0..6).for_each(|r| (0..6).for_each(|c| into[r][c] += m[r][c]));
                    }
                }
                pressed = up;
            }
        }
        let moves = self.cycle(0, &rest, &blocks);
        for i in (0..matter.awake).filter(|&i| matter.bonded(i)) {
            let g = finest.of[i] as usize;
            let m = &moves[g];
            let turn = cross([m[3], m[4], m[5]], arm(at.x[i], centre[g]));
            let d = [0, 1, 2].map(|a| m[a] + turn[a]);
            // No farther than contacts looked this step: past that, what it would meet is unseen.
            let far = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() * matter.substeps as f64;
            let k = if far > super::MARGIN as f64 { super::MARGIN as f64 / far } else { 1.0 };
            (0..3).for_each(|a| at.x[i][a] += (d[a] * k) as f32);
            // Turned as its group is.
            at.q[i] = turned(at.q[i], [3, 4, 5].map(|a| (m[a] * k) as f32));
        }
    }

    /**
     * The moves of level `k`'s groups that settle `rest`, about: settled
     * group by group, what is left settled by the next level's groups,
     * moved with theirs, and settled group by group again.
     */
    fn cycle(&self, k: usize, rest: &[V6], blocks: &[Vec<Option<(M6, M6)>>]) -> Vec<V6> {
        let level = &self.levels[k];
        let mut moves = vec![[0.0; 6]; rest.len()];
        level.settle(&blocks[k], rest, &mut moves, false);
        if let Some(next) = self.levels.get(k + 1) {
            let mut left = vec![[0.0; 6]; next.centre.len()];
            for (g, r) in rest.iter().enumerate() {
                let mut r = *r;
                let o = level.times(&blocks[k], g, &moves);
                (0..6).for_each(|a| r[a] -= o[a]);
                let q = level.up[g] as usize;
                let t = cross(sub64(level.centre[g], next.centre[q]), [r[0], r[1], r[2]]);
                (0..3).for_each(|a| (left[q][a], left[q][a + 3]) = (left[q][a] + r[a], left[q][a + 3] + r[a + 3] + t[a]));
            }
            let coarse = self.cycle(k + 1, &left, blocks);
            for (g, m) in moves.iter_mut().enumerate() {
                let q = level.up[g] as usize;
                let c = &coarse[q];
                let turn = cross([c[3], c[4], c[5]], sub64(level.centre[g], next.centre[q]));
                (0..3).for_each(|a| (m[a], m[a + 3]) = (m[a] + c[a] + turn[a], m[a + 3] + c[a + 3]));
            }
        }
        level.settle(&blocks[k], rest, &mut moves, true);
        moves
    }
}

impl Level {
    /** Gauss and Seidel's, by blocks: each group's move from its neighbours' as they are, so it settles whatever their coupling; forth, or back. */
    fn settle(&self, pressed: &[Option<(M6, M6)>], rest: &[V6], moves: &mut [V6], back: bool) {
        let n = moves.len();
        let order: Box<dyn Iterator<Item = usize>> = if back { Box::new((0..n).rev()) } else { Box::new(0..n) };
        for g in order {
            let mut r = rest[g];
            for (k, block) in &self.off[g] {
                let o = times(block, &moves[*k as usize]);
                (0..6).for_each(|a| r[a] -= o[a]);
            }
            moves[g] = times(pressed[g].as_ref().map_or(&self.inverse[g], |p| &p.1), &r);
        }
    }

    /** Group `g`'s row of the system times `moves`. */
    fn times(&self, pressed: &[Option<(M6, M6)>], g: usize, moves: &[V6]) -> V6 {
        let mut out = times(pressed[g].as_ref().map_or(&self.block[g], |p| &p.0), &moves[g]);
        for (k, block) in &self.off[g] {
            let o = times(block, &moves[*k as usize]);
            (0..6).for_each(|a| out[a] += o[a]);
        }
        out
    }

    /** Groups `of`, at `x`: their centres, nothing else yet. */
    fn bare(matter: &Matter, x: &[[f32; 3]], of: Vec<u32>, groups: usize) -> Level {
        let mut level = Level {
            of,
            centre: Vec::new(),
            block: vec![[[0.0; 6]; 6]; groups],
            inverse: Vec::new(),
            up: Vec::new(),
            carry: Vec::new(),
            off: vec![Vec::new(); groups],
        };
        level.centre = level.centres(matter, x);
        level
    }

    fn new(matter: &Matter, at: &Poses, of: Vec<u32>, groups: usize) -> Level {
        let x = &at.x;
        let mut level = Level::bare(matter, x, of, groups);
        let mut block = std::mem::take(&mut level.block);
        // Inertia: each particle's mass where it is, and its box's own, turning.
        for i in 0..matter.awake {
            let (g, m) = (level.of[i] as usize, 1.0 / f64::from(matter.w[i]));
            let r = level.arm(x, i);
            let b = &mut block[g];
            let rr = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
            for a in 0..3 {
                b[a][a] += m;
                b[a + 3][a + 3] += m * rr;
                for c in 0..3 {
                    b[a + 3][c + 3] += f64::from(matter.inertia[i][a][c]) - m * r[a] * r[c];
                }
            }
            let s = skew(r);
            for a in 0..3 {
                for c in 0..3 {
                    b[a][c + 3] -= m * s[a][c];
                    b[a + 3][c] += m * s[a][c];
                }
            }
        }
        // Bonds: each once, from its lower end, or its awake one. One within
        // a group is not strained by its moving: it adds nothing. One between
        // two holds a point of each together, every way alike, and each
        // turned as the other.
        for (i, edges) in matter.edges.iter().enumerate().take(matter.awake) {
            for e in edges {
                let j = e.other as usize;
                if e.bond == NONE || (j < matter.awake && (j < i || level.of[i] == level.of[j])) {
                    continue;
                }
                let (ri, _, _, stiff, stiff_turn) = matter.hold(at, i, e);
                // Where it holds, from each one's group's centre: one point, as they were bonded.
                let held = add(x[i], ri, 1.0);
                let (gi, from_i) = (level.of[i] as usize, arm(held, level.centre[level.of[i] as usize]));
                add_hold(&mut block[gi], &stiff, stiff_turn, 1.0, from_i, from_i);
                if j < matter.awake {
                    let (gj, from_j) = (level.of[j] as usize, arm(held, level.centre[level.of[j] as usize]));
                    add_hold(&mut block[gj], &stiff, stiff_turn, 1.0, from_j, from_j);
                    add_hold(neighbour(&mut level.off[gi], gj as u32), &stiff, stiff_turn, -1.0, from_i, from_j);
                    add_hold(neighbour(&mut level.off[gj], gi as u32), &stiff, stiff_turn, -1.0, from_j, from_i);
                }
            }
        }
        level.off.iter_mut().for_each(|o| o.sort_unstable_by_key(|(k, _)| *k));
        level.inverse = block.iter().map(inverse).collect();
        level.block = block;
        level
    }

    /**
     * The level of groups `of` above `below`, its groups' being unions of
     * those below: its blocks theirs, moved as each of theirs moves with
     * the group it is in (Galerkin's: the same as from the particles).
     */
    fn above(below: &mut Level, matter: &Matter, x: &[[f32; 3]], of: Vec<u32>, groups: usize) -> Level {
        let mut level = Level::bare(matter, x, of, groups);
        below.up = vec![0; below.centre.len()];
        (0..matter.awake).for_each(|i| below.up[below.of[i] as usize] = level.of[i]);
        // How a group below moves as the one it is in does.
        below.carry = (0..below.centre.len()).map(|g| shift(sub64(below.centre[g], level.centre[below.up[g] as usize]))).collect();
        let carry = &below.carry;
        for g in 0..below.centre.len() {
            let q = below.up[g];
            let entries = std::iter::once((g as u32, below.block[g])).chain(below.off[g].iter().copied());
            for (k, b) in entries {
                let r = below.up[k as usize];
                let m = product(&transposed(&carry[g]), &product(&b, &carry[k as usize]));
                let into = if r == q { &mut level.block[q as usize] } else { neighbour(&mut level.off[q as usize], r) };
                (0..6).for_each(|i| (0..6).for_each(|j| into[i][j] += m[i][j]));
            }
        }
        level.off.iter_mut().for_each(|o| o.sort_unstable_by_key(|(k, _)| *k));
        level.inverse = level.block.iter().map(inverse).collect();
        level
    }

    /** Each group's centre of mass at `x`. */
    fn centres(&self, matter: &Matter, x: &[[f32; 3]]) -> Vec<[f64; 3]> {
        let groups = self.off.len();
        let (mut centre, mut mass) = (vec![[0.0; 3]; groups], vec![0.0; groups]);
        for (i, x) in x.iter().enumerate().take(matter.awake) {
            let (g, m) = (self.of[i] as usize, 1.0 / f64::from(matter.w[i]));
            (0..3).for_each(|a| centre[g][a] += m * f64::from(x[a]));
            mass[g] += m;
        }
        (0..groups).for_each(|g| centre[g] = centre[g].map(|c| c / mass[g]));
        centre
    }

    /** From its group's centre to particle `i`. */
    fn arm(&self, x: &[[f32; 3]], i: usize) -> [f64; 3] {
        arm(x[i], self.centre[self.of[i] as usize])
    }
}

/** How a group's move moves a point `arm` from its centre along `n`: along, and turning. */
fn lever(arm: [f64; 3], n: [f64; 3]) -> V6 {
    let t = cross(arm, n);
    [n[0], n[1], n[2], t[0], t[1], t[2]]
}

fn sub64(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn arm(x: [f32; 3], centre: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|a| f64::from(x[a]) - centre[a])
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/** [r]×: r × v is [r]× v. */
fn skew(r: [f64; 3]) -> [[f64; 3]; 3] {
    [[0.0, -r[2], r[1]], [r[2], 0.0, -r[0]], [-r[1], r[0], 0.0]]
}

/**
 * `k`, a stiffness between a point `row` from one group's centre and a
 * point `column` from another's, or the same one's, as the block joining
 * the two.
 */
fn add_point(block: &mut M6, k: &[[f64; 3]; 3], row: [f64; 3], column: [f64; 3]) {
    // How a group's move moves a point: along, and turned (t - [arm]× ω).
    let moved = |arm: [f64; 3]| -> [[f64; 6]; 3] {
        let s = skew(arm);
        std::array::from_fn(|a| std::array::from_fn(|c| if c < 3 { f64::from(u8::from(a == c)) } else { -s[a][c - 3] }))
    };
    let (pr, pc) = (moved(row), moved(column));
    let kp: [[f64; 6]; 3] = std::array::from_fn(|a| std::array::from_fn(|c| (0..3).map(|b| k[a][b] * pc[b][c]).sum()));
    for r in 0..6 {
        for c in 0..6 {
            block[r][c] += (0..3).map(|a| pr[a][r] * kp[a][c]).sum::<f64>();
        }
    }
}

/**
 * A bond, as stiff as `stiff` pulled and `turn` turned, holding points
 * `row` and `column` from two groups' centres: as the block joining the
 * two, `sign` -1; or a group's own, 1.
 */
fn add_hold(block: &mut M6, stiff: &[[f64; 3]; 3], turn: f64, sign: f64, row: [f64; 3], column: [f64; 3]) {
    add_point(block, &stiff.map(|r| r.map(|k| k * sign)), row, column);
    (3..6).for_each(|a| block[a][a] += turn * sign);
}

/** The block joining a group to `k`, among its neighbours', added if new. */
fn neighbour(off: &mut Vec<(u32, M6)>, k: u32) -> &mut M6 {
    let i = match off.iter().position(|(o, _)| *o == k) {
        Some(i) => i,
        None => {
            off.push((k, [[0.0; 6]; 6]));
            off.len() - 1
        }
    };
    &mut off[i].1
}

/** How a group `arm` from the centre of the one it is in moves as that one does: along, and turned. */
fn shift(arm: [f64; 3]) -> M6 {
    let mut m = [[0.0; 6]; 6];
    (0..6).for_each(|i| m[i][i] = 1.0);
    let s = skew(arm);
    (0..3).for_each(|i| (0..3).for_each(|j| m[i][j + 3] = -s[i][j]));
    m
}

fn transposed(m: &M6) -> M6 {
    std::array::from_fn(|i| std::array::from_fn(|j| m[j][i]))
}

fn product(a: &M6, b: &M6) -> M6 {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..6).map(|k| a[i][k] * b[k][j]).sum()))
}

fn times(m: &M6, v: &V6) -> V6 {
    [0, 1, 2, 3, 4, 5].map(|r| (0..6).map(|c| m[r][c] * v[c]).sum())
}

/** By Gauss and Jordan, pivoting; a block of a group that cannot turn has turning of its own (its boxes'), so none is singular. */
fn inverse(m: &M6) -> M6 {
    let mut a = *m;
    let mut out = [[0.0; 6]; 6];
    (0..6).for_each(|i| out[i][i] = 1.0);
    for c in 0..6 {
        let p = (c..6).max_by(|&x, &y| a[x][c].abs().total_cmp(&a[y][c].abs())).expect("a row");
        a.swap(c, p);
        out.swap(c, p);
        let d = a[c][c];
        if d.abs() < 1e-30 {
            continue;
        }
        for k in 0..6 {
            a[c][k] /= d;
            out[c][k] /= d;
        }
        for r in 0..6 {
            if r != c {
                let f = a[r][c];
                for k in 0..6 {
                    a[r][k] -= f * a[c][k];
                    out[r][k] -= f * out[c][k];
                }
            }
        }
    }
    out
}
