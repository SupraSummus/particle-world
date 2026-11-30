//! The physics: what is awake moves and turns, by one solver (XPBD), in
//! substeps of one iteration each. Bonds hold particles as they were to
//! each other, as stiff as their compliance lets them, and break stretched
//! or bent too far; contacts keep particles' boxes apart where they meet
//! (sim/meet.rs), with friction. What is asleep is fixed: it bears
//! what is awake on it. A particle still long enough, among neighbours as still, sleeps again.
//! Groups of particles are moved together first, each substep, coarse to
//! fine, so what is far moves as soon as what is near (sim/coarse.rs).
//!
//! Places are fixed point; the solver sees only differences between them,
//! and each particle's displacement in the substep, small floats.

mod coarse;
mod meet;

use std::sync::atomic::{AtomicBool, Ordering::Relaxed};

use crate::turn::{Mat, Quat, V3, about, add, angle, apply, back, cross, dot, inverse, length, matrix, mul, sub, turned};
use crate::{Bond, Cell, FINEST, Material, NONE, Pos, ROOT, World, delta, moved, outside, size};
use meet::{Point, Solid, meet};

const GRAVITY: f32 = 9.81;
/** How much the air holds a particle back, kg/(m² s): by how wide it is, for how heavy. */
const AIR: f32 = 5.0;
/**
 * How far a particle may go and be still, m, and for how long it is still
 * before it sleeps, s: it may tremble in place, as Jacobi's corrections do.
 */
const STILL: f32 = 0.03;
const DROWSE: f32 = 1.0;
/** How far contacts look past a particle for what it may meet within a step, at most, m. */
const MARGIN: f32 = 0.1;
/** How fast moving matter comes at what it wakes, striking it, m/s. */
const STRIKES: f32 = 1.0;
/** How far the walker reaches, m. */
pub const REACH: f32 = 6.0;
/** How near where a chop strikes the boxes it takes away come, m. */
const CHOP: f32 = 0.1;

/** How much of the mean of its corrections a particle takes: over 1, as Jacobi's converge slowly (Macklin et al. 2014). */
const RELAX: f32 = 1.5;

/**
 * A bond or a contact, as one of its ends sees it: whether as its first.
 * A contact has no bond, and is of a pair.
 */
#[derive(Clone)]
struct Edge {
    other: u32,
    bond: u32,
    first: bool,
    pair: u32,
}

/** Where the particles a step touches are, and how turned; and from those, each one's frame, and how easily it turns about the world's axes. */
struct Poses {
    x: Vec<V3>,
    q: Vec<Quat>,
    turn: Vec<Mat>,
    easy: Vec<Mat>,
}

impl Poses {
    /** `easy`: how easily each turns about its own axes. */
    fn new(x: Vec<V3>, q: Vec<Quat>, easy: &[V3]) -> Poses {
        let mut poses = Poses { x, q, turn: Vec::new(), easy: Vec::new() };
        poses.frames(easy);
        poses
    }

    fn frames(&mut self, easy: &[V3]) {
        self.turn = self.q.iter().map(|&q| matrix(q)).collect();
        self.easy = self.turn.iter().zip(easy).map(|(m, &e)| about(m, e)).collect();
    }

    /**
     * How the bond of `a` and `b`, its first and its second, is strained:
     * from each one's centre to where it holds, how far `a`'s point is from
     * `b`'s, and how `b` would turn to be turned as `a` holds it. What
     * particles and groups alike settle.
     */
    fn strain(&self, bond: &Bond, a: usize, b: usize) -> (V3, V3, V3, V3) {
        let (ra, rb) = (apply(&self.turn[a], bond.at[0]), apply(&self.turn[b], bond.at[1]));
        let apart = sub(add(self.x[a], ra, 1.0), add(self.x[b], rb, 1.0));
        (ra, rb, apart, angle(mul(mul(self.q[a], bond.turn), inverse(self.q[b]))))
    }

    /**
     * A point where `i` meets `j`, as `i` sees it (`first`, if as the
     * pair's first): the way out for it, from each one's centre to its
     * point, and how far in they are now.
     */
    fn touch(&self, i: usize, j: usize, point: &Point, first: bool) -> (V3, V3, V3, f32) {
        let Point { at, normal: n, .. } = if first { *point } else { point.turned_about() };
        let (ri, rj) = (apply(&self.turn[i], at[0]), apply(&self.turn[j], at[1]));
        (n, ri, rj, -dot(n, sub(add(self.x[i], ri, 1.0), add(self.x[j], rj, 1.0))))
    }

    /**
     * How easily a point `ri` from `i`'s centre and one `rj` from `j`'s
     * part along `n`, each as heavy as `w` says: along, and turning. And
     * how pushing `i` there along `n` turns it.
     */
    fn give(&self, w: &[f32], (i, ri): (usize, V3), (j, rj): (usize, V3), n: V3) -> (V3, f32) {
        let (ci, cj) = (cross(ri, n), cross(rj, n));
        (ci, w[i] + dot(ci, apply(&self.easy[i], ci)) + w[j] + dot(cj, apply(&self.easy[j], cj)))
    }
}

/** `each` of 0 to `n`, in order: on threads, by chunks of `least` at least; on this one, if they are one chunk. */
fn spread<T: Send>(threads: usize, n: usize, least: usize, each: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let chunk = n.div_ceil(threads).max(least);
    if n <= chunk {
        return (0..n).map(each).collect();
    }
    std::thread::scope(|s| {
        let each = &each;
        let threads: Vec<_> =
            (0..n).step_by(chunk).map(|from| s.spawn(move || (from..(from + chunk).min(n)).map(each).collect::<Vec<_>>())).collect();
        threads.into_iter().flat_map(|t| t.join().expect("spread")).collect()
    })
}

/** What one step did, for a report. */
#[derive(Default, Clone, Copy)]
pub struct Stepped {
    pub contacts: usize,
    pub bonds: usize,
    pub broken: usize,
}

impl World {
    /** Asleep particles whose boxes may come within `r` of `p` along each axis, of any class. */
    pub(crate) fn near(&self, p: Pos, r: f32, each: impl FnMut(u32)) {
        found(&self.still, &self.still_count, p, r, each);
    }

    /**
     * The pairs that may touch within a step of `dt`: each awake particle
     * with those near it, asleep and awake, found on threads.
     */
    fn contacts(&self, dt: f32) -> Vec<(u32, u32)> {
        let player = self.player;
        let movers: Vec<u32> = self.awake.iter().copied().filter(|&a| !(a == player && self.flying)).collect();
        // How far one may go in a step, as far as contacts look: no farther than a fine particle's size, a step.
        let margin = |p: &crate::Particle| (p.speed() * dt * 1.5).min(MARGIN) + 0.01;
        // Awake ones, by class as the asleep are, in cells twice as wide as the finest at least.
        let mut moving: crate::Map<Cell, Vec<u32>> = crate::Map::default();
        let mut count = [0; ROOT as usize + 1];
        for &a in &movers {
            if a != player {
                let level = crate::class(self.particle(a).reach()).max(1);
                moving.entry((level, World::cell(self.particle(a).pos, level))).or_default().push(a);
                count[level as usize] += 1;
            }
        }
        let world = self;
        let (moving, count) = (&moving, &count);
        let find = |k: usize| {
            let (a, mut pairs) = (movers[k], Vec::new());
            let pa = world.particle(a);
            let wide = pa.extent();
            let ma = margin(pa);
            let mut consider = |b: u32| {
                let pb = world.particle(b);
                let d = delta(pa.pos, pb.pos);
                let reach = pb.extent();
                let apart = (0..3).any(|i| d[i].abs() >= wide[i] + reach[i] + ma + margin(pb));
                if apart || pa.bonds.iter().any(|&id| world.bonds[id as usize].as_ref().is_some_and(|k| k.a == b || k.b == b)) {
                    return;
                }
                pairs.push((a, b));
            };
            let r = pa.reach() + ma + MARGIN + 0.01;
            world.near(pa.pos, r, &mut consider);
            // Awake ones: each pair once, the walker with all.
            found(moving, count, pa.pos, r, |b| {
                if b > a || a == player {
                    consider(b);
                }
            });
            pairs
        };
        spread(self.threads, movers.len(), 64, find).into_iter().flatten().collect()
    }

    /**
     * Moves what is awake on by `dt`, in `substeps`. The particles it
     * touches are taken out of the world into arrays of their own, their
     * places as floats relative to the walker, small; at the end each is
     * moved by as much in fixed point.
     *
     * Each iteration is Jacobi's, gathered: each awake particle reads its
     * neighbours' places and turns as they were, and works out its own
     * correction, along and turning, from each of its bonds and contacts,
     * in an order of its own (by neighbour), then takes their mean. What
     * moves it is its neighbours alone; particles are moved on threads,
     * each by one, and the same bit for bit on any number of them. A bond
     * is worked out by both its ends, each to the same bits (as its first
     * end sees it), so both find it broken together.
     */
    pub fn step(&mut self, dt: f32, substeps: usize) -> Stepped {
        let pairs = self.contacts(dt);
        // Local indices: the awake first, then the asleep they meet.
        let mut local: crate::Map<u32, u32> = crate::Map::default();
        let mut ids: Vec<u32> = Vec::new();
        let mut index = |p: u32, ids: &mut Vec<u32>| {
            *local.entry(p).or_insert_with(|| {
                ids.push(p);
                (ids.len() - 1) as u32
            })
        };
        for &a in &self.awake {
            index(a, &mut ids);
        }
        let awake = ids.len();
        // Each awake particle's edges: its bonds, then its contacts, by neighbour.
        let mut edges: Vec<Vec<Edge>> = vec![Vec::new(); awake];
        for i in 0..awake {
            for &id in &self.particle(ids[i]).bonds {
                let bond = self.bonds[id as usize].as_ref().expect("a bond");
                let first = bond.a == ids[i];
                let other = index(if first { bond.b } else { bond.a }, &mut ids);
                edges[i].push(Edge { other, bond: id, first, pair: NONE });
            }
        }
        // The pairs that may meet, and how much of their boxes each pair
        // keeps apart: all, or as little as kept them apart as they were
        // generated: what was born overlapping stays so, at rest, and
        // nothing presses in a little more each step.
        let mut meeting: Vec<(u32, u32, f32)> = Vec::with_capacity(pairs.len());
        for &(a, b) in &pairs {
            let (a, b) = (index(a, &mut ids), index(b, &mut ids));
            let (pa, pb) = (self.particle(ids[a as usize]), self.particle(ids[b as usize]));
            let born = |p: &crate::Particle| self.nodes.get(p.node as usize).map(|n| n.matter.centre);
            let rest = match (born(pa), born(pb)) {
                (Some(ca), Some(cb)) if self.together(ids[a as usize], ids[b as usize]) => {
                    (0..3).map(|i| ((ca[i] - cb[i]).abs() / f64::from(pa.half[i] + pb.half[i])) as f32).fold(0.0, f32::max).min(1.0)
                }
                _ => 1.0,
            };
            for (i, other, first) in [(a, b, true), (b, a, false)] {
                if (i as usize) < awake {
                    edges[i as usize].push(Edge { other, bond: NONE, first, pair: meeting.len() as u32 });
                }
            }
            meeting.push((a, b, rest));
        }
        for e in &mut edges {
            e.sort_by_key(|e| (e.bond == NONE, e.other, e.bond));
        }
        let origin = self.particle(self.player).pos;
        let all = || ids.iter().map(|&p| self.particle(p));
        let w: Vec<f32> = all().map(|p| if p.awake { 1.0 / p.mass } else { 0.0 }).collect();
        // Each one's inertia about its own axes, and how easily it turns about each: asleep, not at all.
        let inertia: Vec<V3> = all().map(|p| p.inertia()).collect();
        let easy: Vec<V3> = all().map(|p| if p.awake { p.inertia().map(|i| 1.0 / i) } else { [0.0; 3] }).collect();
        let mut at = Poses::new(all().map(|p| delta(p.pos, origin)).collect(), all().map(|p| p.turn).collect(), &easy);
        let mut v: Vec<V3> = all().map(|p| p.vel).collect();
        let mut spin: Vec<V3> = all().map(|p| p.spin).collect();
        let mu: Vec<f32> = all().map(|p| p.material.props().friction).collect();
        let start = at.x.clone();
        let h = dt / substeps as f32;
        // How wide each is, on average over directions: a quarter of its surface, about.
        let wide = |p: &crate::Particle| {
            let [x, y, z] = p.half;
            2.0 * (x * y + y * z + z * x) + std::f32::consts::PI * p.round * p.round
        };
        let drag: Vec<f32> = all().map(|p| (-AIR * wide(p) / p.mass * h).exp()).collect();
        let half: Vec<V3> = all().map(|p| p.half).collect();
        let round: Vec<f32> = all().map(|p| p.round).collect();
        let player = local[&self.player] as usize;
        let walker_falls = !self.flying;
        // Which of each one's bonds broke: found by each of its ends, for itself.
        let broken: Vec<Vec<AtomicBool>> = edges.iter().map(|e| e.iter().map(|_| AtomicBool::new(false)).collect()).collect();
        // The asleep that moving matter struck: to wake.
        let struck: Vec<AtomicBool> = ids.iter().map(|_| AtomicBool::new(false)).collect();
        let mut grounded = false;
        let turning: Vec<Mat> = (0..awake).map(|i| about(&at.turn[i], inertia[i])).collect();
        // How easily each turns, the way it turns most easily.
        let nimble: Vec<f32> = easy.iter().map(|e| e.iter().copied().fold(0.0, f32::max)).collect();
        let (threads, bonds) = (self.threads, &self.bonds);
        let matter = coarse::Matter { awake, w: &w, nimble: &nimble, inertia: &turning, edges: &edges, bonds, h, substeps, threads };
        let fixed: Vec<Pos> = ids[..awake].iter().map(|&p| self.particle(p).pos).collect();
        let groups = coarse::Groups::new(&matter, &at, &fixed);
        for _ in 0..substeps {
            let (prev, prev_q, prev_turn) = (at.x.clone(), at.q.clone(), at.turn.clone());
            for i in 0..awake {
                if i != player || walker_falls {
                    v[i][1] -= GRAVITY * h;
                }
                at.x[i] = add(at.x[i], v[i], h);
                // Turning on, its angular momentum kept: about its own axes, where its inertia is as it is.
                let s = back(&at.turn[i], spin[i]);
                let pull = cross(s, [0, 1, 2].map(|k| inertia[i][k] * s[k]));
                spin[i] = add(spin[i], apply(&at.turn[i], [0, 1, 2].map(|k| pull[k] * easy[i][k])), -h);
                at.q[i] = turned(at.q[i], spin[i].map(|s| s * h));
            }
            at.frames(&easy);
            // How fast each came, before anything held it.
            let (came, came_spin) = (v.clone(), spin.clone());
            // Where each pair meets, as they would go.
            let solid = |i: u32, rest: f32| {
                let i = i as usize;
                Solid { x: at.x[i], turn: &at.turn[i], half: half[i].map(|h| h * rest), round: round[i] }
            };
            let touches: Vec<Vec<Point>> = spread(threads, meeting.len(), 64, |k| {
                let ((a, b, rest), mut points) = (meeting[k], Vec::new());
                meet(solid(a, rest), solid(b, rest), &mut points);
                points
            });
            groups.correct(&matter, &mut at, &touches, &broken);
            at.frames(&easy);
            let (at_was, prev, prev_turn, came, came_spin) = (&at, &prev, &prev_turn, &came, &came_spin);
            let gather = |i: usize| -> (V3, Quat, bool) {
                let at = at_was;
                // What its bonds would move it by, along and turning, summed; and how many.
                let (mut sum, mut turn, mut count) = ([0.0f32; 3], [0.0f32; 3], 0.0f32);
                // And what the points it meets others at ask of it, summed over those that ask:
                // to be pushed out, and to be held from sliding.
                let (mut push, mut push_turn, mut pushes) = ([0.0f32; 3], [0.0f32; 3], 0.0f32);
                let (mut rub, mut rub_turn, mut rubs) = ([0.0f32; 3], [0.0f32; 3], 0.0f32);
                let mut grounded = false;
                for (e, broken) in edges[i].iter().zip(&broken[i]) {
                    if broken.load(Relaxed) {
                        continue;
                    }
                    let j = e.other as usize;
                    if e.bond != NONE {
                        // As its first end sees it, by both.
                        let bond = bonds[e.bond as usize].as_ref().expect("a bond");
                        let (a, b, side) = if e.first { (i, j, 1.0) } else { (j, i, -1.0) };
                        let (ra, rb, apart, off) = at.strain(bond, a, b);
                        let (far, bent) = (length(apart), length(off));
                        // Broken stretched, the two farther apart than they were, or bent.
                        if length(sub(at.x[a], at.x[b])) - bond.rest > bond.strain * bond.rest || bent > bond.bend {
                            broken.store(true, Relaxed);
                            continue;
                        }
                        count += 2.0;
                        if far > 1e-9 {
                            let n = apart.map(|c| c / far);
                            let (ca, cb) = (cross(ra, n), cross(rb, n));
                            let give = w[a] + dot(ca, apply(&at.easy[a], ca)) + w[b] + dot(cb, apply(&at.easy[b], cb));
                            let lambda = -side * far / (give + bond.compliance / (h * h));
                            sum = add(sum, n, lambda * w[i]);
                            turn = add(turn, apply(&at.easy[i], if e.first { ca } else { cb }), lambda);
                        }
                        if bent > 1e-9 {
                            let n = off.map(|c| c / bent);
                            let (ta, tb) = (apply(&at.easy[a], n), apply(&at.easy[b], n));
                            let lambda = -side * bent / (dot(n, ta) + dot(n, tb) + bond.twist / (h * h));
                            turn = add(turn, if e.first { ta } else { tb }, lambda);
                        }
                        continue;
                    }
                    for point in &touches[e.pair as usize] {
                        // Pressed in as they would have gone; still, unless groups have pushed them apart since (coarse.rs).
                        let (n, ri, rj, depth) = at.touch(i, j, point, e.first);
                        let (ci, give) = at.give(&w, (i, ri), (j, rj), n);
                        if depth > 0.0 {
                            let came = -dot(n, sub(add(came[i], cross(came_spin[i], ri), 1.0), add(came[j], cross(came_spin[j], rj), 1.0)));
                            if came > STRIKES && j >= awake && i != player {
                                struck[j].store(true, Relaxed);
                            }
                            push = add(push, n, depth / give * w[i]);
                            push_turn = add(push_turn, apply(&at.easy[i], ci), depth / give);
                            pushes += 1.0;
                        }
                        if i == player || j == player {
                            grounded |= i == player && n[1] > 0.6;
                            continue;
                        }
                        // Friction: of how the points slid past each other this substep, as hard as
                        // they were pressed together, by groups or by these alone.
                        let pressed = depth.max(point.depth) / give;
                        let (mine, theirs) = if e.first { (0, 1) } else { (1, 0) };
                        let gone = |k: usize, r: V3, at_k: V3| sub(add(at.x[k], r, 1.0), add(prev[k], apply(&prev_turn[k], at_k), 1.0));
                        let slid = sub(gone(i, ri, point.at[mine]), gone(j, rj, point.at[theirs]));
                        let tangent = add(slid, n, -dot(slid, n));
                        let t = length(tangent);
                        if t > 1e-9 {
                            let (ci, give) = at.give(&w, (i, ri), (j, rj), tangent.map(|c| c / t));
                            let k = (mu[i].min(mu[j]) * pressed * give / t).min(1.0);
                            rub = add(rub, tangent, -k / give * w[i]);
                            rub_turn = add(rub_turn, apply(&at.easy[i], ci), -k * t / give);
                            rubs += 1.0;
                        }
                    }
                }
                let (mut x, mut by) = (at.x[i], [0.0; 3]);
                for (along, turning, share) in [(sum, turn, RELAX / count), (push, push_turn, 1.0 / pushes), (rub, rub_turn, 1.0 / rubs)] {
                    if share.is_finite() {
                        (x, by) = (add(x, along, share), add(by, turning, share));
                    }
                }
                (x, turned(at.q[i], by), grounded)
            };
            let gathered = spread(threads, awake, 256, gather);
            grounded = gathered.iter().any(|g| g.2);
            for (i, (x, q, _)) in gathered.iter().enumerate() {
                v[i] = sub(*x, prev[i]).map(|d| d / h * drag[i]);
                spin[i] = angle(mul(*q, inverse(prev_q[i]))).map(|a| a / h * drag[i]);
            }
            // What a contact pushed apart goes on as fast as it was pushed:
            // each contact takes back the speed it gave the two apart, past
            // what they came with (README.md, "A contact stops").
            let (now, now_spin) = (&v, &spin);
            let slowing = |i: usize| -> (V3, V3) {
                let (mut slow, mut slow_turn, mut count) = ([0.0f32; 3], [0.0f32; 3], 0.0f32);
                for e in edges[i].iter().filter(|e| e.bond == NONE) {
                    let j = e.other as usize;
                    for point in &touches[e.pair as usize] {
                        // Pressed in as they would have gone: by groups pushed apart since, maybe.
                        let (n, ri, rj, _) = at.touch(i, j, point, e.first);
                        let parting =
                            |v: &[V3], spin: &[V3]| dot(n, sub(add(v[i], cross(spin[i], ri), 1.0), add(v[j], cross(spin[j], rj), 1.0)));
                        let given = parting(now, now_spin) - parting(came, came_spin).max(0.0);
                        if given > 0.0 {
                            let (ci, give) = at.give(&w, (i, ri), (j, rj), n);
                            slow = add(slow, n, -given / give * w[i]);
                            slow_turn = add(slow_turn, apply(&at.easy[i], ci), -given / give);
                            count += 1.0;
                        }
                    }
                }
                if count > 0.0 { (add(now[i], slow, 1.0 / count), add(now_spin[i], slow_turn, 1.0 / count)) } else { (now[i], now_spin[i]) }
            };
            let slowed = spread(threads, awake, 256, slowing);
            for (i, ((x, q, _), slow)) in gathered.into_iter().zip(slowed).enumerate() {
                (v[i], spin[i]) = slow;
                (at.x[i], at.q[i]) = (x, q);
            }
            at.frames(&easy);
        }
        self.grounded = grounded;
        let struck = ids.iter().zip(&struck).filter(|(_, s)| s.load(Relaxed)).map(|(&p, _)| p);
        self.struck.extend(struck);
        for i in 0..awake {
            let d = sub(at.x[i], start[i]);
            let p = self.particle_mut(ids[i]);
            p.pos = moved(p.pos, d);
            (p.vel, p.turn, p.spin) = (v[i], at.q[i], spin[i]);
            // How far its matter went at most: along, and turning.
            let far = length(delta(p.pos, p.anchor.0)) + length(angle(mul(p.turn, inverse(p.anchor.1)))) * (length(p.half) + p.round);
            if far < STILL {
                p.calm += dt;
            } else {
                (p.anchor, p.calm) = ((p.pos, p.turn), 0.0);
            }
        }
        let mut gone: Vec<u32> =
            edges.iter().zip(&broken).flat_map(|(e, b)| e.iter().zip(b).filter(|(_, b)| b.load(Relaxed)).map(|(e, _)| e.bond)).collect();
        gone.sort_unstable();
        gone.dedup();
        let bonds = edges.iter().flatten().filter(|e| e.bond != NONE).count();
        let stepped = Stepped { contacts: pairs.len(), bonds, broken: gone.len() };
        for id in gone {
            self.sever(id);
        }
        self.drowse();
        stepped
    }

    /**
     * Puts to sleep each particle that has been still long enough, and its
     * bonded neighbours awake as long: each by what is around it alone.
     * One that sleeps is fixed, and bears what is bonded to it.
     */
    fn drowse(&mut self) {
        let calm = |a: u32| {
            let p = self.particle(a);
            !p.awake || p.calm > DROWSE
        };
        let sleepy: Vec<u32> = self
            .awake
            .iter()
            .copied()
            .filter(|&a| {
                a != self.player
                    && calm(a)
                    && self
                        .particle(a)
                        .bonds
                        .iter()
                        .all(|&b| self.bonds[b as usize].as_ref().is_none_or(|bond| calm(if bond.a == a { bond.b } else { bond.a })))
            })
            .collect();
        if sleepy.is_empty() {
            return;
        }
        let set: std::collections::HashSet<u32> = sleepy.iter().copied().collect();
        self.awake.retain(|a| !set.contains(a));
        for p in sleepy {
            self.sleep(p);
        }
    }

    /** The first particle on the ray from `eye` along `dir` (unit), within `reach`: it and how far. */
    pub fn ray(&self, eye: Pos, dir: [f32; 3], reach: f32) -> Option<(u32, f32)> {
        let mut best: Option<(u32, f32)> = None;
        let mut test = |q: u32| {
            if q == self.player {
                return;
            }
            let p = self.particle(q);
            let (t, out) = within(p.local(delta(eye, p.pos)), p.local(dir), p.half);
            if t >= 0.0 && t <= out && t <= reach && best.is_none_or(|(_, u)| t < u) {
                best = Some((q, t));
            }
        };
        self.awake.iter().for_each(|&q| test(q));
        let steps = (reach / (FINEST as f32 / 4.0)) as usize;
        let mut seen = std::collections::HashSet::new();
        for i in 0..=steps {
            let at = moved(eye, dir.map(|d| d * i as f32 * FINEST as f32 / 4.0));
            self.near(at, FINEST as f32 / 2.0, |q| {
                if seen.insert(q) {
                    test(q);
                }
            });
        }
        best
    }

    /**
     * A chop where the walker looks from `eye` along `dir`: the finest
     * matter within CHOP of where it strikes taken away, what it strikes
     * too; and what it strikes woken, with what holds to it: what holds it
     * up may no longer.
     * Whether it struck.
     */
    pub fn chop(&mut self, eye: Pos, dir: [f32; 3]) -> bool {
        let Some((p, t)) = self.ray(eye, dir, REACH) else { return false };
        if !self.whole(p) {
            return false;
        }
        self.wake(p, u32::MAX);
        let at = moved(eye, dir.map(|d| d * t));
        let mut taken = Vec::new();
        let mut take = |q: u32, world: &World| {
            let p = world.particle(q);
            let d = p.local(delta(p.pos, at));
            if q != world.player && world.whole(q) && p.material != Material::Rock && outside(d, p.half) < CHOP {
                taken.push(q);
            }
        };
        self.near(at, CHOP, |q| take(q, self));
        for &q in &self.awake {
            take(q, self);
        }
        taken.sort_unstable();
        taken.dedup();
        // And the long bonds through what is taken away.
        let mut across = Vec::new();
        for &q in &self.awake {
            for &id in &self.particle(q).bonds {
                let Some(bond) = &self.bonds[id as usize] else { continue };
                let (a, b) = (self.particle(bond.a).pos, self.particle(bond.b).pos);
                let through = |t: &crate::Particle| {
                    let (a, b) = (t.local(delta(a, t.pos)), t.local(delta(b, t.pos)));
                    let (from, to) = within(a, sub(b, a), t.half);
                    from.max(0.0) <= to.min(1.0)
                };
                if taken.iter().any(|&t| through(self.particle(t))) {
                    across.push(id);
                }
            }
        }
        for id in across {
            self.sever(id);
        }
        for q in taken {
            let node = self.particle(q).node;
            if node != NONE {
                self.pin(node);
            }
            // Its neighbours keep what they held of it: woken, they would not bond again.
            self.remove(q);
        }
        true
    }

    /** A push where the walker looks: what it strikes woken, and what is within a metre of where it strikes set moving along `dir`, by a blow. */
    pub fn push(&mut self, eye: Pos, dir: [f32; 3], speed: f32) -> bool {
        let Some((p, t)) = self.ray(eye, dir, REACH) else { return false };
        if !self.whole(p) {
            return false;
        }
        self.wake(p, u32::MAX);
        let at = moved(eye, dir.map(|d| d * t));
        let mass: f32 = self.struck_by(at).iter().map(|&q| self.particle(q).mass).sum();
        self.blow(at, dir.map(|d| d * speed * mass));
        true
    }

    /** The awake particles whose boxes are within a metre of `at`. */
    fn struck_by(&self, at: Pos) -> Vec<u32> {
        let near = |q: &u32| {
            let p = self.particle(*q);
            *q != self.player && outside(p.local(delta(at, p.pos)), p.half) < 1.0
        };
        self.awake.iter().copied().filter(near).collect()
    }

    /**
     * A blow at `at`: `impulse`, kg m/s, shared by mass among the awake
     * particles within a metre of it. Each is struck as near `at` as it
     * has a metre of itself around: a small one at its centre, a long one
     * along itself, and so set turning.
     */
    pub fn blow(&mut self, at: Pos, impulse: V3) {
        let struck = self.struck_by(at);
        let mass: f32 = struck.iter().map(|&q| self.particle(q).mass).sum();
        for q in struck {
            let p = self.particle_mut(q);
            let share = impulse.map(|i| i * p.mass / mass);
            let (to, inertia) = (p.local(delta(at, p.pos)), p.inertia());
            let arm = [0, 1, 2].map(|k| to[k].clamp(-(p.half[k] - 1.0).max(0.0), (p.half[k] - 1.0).max(0.0)));
            let pull = cross(arm, p.local(share));
            p.vel = add(p.vel, share, 1.0 / p.mass);
            p.spin = add(p.spin, apply(&matrix(p.turn), [0, 1, 2].map(|k| pull[k] / inertia[k])), 1.0);
        }
    }

    /** Whether the boxes of `p` and `q` touch, as they lie: within a centimetre. */
    pub(crate) fn touching(&self, p: u32, q: u32) -> bool {
        let (a, b) = (self.particle(p), self.particle(q));
        let (ta, tb) = (matrix(a.turn), matrix(b.turn));
        let solid = |p: &crate::Particle, x: V3, turn| Solid { x, turn, half: p.half.map(|h| h + 0.005), round: p.round };
        let mut points = Vec::new();
        meet(solid(a, delta(a.pos, b.pos), &ta), solid(b, [0.0; 3], &tb), &mut points);
        !points.is_empty()
    }

    /** Whether `p` is of a piece split no further. */
    fn whole(&self, p: u32) -> bool {
        self.nodes.get(self.particle(p).node as usize).is_some_and(|n| !n.piece.divisible())
    }

    /** Wakes what moving matter struck, if fine; splits it, if coarse: what of it is struck then wakes. */
    pub fn wake_struck(&mut self) {
        for p in std::mem::take(&mut self.struck) {
            if !self.particles.get(p as usize).is_some_and(|p| p.as_ref().is_some_and(|p| !p.awake)) {
                continue;
            }
            match self.nodes.get(self.particle(p).node as usize) {
                Some(node) if node.piece.divisible() => self.split(self.particle(p).node),
                _ => self.wake(p, u32::MAX),
            }
        }
    }
}

/**
 * The particles `by` their classes and cells, `count` of each class, whose
 * boxes may come within `r` of `p` along each axis: a class's reach half
 * its cells wide.
 */
fn found(by: &crate::Map<Cell, Vec<u32>>, count: &[usize], p: Pos, r: f32, mut each: impl FnMut(u32)) {
    for level in 0..=ROOT {
        if count[level as usize] == 0 {
            continue;
        }
        let reach = r + size(level) as f32 / 2.0;
        let lo = World::cell(moved(p, [-reach; 3]), level);
        let hi = World::cell(moved(p, [reach; 3]), level);
        for x in lo[0]..=hi[0] {
            for y in lo[1]..=hi[1] {
                for z in lo[2]..=hi[2] {
                    if let Some(list) = by.get(&(level, [x, y, z])) {
                        list.iter().for_each(|&q| each(q));
                    }
                }
            }
        }
    }
}

/**
 * Where the line through `a` along `d` is within a box `half` wide about
 * the origin: from `a + t·d` to `a + u·d`, (t, u); none if t > u.
 */
fn within(a: [f32; 3], d: [f32; 3], half: [f32; 3]) -> (f32, f32) {
    let (mut t, mut u) = (f32::MIN, f32::MAX);
    for i in 0..3 {
        if d[i] == 0.0 {
            // Along its faces: within them, or not at all.
            if a[i].abs() > half[i] {
                return (f32::MAX, f32::MIN);
            }
            continue;
        }
        let (near, far) = ((-half[i] - a[i]) / d[i], (half[i] - a[i]) / d[i]);
        (t, u) = (t.max(near.min(far)), u.min(near.max(far)));
    }
    (t, u)
}
