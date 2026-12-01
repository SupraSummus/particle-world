//! The physics: what is awake moves and turns, by one solver (XPBD), in
//! substeps of one iteration each. Bonds hold particles as they were to
//! each other, three points of each together, as stiff as their compliance
//! lets them, and break where a point is pulled harder than it bears; contacts keep particles' boxes apart where they meet
//! (sim/meet.rs), with friction. What a point held asks, of either, is
//! one thing (Poses::close). What is asleep is fixed: it bears
//! what is awake on it. A particle still long enough, among neighbours as still, sleeps again.
//! Groups of particles are moved together first, each substep, coarse to
//! fine, so what is far moves as soon as what is near (sim/coarse.rs).
//! Before a step, what would meet another and is to be finer there is
//! split (World::met); after it, what was struck asleep wakes, and awake
//! parts that keep to each other are made one (World::recut).
//!
//! Places are fixed point; the solver sees only differences between them,
//! and each particle's displacement in the substep, small floats.

mod coarse;
mod meet;

use crate::turn::{Mat, Quat, V3, about, add, angle, apply, back, cross, dot, inverse, inverted, length, matrix, mul, sub, turned};
use crate::{Bond, Cells, FINEST, Material, NONE, Pos, World, delta, moved, size};
use meet::{Point, Solid, meet};

const GRAVITY: f32 = 9.81;
/** How much the air holds matter back, kg/(m³ s): by how much room it takes, for how heavy. */
const AIR: f32 = 30.0;
/**
 * How far a particle may go and be still, m, and for how long it is still
 * before it sleeps, s: it may tremble in place, as Jacobi's corrections do.
 * As long, matter asked to be finer stays so (lod.rs).
 */
const STILL: f32 = 0.03;
pub(crate) const DROWSE: f32 = 1.0;
/** How far contacts look past a particle for what it may meet within a step, at most, m. */
const MARGIN: f32 = 0.1;
/** How fast moving matter comes at what it wakes, striking it, m/s. */
const STRIKES: f32 = 1.0;
/** How far the walker reaches, m. */
pub const REACH: f32 = 6.0;
/** How near where a chop strikes the boxes it takes away come, m. */
const CHOP: f32 = 0.1;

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
    fn new(x: Vec<V3>, q: Vec<Quat>, easy: &[Mat]) -> Poses {
        let mut poses = Poses { x, q, turn: Vec::new(), easy: Vec::new() };
        poses.frames(easy);
        poses
    }

    fn frames(&mut self, easy: &[Mat]) {
        self.turn = self.q.iter().map(|&q| matrix(q)).collect();
        self.easy = self.turn.iter().zip(easy).map(|(m, e)| about(m, e)).collect();
    }

    /**
     * How the bond of `a` and `b`, its first and its second, is strained,
     * at each point it holds: from each one's centre to the point, and how
     * far `a`'s is from `b`'s. What particles and groups alike settle.
     */
    fn strain(&self, bond: &Bond, a: usize, b: usize) -> [(V3, V3, V3); 3] {
        bond.at.map(|[pa, pb]| {
            let (ra, rb) = (apply(&self.turn[a], pa), apply(&self.turn[b], pb));
            (ra, rb, sub(add(self.x[a], ra, 1.0), add(self.x[b], rb, 1.0)))
        })
    }

    /**
     * What the bond of `a` and `b` asks at each point it holds, in a substep of `h`: its gap closed, as it gives,
     * and no harder than it bears. How hard is, at rest, what the bond carries, about, however long the substep
     * (README.md).
     */
    fn held(&self, w: &[f32], bond: &Bond, a: usize, b: usize, h: f32) -> [Option<Pull>; 3] {
        self.strain(bond, a, b).map(|(ra, rb, apart)| self.close(w, (a, ra), (b, rb), apart, bond.compliance / (h * h), bond.bears * h * h))
    }

    /** Whether the bond of `a` and `b` is broken: a point of it asks as hard as it bears. */
    fn broken(&self, w: &[f32], bond: &Bond, a: usize, b: usize, h: f32) -> bool {
        self.held(w, bond, a, b, h).iter().flatten().any(|pull| pull.hard >= bond.bears * h * h)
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
     * How the points where `i` meets `j` have slid past each other, `i`'s
     * past `j`'s, since the two were at `was` and turned so: across `n`.
     */
    fn slid(&self, was: (&[V3], &[Mat]), point: &Point, first: bool, (i, ri): (usize, V3), (j, rj): (usize, V3), n: V3) -> V3 {
        let (mine, theirs) = if first { (0, 1) } else { (1, 0) };
        let gone = |k: usize, r: V3, at: V3| sub(add(self.x[k], r, 1.0), add(was.0[k], apply(&was.1[k], at), 1.0));
        let slid = sub(gone(i, ri, point.at[mine]), gone(j, rj, point.at[theirs]));
        add(slid, n, -dot(slid, n))
    }

    /**
     * The one thing a point held asks, of a bond or where two meet: a
     * point `ri` from `i`'s centre is `gap` from where one `rj` from `j`'s
     * holds it, and the gap is to close: as much as closes it, less as the
     * hold is `soft`, and no harder than `limit`.
     */
    fn close(&self, w: &[f32], (i, ri): (usize, V3), (j, rj): (usize, V3), gap: V3, soft: f32, limit: f32) -> Option<Pull> {
        let far = length(gap);
        (far > 1e-9).then(|| {
            let way = gap.map(|c| c / far);
            let (ci, cj) = (cross(ri, way), cross(rj, way));
            let turns = [apply(&self.easy[i], ci), apply(&self.easy[j], cj)];
            Pull { way, hard: (far / (w[i] + dot(ci, turns[0]) + w[j] + dot(cj, turns[1]) + soft)).min(limit), turns, levers: [ci, cj] }
        })
    }
}

/**
 * What closing a gap asks of the two it is between: to be pulled together
 * along `way`, so `hard`; and how being pulled so, as hard as one, turns
 * each. The first is moved against the gap, the second with it.
 */
struct Pull {
    way: V3,
    hard: f32,
    turns: [V3; 2],
    levers: [V3; 2],
}

impl Pull {
    /** What it moves its first end by, or its second, one moved as easily as `w`: along, and turning. */
    fn moves(&self, w: f32, second: bool) -> (V3, V3) {
        let hard = if second { self.hard } else { -self.hard };
        (self.way.map(|c| c * hard * w), self.turns[usize::from(second)].map(|c| c * hard))
    }

    /**
     * Adds to `ways` how it lies in the six ways its first end, or its
     * second, moves: the projection onto the move that closes it, as if
     * it alone were asked, for one moved as easily as `w`. Rank one.
     */
    fn lies(&self, w: f32, second: bool, ways: &mut M6) {
        let k = usize::from(second);
        let (lever, turn) = (self.levers[k], self.turns[k]);
        let moved: [f64; 6] = std::array::from_fn(|a| f64::from(if a < 3 { self.way[a] * w } else { turn[a - 3] }));
        let by: [f64; 6] = std::array::from_fn(|a| f64::from(if a < 3 { self.way[a] } else { lever[a - 3] }));
        let easily = f64::from(w + dot(lever, turn));
        (0..6).for_each(|r| (0..6).for_each(|c| ways[r][c] += moved[r] * by[c] / easily));
    }
}

type M6 = [[f64; 6]; 6];

/**
 * A particle, or what one would be for parts made one: what the measure
 * of need reads (World::wants). Where the middle of its box is, how it is
 * turned, how wide, how rounded; how fast its matter goes; how heavy;
 * whether its box is mostly empty.
 */
struct Body {
    middle: Pos,
    turn: Mat,
    half: V3,
    round: f32,
    speed: f32,
    mass: f32,
    loose: bool,
}

/**
 * The most that asks lying `ways` move a particle together: the largest
 * eigenvalue of their sum of projections, from above, as the eighth root
 * of the trace of its eighth power. At most 6^(1/8), 1.25, times too much.
 */
fn most(ways: &M6) -> f64 {
    // Over its trace, each time it is squared, lest it overflow: λ = t₀ t₁^(1/2) t₂^(1/4) tr(m₃)^(1/8).
    let (mut m, mut most, mut root) = (*ways, 1.0f64, 1.0f64);
    for _ in 0..3 {
        let t = (0..6).map(|i| m[i][i]).sum::<f64>();
        if t <= 0.0 {
            return 0.0;
        }
        most *= t.powf(root);
        m = std::array::from_fn(|r| std::array::from_fn(|c| (0..6).map(|k| m[r][k] * m[k][c]).sum::<f64>() / (t * t)));
        root /= 2.0;
    }
    most * (0..6).map(|i| m[i][i]).sum::<f64>().powf(root)
}

/**
 * What is asked of a particle: what its asks move it by, along and
 * turning, summed; how they lie to each other (Pull::lies); and how many.
 */
#[derive(Default)]
struct Asking {
    sum: (V3, V3),
    ways: M6,
    asks: usize,
}

impl Asking {
    /** `pull`, asked of it, one moved as easily as `w`, as its second end or its first. */
    fn ask(&mut self, pull: &Pull, w: f32, second: bool) {
        let (along, turning) = pull.moves(w, second);
        self.sum = (add(self.sum.0, along, 1.0), add(self.sum.1, turning, 1.0));
        pull.lies(w, second, &mut self.ways);
        self.asks += 1;
    }

    /**
     * How far it moves for all asked of it, along and turning: as much of
     * their sum as closes what is asked most (most). Asked anything, one
     * ask at least is asked most, so it takes no more than all of one.
     */
    fn moved(&self) -> (V3, V3) {
        let share = (1.0 / most(&self.ways).max(1.0)) as f32;
        (self.sum.0.map(|c| c * share), self.sum.1.map(|c| c * share))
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

impl World {
    /** Asleep particles whose boxes may come within `r` of `p` along each axis, of any class. */
    pub(crate) fn near(&self, p: Pos, r: f32, each: impl FnMut(u32)) {
        found(&self.still, p, r, each);
    }

    /** The awake but the walker, by class as the asleep are, in cells twice as wide as the finest at least. */
    pub(crate) fn moving(&self) -> Cells {
        let mut moving = Cells::default();
        for &a in self.awake.iter().filter(|&&a| a != self.player) {
            let level = crate::class(self.far(a)).max(1);
            moving[level as usize].entry(World::cell(self.particle(a).pos, level)).or_default().push(a);
        }
        moving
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
        let (world, moving) = (self, &self.moving());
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
            found(moving, pa.pos, r, |b| {
                if b > a || a == player {
                    consider(b);
                }
            });
            pairs
        };
        spread(self.threads, movers.len(), 64, find).into_iter().flatten().collect()
    }

    /**
     * How heavy a particle may be where it meets `q`, and be no finer: no
     * heavier than twice an awake one, as each settles what it meets with
     * that alone, and the heavier would press through the lighter,
     * though it lay on the ground. And not at all, were its box mostly
     * empty (`loose`): its matter may not be where it is met.
     */
    fn may(&self, loose: bool, q: u32) -> f32 {
        let other = self.particle(q);
        if loose {
            0.0
        } else if other.awake && q != self.player {
            2.0 * other.mass
        } else {
            f32::MAX
        }
    }

    /** Particle `p`, as the measure of need reads it (World::wants): none, if it is asleep or split no further. */
    fn body(&self, p: u32) -> Option<Body> {
        let particle = self.particle(p);
        (particle.awake && self.divisible(p)).then(|| Body {
            middle: particle.middle(),
            turn: matrix(particle.turn),
            half: particle.half,
            round: particle.round,
            speed: particle.speed(),
            mass: particle.mass,
            loose: self.loose(particle.node),
        })
    }

    /**
     * Node `n`'s parts, awake, made one particle, as the measure of need
     * reads it: lying where its first part's frame has it.
     */
    fn made_one(&self, n: u32) -> Option<Body> {
        let node = &self.nodes[n as usize];
        let first = node.children.iter().flatten().find_map(|&c| self.nodes[c as usize].particle)?;
        let (lies, born) = (self.particle(first), self.nodes[self.particle(first).node as usize].matter.centre);
        Some(Body {
            middle: crate::placed(lies.pos, lies.turn, [0, 1, 2].map(|k| node.matter.centre[k] + f64::from(node.off[k]) - born[k])),
            turn: matrix(lies.turn),
            half: node.half,
            round: 0.0,
            speed: lies.speed(),
            mass: node.matter.mass as f32,
            loose: self.loose(n),
        })
    }

    /**
     * The measure of need, the one for splitting and for merging, so
     * neither undoes the other: whether `me`, moving, is to be finer
     * where it meets `q`. Heavier than it may be there (World::may), and
     * coming within as near of it as the two may come in a step of `dt`.
     * Asked of two that meet: not bonded, and not lying as generated
     * (born so, they rest so); and of the parts of either, as the two did.
     */
    fn wants(&self, me: &Body, q: u32, dt: f32) -> bool {
        let other = self.particle(q);
        if self.finest || me.mass <= self.may(me.loose, q) {
            return false;
        }
        let near = (me.speed + other.speed()) * dt * 1.5 + 0.01;
        let mut points = Vec::new();
        meet(
            Solid { x: delta(me.middle, other.middle()), turn: &me.turn, half: me.half.map(|h| h + near), round: me.round },
            Solid { x: [0.0; 3], turn: &matrix(other.turn), half: other.half, round: other.round },
            &mut points,
        );
        !points.is_empty()
    }

    /**
     * Of `pairs`, those that meet, not lying as generated, where one is to
     * be finer (World::wants): it, and what it meets, with that one's
     * node, to know it by.
     */
    fn met(&self, pairs: &[(u32, u32)], dt: f32) -> Vec<(u32, u32, u32)> {
        let meeting = pairs.iter().filter(|&&(a, b)| !self.together(a, b));
        let wants = |&(p, q): &(u32, u32)| self.body(p).is_some_and(|me| self.wants(&me, q, dt));
        meeting.flat_map(|&(a, b)| [(a, b), (b, a)]).filter(wants).map(|(p, q)| (p, q, self.particle(q).node)).collect()
    }

    /**
     * Whether node `n`'s parts, awake, made one particle, would be asked
     * to be finer at once (World::wants), by what it would meet: what is
     * near, awake and asleep, bonded to none of them, and not lying as
     * generated with them.
     */
    pub(crate) fn asked_finer(&self, n: u32, dt: f32) -> bool {
        let Some(me) = self.made_one(n) else { return false };
        let parts: Vec<u32> = self.nodes[n as usize].children.iter().flatten().filter_map(|&c| self.nodes[c as usize].particle).collect();
        let reach = length(me.half) + me.speed * dt * 1.5 + MARGIN;
        let mut near = Vec::new();
        self.near(me.middle, reach, |q| near.push(q));
        found(&self.moving(), me.middle, reach, |q| near.push(q));
        let bonded = |q: u32| {
            parts
                .iter()
                .any(|&p| self.particle(p).bonds.iter().any(|&b| self.bonds[b as usize].as_ref().is_some_and(|k| k.a == q || k.b == q)))
        };
        near.into_iter().any(|q| !parts.contains(&q) && !bonded(q) && !self.together(parts[0], q) && self.wants(&me, q, dt))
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
     * in an order of its own (by neighbour), then as much of their sum as
     * closes what is asked most (Pull::lies, most). What
     * moves it is its neighbours alone; particles are moved on threads,
     * each by one, and the same bit for bit on any number of them. A bond
     * is worked out by both its ends, each to the same bits (as its first
     * end sees it). Whether it broke is judged once, of where the step
     * leaves its ends: broken in a substep, the two were held by nothing
     * till contacts were found again, and sank into each other (README.md).
     * The bonds that broke, by their ends.
     */
    pub fn step(&mut self, dt: f32, substeps: usize) -> Vec<[u32; 2]> {
        self.now += f64::from(dt);
        // The pairs that may meet: what is to be finer where it would meet another split there first (World::met).
        let pairs = loop {
            let pairs = self.contacts(dt);
            let met = self.met(&pairs, dt);
            if met.is_empty() {
                break pairs;
            }
            // Each split as far as it wants to be, where it meets what it met: unless that was split before it.
            for (p, q, of) in met {
                let n = self.particle(p).node;
                let unsplit = |world: &World| world.particles.get(q as usize).is_some_and(|q| q.as_ref().is_some_and(|q| q.node == of));
                self.rend(n, |world, p| unsplit(world) && world.body(p).is_some_and(|me| world.wants(&me, q, dt)));
            }
        };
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
        // The pairs that may meet, and how deep each pair was born in each
        // other, as generated, unturned: the rest of the points they meet
        // at. What was born overlapping stays so, at rest, and nothing
        // presses in a little more each step.
        let mut meeting: Vec<(u32, u32, f32)> = Vec::with_capacity(pairs.len());
        for &(a, b) in &pairs {
            let (a, b) = (index(a, &mut ids), index(b, &mut ids));
            let (pa, pb) = (self.particle(ids[a as usize]), self.particle(ids[b as usize]));
            let born =
                |p: &crate::Particle| self.nodes.get(p.node as usize).map(|n| [0, 1, 2].map(|i| n.matter.centre[i] + f64::from(n.off[i])));
            let deep = match (born(pa), born(pb)) {
                (Some(ca), Some(cb)) if self.together(ids[a as usize], ids[b as usize]) => {
                    (0..3).map(|i| pa.half[i] + pb.half[i] - (ca[i] - cb[i]).abs() as f32).fold(f32::MAX, f32::min).max(0.0)
                }
                _ => 0.0,
            };
            for (i, other, first) in [(a, b, true), (b, a, false)] {
                if (i as usize) < awake {
                    edges[i as usize].push(Edge { other, bond: NONE, first, pair: meeting.len() as u32 });
                }
            }
            meeting.push((a, b, deep));
        }
        for e in &mut edges {
            e.sort_by_key(|e| (e.bond == NONE, e.other, e.bond));
        }
        let origin = self.particle(self.player).pos;
        let all = || ids.iter().map(|&p| self.particle(p));
        let w: Vec<f32> = all().map(|p| if p.awake { 1.0 / p.mass } else { 0.0 }).collect();
        // Each one's inertia about its own axes, and how easily it turns about each: asleep, not at all.
        let inertia: Vec<Mat> = ids.iter().map(|&p| self.inertia(p)).collect();
        let easy: Vec<Mat> = all().zip(&inertia).map(|(p, i)| if p.awake { inverted(i) } else { [[0.0; 3]; 3] }).collect();
        let mut at = Poses::new(all().map(|p| delta(p.pos, origin)).collect(), all().map(|p| p.turn).collect(), &easy);
        let mut v: Vec<V3> = all().map(|p| p.vel).collect();
        let mut spin: Vec<V3> = all().map(|p| p.spin).collect();
        let mu: Vec<f32> = all().map(|p| p.material.props().friction).collect();
        let (start, start_turn) = (at.x.clone(), at.turn.clone());
        let h = dt / substeps as f32;
        let drag: Vec<f32> = ids.iter().map(|&p| (-AIR * self.volume(p) / self.particle(p).mass * h).exp()).collect();
        let half: Vec<V3> = all().map(|p| p.half).collect();
        let off: Vec<V3> = all().map(|p| p.off).collect();
        let round: Vec<f32> = all().map(|p| p.round).collect();
        let player = local[&self.player] as usize;
        let walker_falls = !self.flying;
        // The asleep that moving matter struck, and where: to wake.
        let mut struck: Vec<(u32, V3)> = Vec::new();
        let (mut grounded, mut asks) = (false, 0);
        let turning: Vec<Mat> = (0..awake).map(|i| about(&at.turn[i], &inertia[i])).collect();
        // How easily each turns, the way it turns most easily: no more easily than this (Gershgorin's).
        let nimble: Vec<f32> = easy.iter().map(|e| e.iter().map(|row| row.iter().map(|x| x.abs()).sum()).fold(0.0, f32::max)).collect();
        let (threads, bonds) = (self.threads, &self.bonds);
        let matter =
            coarse::Matter { awake, w: &w, nimble: &nimble, inertia: &turning, mu: &mu, edges: &edges, bonds, h, substeps, threads };
        let fixed: Vec<Pos> = ids[..awake].iter().map(|&p| self.particle(p).pos).collect();
        let groups = coarse::Groups::new(&matter, &at, &fixed);
        for substep in 0..substeps {
            let (prev, prev_q, prev_turn) = (at.x.clone(), at.q.clone(), at.turn.clone());
            for i in 0..awake {
                if i != player || walker_falls {
                    v[i][1] -= GRAVITY * h;
                }
                at.x[i] = add(at.x[i], v[i], h);
                // Turning on, its angular momentum kept: about its own axes, where its inertia is as it is.
                let s = back(&at.turn[i], spin[i]);
                let pull = cross(s, apply(&inertia[i], s));
                spin[i] = add(spin[i], apply(&at.turn[i], apply(&easy[i], pull)), -h);
                at.q[i] = turned(at.q[i], spin[i].map(|s| s * h));
            }
            at.frames(&easy);
            // How fast each came, before anything held it.
            let (came, came_spin) = (v.clone(), spin.clone());
            // Where each pair meets, as they would go.
            let solid = |i: u32| {
                let (i, turn) = (i as usize, &at.turn[i as usize]);
                Solid { x: add(at.x[i], apply(turn, off[i]), 1.0), turn, half: half[i], round: round[i] }
            };
            let touches: Vec<Vec<Point>> = spread(threads, meeting.len(), 64, |k| {
                let ((a, b, deep), mut points) = (meeting[k], Vec::new());
                meet(solid(a), solid(b), &mut points);
                // Each point's rest: the second's as deep in as the two were born.
                points.retain_mut(|point| {
                    // From each one's centre of mass, not its box's middle.
                    point.at = [add(point.at[0], off[a as usize], 1.0), add(point.at[1], off[b as usize], 1.0)];
                    point.at[1] = add(point.at[1], back(&at.turn[b as usize], point.normal), -deep);
                    point.depth -= deep;
                    point.depth > 0.0
                });
                points
            });
            groups.correct(&matter, &mut at, (&prev, &prev_turn), &touches);
            at.frames(&easy);
            let (at_was, prev, prev_turn, came, came_spin, start_turn) = (&at, &prev, &prev_turn, &came, &came_spin, &start_turn);
            // What is asked of each; whether the walker stands; what asleep it struck, and where.
            let gather = |i: usize| -> (Asking, bool, Option<(u32, V3)>) {
                let at = at_was;
                let (mut asking, mut grounded, mut struck) = (Asking::default(), false, None);
                for e in &edges[i] {
                    let j = e.other as usize;
                    if e.bond != NONE {
                        // As its first end sees it, by both: its three points held.
                        let bond = bonds[e.bond as usize].as_ref().expect("a bond");
                        let (a, b) = if e.first { (i, j) } else { (j, i) };
                        at.held(&w, bond, a, b, h).iter().flatten().for_each(|pull| asking.ask(pull, w[i], !e.first));
                        continue;
                    }
                    for point in &touches[e.pair as usize] {
                        // Pressed in as they would have gone; still, unless groups have pushed them apart since (coarse.rs).
                        let (n, ri, rj, depth) = at.touch(i, j, point, e.first);
                        grounded |= i == player && n[1] > 0.6;
                        // A point where two meet is held only pushed: its gap the way out, by how far it is in.
                        let Some(push) = at.close(&w, (i, ri), (j, rj), n.map(|c| -c * depth.max(0.0)), 0.0, f32::MAX) else { continue };
                        // What is asleep is struck by what has come at it so fast since the step began: in a substep, what only trembles has.
                        if j >= awake && i != player {
                            let began = add(start[i], apply(&start_turn[i], point.at[usize::from(!e.first)]), 1.0);
                            if -dot(n, sub(add(at.x[i], ri, 1.0), began)) > STRIKES * h * (substep + 1) as f32 {
                                struck = Some((e.other, add(at.x[j], rj, 1.0)));
                            }
                        }
                        // And across, from sliding as it has this substep: no harder than it is pushed, times friction.
                        let slid = at.slid((prev, prev_turn), point, e.first, (i, ri), (j, rj), n);
                        let rub = at.close(&w, (i, ri), (j, rj), slid, 0.0, mu[i].min(mu[j]) * push.hard);
                        [Some(push), rub].iter().flatten().for_each(|pull| asking.ask(pull, w[i], false));
                    }
                }
                (asking, grounded, struck)
            };
            let gathered = spread(threads, awake, 256, gather);
            grounded = gathered.iter().any(|g| g.1);
            struck.extend(gathered.iter().filter_map(|g| g.2));
            asks += gathered.iter().map(|g| g.0.asks).sum::<usize>();
            for (i, (asking, ..)) in gathered.iter().enumerate() {
                let (along, turning) = asking.moved();
                let (x, q) = (add(at.x[i], along, 1.0), turned(at.q[i], turning));
                v[i] = sub(x, prev[i]).map(|d| d / h * drag[i]);
                spin[i] = angle(mul(q, inverse(prev_q[i]))).map(|a| a / h * drag[i]);
                (at.x[i], at.q[i]) = (x, q);
            }
            // What a contact pushed apart goes on as fast as it was pushed:
            // each contact takes back the speed it gave the two apart, past
            // what they came with (README.md, "A contact stops"): asked as a
            // point is held, of their speeds.
            let (now, now_spin) = (&v, &spin);
            let slowing = |i: usize| -> Asking {
                let mut asking = Asking::default();
                for e in edges[i].iter().filter(|e| e.bond == NONE) {
                    let j = e.other as usize;
                    for point in &touches[e.pair as usize] {
                        // Pressed in as they would have gone: by groups pushed apart since, maybe.
                        let (n, ri, rj, _) = at.touch(i, j, point, e.first);
                        let parting =
                            |v: &[V3], spin: &[V3]| dot(n, sub(add(v[i], cross(spin[i], ri), 1.0), add(v[j], cross(spin[j], rj), 1.0)));
                        let given = parting(now, now_spin) - parting(came, came_spin).max(0.0);
                        if let Some(pull) = at.close(&w, (i, ri), (j, rj), n.map(|c| c * given.max(0.0)), 0.0, f32::MAX) {
                            asking.ask(&pull, w[i], false);
                        }
                    }
                }
                asking
            };
            for (i, asking) in spread(threads, awake, 256, slowing).iter().enumerate() {
                let (along, turning) = asking.moved();
                (v[i], spin[i]) = (add(v[i], along, 1.0), add(spin[i], turning, 1.0));
            }
            at.frames(&easy);
        }
        // A bond is broken as the step leaves it: each judged once, by its first end, or its awake one.
        let held = edges.iter().enumerate().flat_map(|(i, e)| e.iter().map(move |e| (i, e)));
        let strained = held.filter(|(_, e)| e.bond != NONE && (e.first || e.other as usize >= awake)).filter(|&(i, e)| {
            let (bond, j) = (bonds[e.bond as usize].as_ref().expect("a bond"), e.other as usize);
            if e.first { at.broken(&w, bond, i, j, h) } else { at.broken(&w, bond, j, i, h) }
        });
        let gone: Vec<u32> = strained.map(|(_, e)| e.bond).collect();
        self.grounded = grounded;
        self.struck.extend(struck.into_iter().map(|(j, x)| (ids[j as usize], moved(origin, x))));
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
        self.asks += asks;
        // Where each is to be split is found before any is: splitting makes bonds anew.
        let parted: Vec<_> = gone.iter().map(|&id| self.part(id)).collect();
        let ends = |id: u32| self.bonds[id as usize].as_ref().map(|b| [b.a, b.b]).expect("a bond");
        let broken: Vec<_> = gone.iter().zip(&parted).filter(|(_, part)| part.is_none()).map(|(&id, _)| (id, ends(id))).collect();
        for &(id, _) in &broken {
            self.sever(id);
        }
        for (n, at) in parted.into_iter().flatten().flatten() {
            self.rend(n, around(at, 0.01));
        }
        let broken = broken.into_iter().map(|(_, ends)| ends).collect();
        self.drowse();
        broken
    }

    /**
     * The bond `id` is pulled too far apart. Between two that split no
     * further it breaks, for good (World::sever): nothing to split.
     * Coarse matter might break part way: an end that splits is split
     * where the two hold, to its finest there, and its parts hold as
     * they touch, anew. The nodes to split, and where.
     */
    fn part(&self, id: u32) -> Option<Vec<(u32, Pos)>> {
        let bond = self.bonds[id as usize].as_ref().expect("a bond");
        let (a, b) = (bond.a, bond.b);
        if self.finest || !(self.divisible(a) || self.divisible(b)) {
            return None;
        }
        // Where each one's box is nearest the other's middle.
        let nearest = |p: u32, q: u32| {
            let (p, q) = (self.particle(p), self.particle(q));
            let l = p.to(q.pos);
            (p.node, moved(p.middle(), apply(&matrix(p.turn), [0, 1, 2].map(|k| l[k].clamp(-p.half[k], p.half[k])))))
        };
        Some([nearest(a, b), nearest(b, a)].into_iter().filter(|&(n, _)| n != NONE).collect())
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

    /** What bond `id` pulls its first end with, N, as a substep of `h` takes it, both its ends awake: its three points', summed. */
    #[cfg(test)]
    pub(crate) fn carried(&self, id: u32, h: f32) -> V3 {
        let bond = self.bonds[id as usize].as_ref().expect("a bond");
        let ends = [bond.a, bond.b].map(|p| self.particle(p));
        let easy: Vec<Mat> = [bond.a, bond.b].iter().map(|&p| inverted(&self.inertia(p))).collect();
        let at = Poses::new(vec![[0.0; 3], delta(ends[1].pos, ends[0].pos)], ends.iter().map(|p| p.turn).collect(), &easy);
        at.held(&ends.map(|p| 1.0 / p.mass), bond, 0, 1, h)
            .iter()
            .flatten()
            .fold([0.0; 3], |sum, pull| add(sum, pull.way, -pull.hard / (h * h)))
    }

    /** The first particle on the ray from `eye` along `dir` (unit), within `reach`: it and how far. */
    pub fn ray(&self, eye: Pos, dir: [f32; 3], reach: f32) -> Option<(u32, f32)> {
        let mut best: Option<(u32, f32)> = None;
        let mut test = |q: u32| {
            if q == self.player {
                return;
            }
            let p = self.particle(q);
            let (t, out) = within(p.to(eye), p.local(dir), p.half);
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
     * What the walker strikes, looking from `eye` along `dir`, and where:
     * matter there as fine as can be, within `r` of where it is struck.
     */
    fn strikes(&mut self, eye: Pos, dir: [f32; 3], r: f32) -> Option<(u32, Pos)> {
        let (_, t) = self.ray(eye, dir, REACH)?;
        let at = moved(eye, dir.map(|d| d * t));
        let mut near = self.awake.clone();
        self.near(at, r, |q| near.push(q));
        for n in near.into_iter().filter(|&q| q != self.player).map(|q| self.particle(q).node).collect::<Vec<_>>() {
            self.rend(n, around(at, r));
        }
        self.ray(eye, dir, REACH).map(|(p, _)| (p, at))
    }

    /**
     * A chop where the walker looks from `eye` along `dir`: the finest
     * matter within CHOP of where it strikes taken away, what it strikes
     * too; and what it strikes woken, with what holds to it: what holds it
     * up may no longer.
     * What it took, each its material and mass: nothing, if it struck nothing.
     */
    pub fn chop(&mut self, eye: Pos, dir: [f32; 3]) -> Vec<(Material, f32)> {
        let Some((p, at)) = self.strikes(eye, dir, CHOP) else { return Vec::new() };
        let mut taken = Vec::new();
        let mut take = |q: u32, world: &World| {
            let p = world.particle(q);
            if q != world.player && world.whole(q) && p.material != Material::Rock && p.out(at) < CHOP {
                taken.push(q);
            }
        };
        self.near(at, CHOP, |q| take(q, self));
        for &q in &self.awake {
            take(q, self);
        }
        taken.sort_unstable();
        taken.dedup();
        let took = taken.iter().map(|&q| (self.particle(q).material, self.particle(q).mass)).collect();
        // Where matter is taken away it stays split: before what is left is woken, as coarse as it holds together.
        for &q in &taken {
            self.pin(self.particle(q).node);
        }
        self.wake(p);
        for q in taken {
            // Its neighbours keep what they held of it: woken, they would not bond again.
            self.lost += self.particle(q).heat;
            self.lit -= self.particle(q).alight + self.particle(q).burnt;
            self.remove(q);
        }
        took
    }

    /** A push where the walker looks: what it strikes woken, and what is within a metre of where it strikes set moving along `dir`, by a blow. */
    pub fn push(&mut self, eye: Pos, dir: [f32; 3], speed: f32) -> bool {
        let Some((p, at)) = self.strikes(eye, dir, 0.0) else { return false };
        self.wake(p);
        let mass: f32 = self.struck_by(at).iter().map(|&q| self.particle(q).mass).sum();
        self.blow(at, dir.map(|d| d * speed * mass));
        true
    }

    /** The awake particles whose boxes are within a metre of `at`. */
    fn struck_by(&self, at: Pos) -> Vec<u32> {
        let near = |q: &u32| {
            let p = self.particle(*q);
            *q != self.player && p.out(at) < 1.0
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
            let easy = inverted(&self.inertia(q));
            let p = self.particle_mut(q);
            let share = impulse.map(|i| i * p.mass / mass);
            let to = p.to(at);
            let arm = [0, 1, 2].map(|k| p.off[k] + to[k].clamp(-(p.half[k] - 1.0).max(0.0), (p.half[k] - 1.0).max(0.0)));
            let pull = cross(arm, p.local(share));
            p.vel = add(p.vel, share, 1.0 / p.mass);
            p.spin = add(p.spin, apply(&matrix(p.turn), apply(&easy, pull)), 1.0);
        }
    }

    /** Whether the boxes of `p` and `q` touch, as they lie: within a centimetre. */
    pub(crate) fn touching(&self, p: u32, q: u32) -> bool {
        let (a, b) = (self.particle(p), self.particle(q));
        let (ta, tb) = (matrix(a.turn), matrix(b.turn));
        let solid = |p: &crate::Particle, x: V3, turn| Solid { x, turn, half: p.half.map(|h| h + 0.005), round: p.round };
        let mut points = Vec::new();
        meet(solid(a, delta(a.middle(), b.middle()), &ta), solid(b, [0.0; 3], &tb), &mut points);
        !points.is_empty()
    }

    /** Whether `p` is of a piece split no further. */
    fn whole(&self, p: u32) -> bool {
        self.nodes.get(self.particle(p).node as usize).is_some_and(|n| !n.piece.divisible())
    }

    /** Whether `p` is of a piece that splits. */
    fn divisible(&self, p: u32) -> bool {
        self.nodes.get(self.particle(p).node as usize).is_some_and(|n| n.piece.divisible())
    }

    /**
     * After a step: wakes what moving matter struck, split first where
     * it was struck, to its finest there, if coarse; and makes one
     * particle again of awake parts that keep to each other (World::knit).
     * `dt`: how long the step was.
     */
    pub fn recut(&mut self, dt: f32) {
        // By node, each once: particles split and made one are others.
        let struck = std::mem::take(&mut self.struck);
        let asleep = |p: u32| self.particles.get(p as usize).is_some_and(|p| p.as_ref().is_some_and(|p| !p.awake));
        let mut struck: Vec<(u32, Pos)> =
            struck.into_iter().filter(|&(p, _)| asleep(p)).map(|(p, at)| (self.particle(p).node, at)).collect();
        struck.sort_unstable();
        struck.dedup_by_key(|s| s.0);
        for (mut n, at) in struck {
            // Of its parts, once split there, the one struck: the nearest, each time.
            let far = |world: &World, n: u32| world.nodes[n as usize].particle.map_or(f32::MAX, |p| world.particle(p).out(at));
            self.rend(n, around(at, 0.01));
            while let Some(children) = &self.nodes[n as usize].children {
                n = *children.iter().min_by(|a, b| far(self, **a).total_cmp(&far(self, **b))).expect("parts");
            }
            if let Some(p) = self.nodes[n as usize].particle.filter(|&p| self.whole(p) && far(self, n) < 0.01) {
                self.wake(p);
            }
        }
        if !self.finest {
            self.knit(dt);
        }
    }
}

/** Whether a particle's box is within `r` of `at`: what is to be finer where matter is struck, chopped or broken. */
fn around(at: Pos, r: f32) -> impl Fn(&World, u32) -> bool {
    move |world, p| world.particle(p).out(at) <= r
}

/**
 * The particles `by` their classes and cells whose boxes may come within
 * `r` of `p` along each axis: a class's reach half its cells wide. By the
 * cells that near, or by those that hold any, whichever are fewer: a
 * particle tens of metres wide is near millions of the finest cells.
 */
pub(crate) fn found(by: &Cells, p: Pos, r: f32, mut each: impl FnMut(u32)) {
    for (level, cells) in by.iter().enumerate().filter(|(_, cells)| !cells.is_empty()) {
        let reach = r + size(level as u8) as f32 / 2.0;
        let lo = World::cell(moved(p, [-reach; 3]), level as u8);
        let hi = World::cell(moved(p, [reach; 3]), level as u8);
        if (0..3).map(|i| (hi[i] - lo[i] + 1) as f64).product::<f64>() > cells.len() as f64 {
            let near = cells.iter().filter(|(c, _)| (0..3).all(|i| lo[i] <= c[i] && c[i] <= hi[i]));
            near.for_each(|(_, list)| list.iter().for_each(|&q| each(q)));
            continue;
        }
        for x in lo[0]..=hi[0] {
            for y in lo[1]..=hi[1] {
                for z in lo[2]..=hi[2] {
                    if let Some(list) = cells.get(&[x, y, z]) {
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
