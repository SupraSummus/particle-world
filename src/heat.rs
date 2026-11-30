//! Heat and fire (README.md): amounts a particle holds, that add up, a
//! node's the sum of its parts'. Heat, counted in whole units over what it
//! would hold at the air's temperature; temperature is derived: heat over
//! mass times the material's specific heat. And how much of it is alight,
//! and how much has burnt out, in grams of what it was unburnt: the rest
//! of it is unburnt yet.
//!
//! Heat passes between particles where their matter touches, asleep or
//! awake, fine or coarse, and to the air from what touches nothing. Fire
//! goes through matter as a front, at its material's speed: from what has
//! burnt through into what touches it, across where they touch; and
//! within a particle, around what of it is alight. What is alight burns
//! out, a sixtieth of it a second, lighter and warmer by it, till only
//! ash is left. Only particles that hold heat or fire are looked at.

use crate::turn::{V3, add, apply, extent, matrix};
use crate::{Material, NONE, Pos, World, delta, moved};

/** A joule, in the units heat is counted in. */
const JOULE: f64 = 1000.0;
/** A kilogram, in the units matter alight and burnt out is counted in. */
pub(crate) const GRAM: f64 = 1000.0;
/** How readily the air takes heat from what it touches, W/(m² K). */
const AIR: f64 = 20.0;
/** What burning gives, J/kg; how long what is alight takes to burn out, about, s; and how much of it is left, ash. */
const BURNS: f64 = 15e6;
const BURNING: f64 = 60.0;
pub(crate) const ASH: f64 = 0.05;
/** How much matter is set alight by hand, kg: as much, however large the particle struck. */
const LIT: f64 = 10.0;
/** How much there is around a ball, for how much there is in it: (36π)^(1/3), times that to the power 2/3. */
const BALL: f64 = 4.835_975_862;

/**
 * The heat that passes in `dt` between two particles `warmer` kelvins
 * apart, of heat capacities `ca` and `cb`, with conductance `g` (W/K)
 * between them. An implicit step for the pair alone: stable for any
 * `dt`, and never past equal temperatures. The air's capacity is infinite.
 */
fn passed(warmer: f64, ca: f64, cb: f64, g: f64, dt: f64) -> f64 {
    let through = g * JOULE * dt;
    warmer * through / (1.0 + through * (1.0 / ca + 1.0 / cb))
}

/** How two particles touch: over how much, m²; how far it is from the middle of each to there, m; and where, about. */
struct Touch {
    area: f64,
    through: f64,
    beyond: f64,
    at: Pos,
}

impl World {
    /** How much heat a kelvin is to `p`, in heat's units. */
    pub(crate) fn capacity(&self, p: u32) -> f64 {
        let particle = self.particle(p);
        f64::from(particle.mass) * f64::from(particle.material.props().holds) * JOULE
    }

    /** How warm `p` is, K over the air. */
    pub fn warmth(&self, p: u32) -> f64 {
        self.particle(p).heat as f64 / self.capacity(p)
    }

    /** Warms `p` by `kelvins`: heat made, as burning's is. */
    pub fn heat(&mut self, p: u32, kelvins: f64) {
        let heat = (kelvins * self.capacity(p)).round() as i64;
        self.particle_mut(p).heat += heat;
        self.made += heat;
        self.hot.push(p);
    }

    /** What `p` weighed before any of it burnt out, kg: what it weighs, and what went up in smoke. */
    fn weighed(&self, p: u32) -> f64 {
        let particle = self.particle(p);
        let now = self.nodes.get(particle.node as usize).map_or(f64::from(particle.mass), |n| n.matter.mass);
        now + (1.0 - ASH) * particle.burnt as f64 / GRAM
    }

    /** How much of `p` is unburnt yet, in grams: none, if it does not burn. */
    pub fn unburnt(&self, p: u32) -> i64 {
        let particle = self.particle(p);
        if particle.material.props().burns <= 0.0 {
            return 0;
        }
        ((self.weighed(p) * GRAM).round() as i64 - particle.alight - particle.burnt).max(0)
    }

    /**
     * Sets `p` alight where it is struck, at `at`: LIT of it, or what of
     * it is unburnt; as much matter, however large it is. Whether it burns.
     */
    pub fn kindle(&mut self, p: u32, at: Pos) -> bool {
        let lit = self.unburnt(p).min((LIT * GRAM) as i64);
        if lit > 0 {
            let at = self.particle(p).local(delta(at, self.particle(p).pos));
            self.alight(p, lit, Some(at));
            self.hot.push(p);
        }
        lit > 0
    }

    /** Sets on fire what the walker looks at from `eye` along `dir`: whether it burns. */
    pub fn light(&mut self, eye: Pos, dir: V3) -> bool {
        self.ray(eye, dir, crate::sim::REACH).is_some_and(|(p, t)| self.kindle(p, moved(eye, dir.map(|d| d * t))))
    }

    /**
     * `lit` grams more of `p` are alight: kindled at `at` from its centre
     * of mass, in its frame, if said; else where what is unburnt of it
     * is, on average: opposite what has passed, so that burnt through,
     * the middle of what has passed is its own.
     */
    fn alight(&mut self, p: u32, lit: i64, at: Option<V3>) {
        let unburnt = self.unburnt(p) as f32;
        let particle = self.particle_mut(p);
        let passed = (particle.alight + particle.burnt) as f32;
        let at = at.unwrap_or(particle.fire.map(|c| -c * passed / unburnt.max(lit as f32)));
        particle.fire = add(particle.fire.map(|c| c * passed), at, lit as f32).map(|c| c / (passed + lit as f32));
        particle.alight += lit;
        self.lit += lit;
    }

    /**
     * Where `p`'s matter is: the middle of its piece's bounds, and how
     * far they reach along each of the world's axes, as it lies. Not its
     * box, which of a piece mostly empty is only as large as its matter:
     * squares of trees far off touch as the wood does, not as their boxes.
     */
    fn room(&self, p: u32) -> (Pos, V3) {
        let particle = self.particle(p);
        let turn = matrix(particle.turn);
        match self.nodes.get(particle.node as usize) {
            Some(n) => (moved(particle.pos, apply(&turn, n.mid)), extent(&turn, n.span)),
            None => (particle.middle(), particle.wide()),
        }
    }

    /** How much room `p`'s matter is in, m³, and how long that is, the long way, m. */
    fn size(&self, p: u32) -> (f64, f64) {
        let particle = self.particle(p);
        let span = self.nodes.get(particle.node as usize).map_or(particle.half, |n| n.span).map(f64::from);
        (8.0 * span.iter().product::<f64>(), 2.0 * span.into_iter().fold(0.0, f64::max))
    }

    /**
     * How `p` and `q` touch, as they lie, each as far as its matter
     * reaches along the world's axes. Across the axis they overlap least
     * along; none, apart or touching at an edge alone.
     */
    fn touch(&self, p: u32, q: u32) -> Option<Touch> {
        let ((ma, ea), (mb, eb)) = (self.room(p), self.room(q));
        let d = delta(ma, mb);
        let over: V3 = std::array::from_fn(|i| ea[i] + eb[i] - d[i].abs());
        let across = (0..3).min_by(|&i, &j| over[i].total_cmp(&over[j])).expect("an axis");
        let wide = |i: usize| f64::from(over[i].min(2.0 * ea[i].min(eb[i])));
        let area = (0..3).filter(|&i| i != across).map(wide).product::<f64>();
        // The middle of where they overlap, along each axis.
        let at = moved(mb, std::array::from_fn(|i| ((d[i] - ea[i]).max(-eb[i]) + (d[i] + ea[i]).min(eb[i])) / 2.0));
        (over[across] > -0.01 && area > 0.0).then(|| Touch { area, through: f64::from(ea[across]), beyond: f64::from(eb[across]), at })
    }

    /** How much there is of `p` to touch, m². */
    fn surface(&self, p: u32) -> f64 {
        let particle = self.particle(p);
        let [x, y, z] = self.nodes.get(particle.node as usize).map_or(particle.half, |n| n.span).map(f64::from);
        8.0 * (x * y + y * z + z * x)
    }

    /**
     * Steps heat and fire on by `dt`. Each particle that holds any
     * exchanges heat with each particle it touches, and with the air over
     * the rest of it. A pair exchanges through the area it touches over,
     * each particle taking part with that area's share of its capacity,
     * so that many pairs at once cannot overshoot.
     *
     * Fire goes on as a front, `burns` metres a second, kindling what is
     * unburnt behind as much of it as it goes through: of a particle
     * burnt through, alight still, into each it touches, across where
     * they touch; and of one alight within, around what of it has passed,
     * as a ball has it, or what is unburnt, if that is less; no more than
     * across the particle, the long way. The more of the two. So fire
     * goes as fast through matter in large particles as in small. Then
     * what is alight burns out.
     *
     * All is worked out from how things were as the step began: the
     * result does not depend on the order of particles, nor on their
     * numbers.
     */
    pub fn warm(&mut self, dt: f32) {
        let dt = f64::from(dt);
        let mut warm = std::mem::take(&mut self.hot);
        let holds = |world: &World, p: u32| {
            world.particles.get(p as usize).is_some_and(|p| p.as_ref().is_some_and(|p| p.heat != 0 || p.alight > 0))
        };
        warm.retain(|&p| holds(self, p));
        warm.sort_unstable();
        warm.dedup();
        let moving = self.moving();
        let was: std::collections::HashSet<u32> = warm.iter().copied().collect();
        // Exchanges of heat: from, to (NONE: the air), how much. And fire fed: to whom, across how much, where.
        let mut passes: Vec<(u32, u32, i64)> = Vec::new();
        let mut fed: Vec<(u32, f64, Pos)> = Vec::new();
        for &p in &warm {
            let (pos, reach) = (self.particle(p).pos, self.far(p) + 0.01);
            let mut near = Vec::new();
            self.near(pos, reach, |q| near.push(q));
            crate::sim::found(&moving, pos, reach, |q| near.push(q));
            let (k, all, warmth) = (f64::from(self.particle(p).material.props().passes), self.surface(p), self.warmth(p));
            let under = |world: &World, q: u32, area: f64| world.capacity(q) * area / world.surface(q);
            let feeds = self.particle(p).alight > 0 && self.unburnt(p) == 0;
            let mut bare = all;
            for q in near.into_iter().filter(|&q| q != p) {
                let Some(touch) = self.touch(p, q) else { continue };
                bare -= touch.area;
                if feeds && self.unburnt(q) > 0 {
                    fed.push((q, touch.area, touch.at));
                }
                // Each pair's heat once, where both hold some.
                if (q < p && was.contains(&q) && self.particle(q).heat != 0) || self.particle(p).heat == 0 {
                    continue;
                }
                let g = touch.area / (touch.through / k + touch.beyond / f64::from(self.particle(q).material.props().passes));
                let heat = passed(warmth - self.warmth(q), under(self, p, touch.area), under(self, q, touch.area), g, dt);
                passes.push((p, q, heat as i64));
            }
            if bare > 0.0 && self.particle(p).heat != 0 {
                // Rounded away from zero, where pairs round toward it: so the last unit of heat leaves, and a particle is hot no longer.
                let heat = passed(warmth, under(self, p, bare), f64::INFINITY, AIR * bare, dt);
                passes.push((p, NONE, heat.abs().ceil().copysign(heat) as i64));
            }
        }
        // What is kindled: of each fed, and of each alight within, by how much front is in it.
        fed.sort_unstable_by_key(|f| f.0);
        let within = warm.iter().copied().filter(|&p| self.particle(p).alight > 0 && self.unburnt(p) > 0);
        let mut fronts: Vec<(u32, f64, Option<Pos>)> = within.map(|p| (p, 0.0, None)).collect();
        for &(q, area, at) in &fed {
            match fronts.iter_mut().rev().find(|f| f.0 == q) {
                Some(front) => front.1 += area,
                None => fronts.push((q, area, Some(at))),
            }
        }
        let kindled: Vec<(u32, i64, Option<Pos>)> =
            fronts.into_iter().map(|(p, across, at)| (p, self.kindles(p, across, dt), at)).collect();
        // What burns out: a sixtieth of what is alight a second, a gram at least.
        let burning = |world: &World, p: u32| {
            let alight = world.particle(p).alight;
            (p, ((alight as f64 * dt / BURNING).round() as i64).max(1).min(alight))
        };
        let out: Vec<(u32, i64)> = warm.iter().map(|&p| burning(self, p)).filter(|b| b.1 > 0).collect();
        for (p, q, heat) in passes {
            self.particle_mut(p).heat -= heat;
            if q == NONE {
                self.lost += heat;
                continue;
            }
            if !holds(self, q) && !was.contains(&q) {
                warm.push(q);
            }
            self.particle_mut(q).heat += heat;
        }
        for (p, lit, at) in kindled {
            if !holds(self, p) && !was.contains(&p) {
                warm.push(p);
            }
            // Where it was fed, if nothing of it had passed.
            let at = at.filter(|_| self.particle(p).alight + self.particle(p).burnt == 0);
            let at = at.map(|at| self.particle(p).local(delta(at, self.particle(p).pos)));
            self.alight(p, lit, at);
        }
        for (p, out) in out {
            self.burn(p, out);
        }
        self.hot = warm;
    }

    /**
     * How much of `p` is kindled in `dt`, in grams: a front in it, fed
     * across `across` (m²) by what burnt through beside it, goes on as
     * fast as its material burns, through matter as dense as `p`'s is in
     * the room it takes. No more than is unburnt.
     */
    fn kindles(&self, p: u32, across: f64, dt: f64) -> i64 {
        let (unburnt, weighed) = (self.unburnt(p) as f64 / GRAM, self.weighed(p));
        let ((room, long), particle) = (self.size(p), self.particle(p));
        // Around what has passed of it, as a ball has it, or around what has not, if that is less: no more than across it, the long way.
        let within = if particle.alight > 0 {
            (BALL * (unburnt.min(weighed - unburnt) / weighed * room).powf(2.0 / 3.0)).min(room / long)
        } else {
            0.0
        };
        let kindled = f64::from(particle.material.props().burns) * weighed / room * across.max(within) * dt;
        ((kindled * GRAM).ceil() as i64).min(self.unburnt(p))
    }

    /**
     * `out` grams of what is alight of `p` burn out: it is warmer by what
     * that gives, and lighter by what goes up in smoke, its node and
     * each above it too; what is left is ash. Ash, once all of it is.
     */
    fn burn(&mut self, p: u32, out: i64) {
        let smoke = (1.0 - ASH) * out as f64 / GRAM;
        let heat = (smoke * BURNS * JOULE).round() as i64;
        let node = self.particle(p).node;
        let particle = self.particle_mut(p);
        (particle.alight, particle.burnt, particle.heat) = (particle.alight - out, particle.burnt + out, particle.heat + heat);
        self.made += heat;
        let mut n = node;
        while n != NONE {
            let matter = &mut self.nodes[n as usize].matter;
            let lighter = (matter.mass - smoke) / matter.mass;
            (matter.mass, matter.inertia) = (matter.mass - smoke, matter.inertia.map(|row| row.map(|i| i * lighter)));
            n = self.nodes[n as usize].parent;
        }
        if node != NONE {
            self.particle_mut(p).mass = self.nodes[node as usize].matter.mass as f32;
            if self.particle(p).alight == 0 && self.unburnt(p) == 0 {
                (self.particle_mut(p).material, self.nodes[node as usize].matter.material) = (Material::Ash, Material::Ash);
            }
        }
    }
}
