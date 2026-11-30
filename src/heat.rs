//! Heat (README.md): each particle holds some, counted in whole units
//! over what it would hold at the air's temperature, so heat is kept to
//! the unit. A node's heat is the sum of its parts'. Temperature is
//! derived: heat over mass times the material's specific heat.
//!
//! Heat passes between particles whose boxes touch, asleep or awake, fine
//! or coarse, and to the air from what of a box touches nothing. Only
//! particles that hold heat are looked at. What kindles burns, once warm
//! enough: it loses mass, as do the nodes above it, and gives heat, till
//! only ash is left.

use crate::turn::V3;
use crate::{Material, NONE, World, delta};

/** A joule, in the units heat is counted in. */
const JOULE: f64 = 1000.0;
/** How readily the air takes heat from what it touches, W/(m² K). */
const AIR: f64 = 20.0;
/** What burning gives, J/kg; how long what burns takes to burn out, s; and how much of it is left, ash. */
const BURNS: f64 = 15e6;
const BURNING: f64 = 60.0;
const ASH: f64 = 0.05;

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

    /** Sets `p` on fire, if it burns: warms it to half again its kindling temperature. Whether it burns. */
    pub fn kindle(&mut self, p: u32) -> bool {
        let kindles = f64::from(self.particle(p).material.props().kindles);
        if kindles.is_finite() {
            self.heat(p, (1.5 * kindles - self.warmth(p)).max(0.0));
        }
        kindles.is_finite()
    }

    /** Sets on fire what the walker looks at from `eye` along `dir`: whether it burns. */
    pub fn light(&mut self, eye: crate::Pos, dir: V3) -> bool {
        self.ray(eye, dir, crate::sim::REACH).is_some_and(|(p, _)| self.kindle(p))
    }

    /**
     * How the boxes of `p` and `q` touch, as they lie, each as far as it
     * reaches along the world's axes: over how much, m², and how far it is
     * from the middle of each to where they touch, m. Across the axis they
     * overlap least along; none, apart or touching at an edge alone.
     */
    fn touch(&self, p: u32, q: u32) -> Option<(f64, f64, f64)> {
        let (a, b) = (self.particle(p), self.particle(q));
        let (d, ea, eb) = (delta(a.pos, b.pos), a.extent(), b.extent());
        let over: V3 = std::array::from_fn(|i| ea[i] + eb[i] - d[i].abs());
        let across = (0..3).min_by(|&i, &j| over[i].total_cmp(&over[j])).expect("an axis");
        let wide = |i: usize| f64::from(over[i].min(2.0 * ea[i].min(eb[i])));
        let area = (0..3).filter(|&i| i != across).map(wide).product::<f64>();
        (over[across] > -0.01 && area > 0.0).then(|| (area, f64::from(ea[across]), f64::from(eb[across])))
    }

    /** How much there is of `p`'s box to touch, m². */
    fn surface(&self, p: u32) -> f64 {
        let [x, y, z] = self.particle(p).half.map(f64::from);
        8.0 * (x * y + y * z + z * x)
    }

    /**
     * Steps heat on by `dt`. Each hot particle exchanges with each
     * particle it touches, and with the air over the rest of its box.
     * A pair exchanges through the area it touches over, each particle
     * taking part with that area's share of its capacity, so that many
     * pairs at once cannot overshoot. Every exchange is worked out from
     * the temperatures as the step began: the result does not depend on
     * the order of particles, nor on their numbers. Then what is warm
     * enough burns.
     */
    pub fn warm(&mut self, dt: f32) {
        let dt = f64::from(dt);
        let mut warm = std::mem::take(&mut self.hot);
        let holds = |world: &World, p: u32| world.particles.get(p as usize).is_some_and(|p| p.as_ref().is_some_and(|p| p.heat != 0));
        warm.retain(|&p| holds(self, p));
        warm.sort_unstable();
        warm.dedup();
        let moving = self.moving();
        let was: std::collections::HashSet<u32> = warm.iter().copied().collect();
        // Exchanges: from, to (NONE: the air), how much.
        let mut passes: Vec<(u32, u32, i64)> = Vec::new();
        for &p in &warm {
            let (pos, reach) = (self.particle(p).pos, self.particle(p).reach() + 0.01);
            let mut near = Vec::new();
            self.near(pos, reach, |q| near.push(q));
            crate::sim::found(&moving, pos, reach, |q| near.push(q));
            let (k, all, warmth) = (f64::from(self.particle(p).material.props().passes), self.surface(p), self.warmth(p));
            let under = |world: &World, q: u32, area: f64| world.capacity(q) * area / world.surface(q);
            let mut bare = all;
            for q in near.into_iter().filter(|&q| q != p) {
                let Some((area, through, beyond)) = self.touch(p, q) else { continue };
                bare -= area;
                // Each pair once, where both hold heat.
                if q < p && was.contains(&q) {
                    continue;
                }
                let g = area / (through / k + beyond / f64::from(self.particle(q).material.props().passes));
                let heat = passed(warmth - self.warmth(q), under(self, p, area), under(self, q, area), g, dt);
                passes.push((p, q, heat as i64));
            }
            if bare > 0.0 {
                // Rounded away from zero, where pairs round toward it: so the last unit of heat leaves, and a particle is hot no longer.
                let heat = passed(warmth, under(self, p, bare), f64::INFINITY, AIR * bare, dt);
                passes.push((p, NONE, heat.abs().ceil().copysign(heat) as i64));
            }
        }
        for (p, q, heat) in passes {
            self.particle_mut(p).heat -= heat;
            if q == NONE {
                self.lost += heat;
                continue;
            }
            if self.particle(q).heat == 0 && !was.contains(&q) {
                warm.push(q);
            }
            self.particle_mut(q).heat += heat;
        }
        for &p in warm.iter().filter(|p| was.contains(p)) {
            self.burn(p, dt);
        }
        self.hot = warm;
    }

    /**
     * What `p` weighed unburnt, taken to be all of its material: its
     * volume, which burning leaves as it was, times the density. Wrong
     * for a coarse particle of several materials.
     */
    fn unburnt(&self, p: u32) -> f64 {
        let particle = self.particle(p);
        self.nodes.get(particle.node as usize).map_or(0.0, |n| n.matter.volume * f64::from(n.matter.material.props().density))
    }

    /**
     * `p` burns on by `dt`, if it kindles and is warm enough: warmer, and
     * lighter, its node and each above it too, each as much lighter all
     * through. Ash, once only ash is left.
     */
    fn burn(&mut self, p: u32, dt: f64) {
        if self.warmth(p) < f64::from(self.particle(p).material.props().kindles) {
            return;
        }
        let (unburnt, mass) = (self.unburnt(p), f64::from(self.particle(p).mass));
        let left = mass - unburnt * ASH;
        let burnt = (unburnt * dt / BURNING).min(left);
        let heat = (burnt * BURNS * JOULE).round() as i64;
        let particle = self.particle_mut(p);
        (particle.mass, particle.heat) = ((mass - burnt) as f32, particle.heat + heat);
        self.made += heat;
        let mut n = self.particle(p).node;
        if burnt >= left {
            (self.particle_mut(p).material, self.nodes[n as usize].matter.material) = (Material::Ash, Material::Ash);
        }
        while n != NONE {
            let matter = &mut self.nodes[n as usize].matter;
            let lighter = (matter.mass - burnt) / matter.mass;
            (matter.mass, matter.inertia) = (matter.mass - burnt, matter.inertia.map(|row| row.map(|i| i * lighter)));
            n = self.nodes[n as usize].parent;
        }
    }
}
