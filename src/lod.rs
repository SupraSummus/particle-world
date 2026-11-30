//! The tree of matter: the world's particles are a cut through it, fine
//! near the eye and coarse far away. A node is a piece of matter
//! (generator.rs): nearer than DETAIL times its size it is split into the
//! pieces it says, each a node with a particle; far enough, merged back.
//! Its parts are weighed so their masses and volumes add up to its own:
//! what generators estimate is kept exactly. Matter in motion is split
//! and merged as it goes, and goes on as it went (World::going).
//!
//! A node's particle is its frame: its parts are born in it, where the
//! generator says, as it lies; and a node whose parts lie together, as one
//! of them has the others, is one particle again in that one's frame.
//! Moved or not: matter never moved comes back the same to the bit, as
//! what merging does splitting undoes. Only where a bond broke, or matter was
//! taken away, do nodes stay split (pinned): the world's memory is what
//! broke.

use std::sync::Arc;

use crate::generator::{Matter, Piece};
use crate::noise::mix;
use crate::turn::{Mat, Quat, UNTURNED, V3, about, add, apply, cross, dot, inverted, length, matrix, sub};
use crate::{FINEST, Material, NONE, Node, Particle, Pos, UNIT, World, class, delta, fixed, placed};

/** How near a piece may be, in sizes of it, before it is split. */
pub const DETAIL: f64 = 32.0;
/** As near, for a piece out of sight inside matter: only kept from showing through. */
const THROUGH: f64 = 2.0;
/** How much farther than it was split at a node is merged. */
const HYSTERESIS: f64 = 1.3;
/** How far a part may lie from where its node's parts, moved together, would have it, and they be one again, m. */
pub const TOGETHER: f64 = FINEST / 4.0;

/** How particles go, as one (World::going). */
pub(crate) struct Going {
    pub middle: V3,
    pub vel: V3,
    pub turning: V3,
    pub inertia: Mat,
}

impl World {
    pub(crate) fn node(&mut self, piece: Arc<dyn Piece>, matter: Matter, parent: u32, path: u64) -> u32 {
        let node = Node { piece, matter, children: None, particle: None, pinned: false, parent, path };
        match self.free_nodes.pop() {
            Some(i) => {
                self.nodes[i as usize] = node;
                i
            }
            None => {
                self.nodes.push(node);
                (self.nodes.len() - 1) as u32
            }
        }
    }

    /** The particle of node `n`, at `pos`, turned as `turn`: its piece's matter, as large as its piece says, asleep. */
    pub(crate) fn birth(&mut self, n: u32, pos: Pos, turn: Quat) {
        let matter = self.nodes[n as usize].matter;
        if matter.mass <= 0.0 {
            return;
        }
        let half = self.nodes[n as usize].piece.sides().map(|s| (s / 2.0) as f32);
        // A shade of its material, by where it was generated.
        let born = fixed(matter.centre);
        let mut particle = Particle {
            pos,
            vel: [0.0; 3],
            turn,
            spin: [0.0; 3],
            half,
            round: 0.0,
            mass: matter.mass as f32,
            material: matter.material,
            heat: 0,
            level: 0,
            shade: mix(born.iter().fold(0, |h, &x| mix(h ^ x as u64))) as u8,
            awake: false,
            woken: false,
            calm: 0.0,
            anchor: (pos, turn),
            node: n,
            bonds: Vec::new(),
        };
        particle.level = class(particle.reach());
        let p = self.add(particle);
        self.nodes[n as usize].particle = Some(p);
        self.rest(p);
    }

    /**
     * Splits node `n` into its parts, each where the generator says, in
     * the frame its particle lies in. What it was bonded with, its parts
     * that touch that are: the nearest, if none. Moving, its parts go on
     * as it went, bonded as they hold, turning about their centre of mass:
     * with its momentum and its angular momentum, and its energy too
     * where their inertias add up to its own. Its heat is theirs, each as
     * warm; and of ash, they are ash.
     */
    pub(crate) fn split(&mut self, n: u32) {
        let centre = self.nodes[n as usize].matter.centre;
        // A node with no particle has no matter, or it was taken away: its parts are where it would be.
        let (mut pos, mut turn, mut held, mut went, mut heat) = (fixed(centre), UNTURNED, Vec::new(), None, 0);
        if let Some(p) = self.nodes[n as usize].particle {
            let particle = self.particle(p);
            (pos, turn, held, heat) = (particle.pos, particle.turn, self.bonded(p), particle.heat);
            went = particle.awake.then(|| self.going(&[p]));
            self.remove(p);
        }
        let (parts, path) = (self.nodes[n as usize].piece.split(), self.nodes[n as usize].path);
        let mut children = Vec::with_capacity(parts.len());
        let ash = self.nodes[n as usize].matter.material == Material::Ash;
        for (i, (part, mut matter)) in weighed(&self.nodes[n as usize].matter, parts).into_iter().enumerate() {
            if ash {
                matter.material = Material::Ash;
            }
            let child = self.node(part, matter, n, mix(path ^ (i as u64 + 1)));
            self.birth(child, placed(pos, turn, [0, 1, 2].map(|k| matter.centre[k] - centre[k])), turn);
            children.push(child);
        }
        let born: Vec<u32> = children.iter().filter_map(|&c| self.nodes[c as usize].particle).collect();
        self.nodes[n as usize].children = Some(children);
        self.share(heat, &born);
        for q in held {
            let touching: Vec<u32> = born.iter().copied().filter(|&p| self.touching(p, q)).collect();
            let far = |p: &u32| length(delta(self.particle(*p).pos, self.particle(q).pos));
            let nearest = born.iter().copied().min_by(|a, b| far(a).total_cmp(&far(b)));
            for p in if touching.is_empty() { nearest.into_iter().collect() } else { touching } {
                self.bond(p, q);
            }
        }
        let Some(went) = went.filter(|_| !born.is_empty()) else { return };
        born.iter().for_each(|&p| self.rouse(p));
        // As fast, and turning so as to have its angular momentum: as fast as it turned, where their inertias add up to its own.
        let parts = self.going(&born);
        let (spin, first) = (apply(&inverted(&parts.inertia), went.turning), self.particle(born[0]).pos);
        for p in born {
            let particle = self.particle_mut(p);
            let arm = sub(delta(particle.pos, first), parts.middle);
            (particle.vel, particle.spin) = (add(went.vel, cross(spin, arm), 1.0), spin);
        }
    }

    /** Shares `heat` among `parts`, by what a kelvin is to each: as warm, to the unit, what is left over to the first. */
    fn share(&mut self, heat: i64, parts: &[u32]) {
        if heat == 0 || parts.is_empty() {
            return;
        }
        let all: f64 = parts.iter().map(|&p| self.capacity(p)).sum();
        let mut left = heat;
        for &p in parts {
            let part = (heat as f64 * self.capacity(p) / all) as i64;
            (self.particle_mut(p).heat, left) = (part, left - part);
        }
        self.particle_mut(parts[0]).heat += left;
        self.hot.extend(parts);
    }

    /**
     * How `parts` go, as one: from the first of them to their centre of
     * mass, and how fast it goes; their angular
     * momentum about it, and their inertia, along the world's axes. What
     * splitting and merging keep.
     */
    pub(crate) fn going(&self, parts: &[u32]) -> Going {
        let from = |p: u32| delta(self.particle(p).pos, self.particle(parts[0]).pos);
        let (mut mass, mut middle, mut vel) = (0.0, [0.0; 3], [0.0; 3]);
        for &p in parts {
            let particle = self.particle(p);
            (mass, middle, vel) = (mass + particle.mass, add(middle, from(p), particle.mass), add(vel, particle.vel, particle.mass));
        }
        let (middle, vel) = (middle.map(|m| m / mass), vel.map(|v| v / mass));
        let (mut turning, mut inertia) = ([0.0; 3], [[0.0; 3]; 3]);
        for &p in parts {
            let particle = self.particle(p);
            let (own, arm) = (about(&matrix(particle.turn), &self.inertia(p)), sub(from(p), middle));
            turning = add(add(turning, apply(&own, particle.spin), 1.0), cross(arm, sub(particle.vel, vel)), particle.mass);
            let far = particle.mass * dot(arm, arm);
            inertia = std::array::from_fn(|a| {
                std::array::from_fn(|b| inertia[a][b] + own[a][b] + if a == b { far } else { 0.0 } - particle.mass * arm[a] * arm[b])
            });
        }
        Going { middle, vel, turning, inertia }
    }

    /**
     * Merges node `n`'s parts into its one particle: if they lie together,
     * all as its first part's frame has them (World::together). It lies
     * where that frame has it: split again, its first part is where it
     * was, to the bit, and so is all of matter that never moved. What its
     * parts were bonded with, it is. Moving, it goes on with their
     * momentum, and their angular momentum about their centre of mass.
     * It holds their heat, and is ash if they all are.
     * Whether it merged.
     */
    fn merge(&mut self, n: u32) -> bool {
        let children = self.nodes[n as usize].children.clone().expect("children");
        let parts: Vec<u32> = children.iter().filter_map(|&c| self.nodes[c as usize].particle).collect();
        if !parts.iter().all(|&p| self.together(parts[0], p)) {
            return false;
        }
        let centre = self.nodes[n as usize].matter.centre;
        let lies = parts.first().map(|&p| {
            let (first, born) = (self.particle(p), self.nodes[self.particle(p).node as usize].matter.centre);
            (placed(first.pos, first.turn, [0, 1, 2].map(|k| centre[k] - born[k])), first.turn)
        });
        let went = parts.first().filter(|&&p| self.particle(p).awake).map(|_| self.going(&parts));
        let heat: i64 = parts.iter().map(|&p| self.particle(p).heat).sum();
        if !parts.is_empty() && parts.iter().all(|&p| self.particle(p).material == Material::Ash) {
            self.nodes[n as usize].matter.material = Material::Ash;
        }
        let mut held: Vec<u32> = parts.iter().flat_map(|&p| self.bonded(p)).filter(|q| !parts.contains(q)).collect();
        held.sort_unstable();
        held.dedup();
        for c in children {
            if let Some(p) = self.nodes[c as usize].particle {
                self.remove(p);
            }
            self.free_nodes.push(c);
        }
        self.nodes[n as usize].children = None;
        let (pos, turn) = lies.unwrap_or((fixed(centre), UNTURNED));
        self.birth(n, pos, turn);
        if let Some(p) = self.nodes[n as usize].particle {
            self.share(heat, &[p]);
            for q in held {
                self.bond(p, q);
            }
            if let Some(went) = went {
                self.rouse(p);
                let spin = apply(&inverted(&self.going(&[p]).inertia), went.turning);
                (self.particle_mut(p).vel, self.particle_mut(p).spin) = (went.vel, spin);
            }
        }
        true
    }

    /** How near node `n` may be before it is split. */
    fn reach(&self, n: u32) -> f64 {
        let piece = &self.nodes[n as usize].piece;
        piece.bounds().size() * if piece.hidden() { THROUGH } else { DETAIL }
    }

    /** How far `eye` is from node `n`'s matter: from its bounds as generated, seen from the frame `p` of it lies in. */
    fn distance(&self, n: u32, p: Option<u32>, eye: [f64; 3]) -> f64 {
        let bounds = self.nodes[n as usize].piece.bounds();
        let Some(p) = p else { return bounds.distance(eye) };
        // The eye, in that frame: where it would be, had the matter not moved.
        let (particle, born) = (self.particle(p), self.nodes[self.particle(p).node as usize].matter.centre);
        let from = [0, 1, 2].map(|k| eye[k] - particle.pos[k] as f64 / UNIT);
        let m = matrix(particle.turn);
        bounds.distance([0, 1, 2].map(|i| born[i] + (0..3).map(|k| f64::from(m[k][i]) * from[k]).sum::<f64>()))
    }

    /** Whether node `n`, not split, is to be: near enough. What was taken away is not split anew. */
    fn wants_split(&self, n: u32, eye: [f64; 3]) -> bool {
        let node = &self.nodes[n as usize];
        node.piece.divisible() && !node.pinned && self.distance(n, node.particle, eye) < self.reach(n)
    }

    /** Whether node `n`, split, is to be merged: far enough, its parts not split, all awake or all asleep, and nothing broken under it. */
    fn wants_merge(&self, n: u32, eye: [f64; 3]) -> bool {
        let node = &self.nodes[n as usize];
        let children = node.children.as_ref().expect("children");
        let mut parts = children.iter().filter_map(|&c| self.nodes[c as usize].particle);
        let awake = parts.clone().filter(|&p| self.particle(p).awake).count();
        !node.pinned
            && children.iter().all(|&c| self.nodes[c as usize].children.is_none())
            && (awake == 0 || awake == parts.clone().count())
            && self.distance(n, parts.next(), eye) > self.reach(n) * HYSTERESIS
    }

    /** Splits and merges nodes for an eye at `eye` (metres), at most `budget` of them: how many. */
    pub fn refine(&mut self, eye: [f64; 3], budget: usize) -> usize {
        let mut done = 0;
        let mut stack = vec![0u32];
        while let Some(n) = stack.pop() {
            match &self.nodes[n as usize].children {
                None => {
                    if done < budget && self.wants_split(n, eye) {
                        self.split(n);
                        done += 1;
                        stack.push(n);
                    }
                }
                Some(children) => {
                    let children = children.clone();
                    if done < budget && self.wants_merge(n, eye) && self.merge(n) {
                        done += 1;
                    } else {
                        stack.extend(children);
                    }
                }
            }
        }
        done
    }

    /** Pins `n` and the nodes above it: kept split. */
    pub(crate) fn pin(&mut self, mut n: u32) {
        while n != NONE && !self.nodes[n as usize].pinned {
            self.nodes[n as usize].pinned = true;
            n = self.nodes[n as usize].parent;
        }
    }
}

/**
 * `parts` of `whole`, weighed: their masses and volumes as they are to
 * each other, adding up to its own; evenly, if they say nothing. Where
 * each is is as it says: only near enough where `whole` is.
 * Each one's inertia is as it says, for how heavy it is weighed: it adds
 * up to the whole's where the generator's does (README.md).
 */
pub fn weighed(whole: &Matter, parts: Vec<Arc<dyn Piece>>) -> Vec<(Arc<dyn Piece>, Matter)> {
    let matters: Vec<Matter> = parts.iter().map(|p| p.matter()).collect();
    let n = parts.len() as f64;
    let (mass, volume) = (matters.iter().map(|m| m.mass).sum::<f64>(), matters.iter().map(|m| m.volume).sum::<f64>());
    let share = |own: f64, all: f64, of: f64| if all > 0.0 { of * own / all } else { of / n };
    let out = matters.into_iter().map(|m| {
        let heavy = share(m.mass, mass, whole.mass);
        let inertia = m.inertia.map(|row| row.map(|i| if m.mass > 0.0 { i * heavy / m.mass } else { 0.0 }));
        Matter { mass: heavy, volume: share(m.volume, volume, whole.volume), inertia, ..m }
    });
    parts.into_iter().zip(out).collect()
}
