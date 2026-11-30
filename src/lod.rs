//! The tree of matter: the world's particles are a cut through it, fine
//! near the eye and coarse far away. A node is a piece of matter
//! (generator.rs): nearer than DETAIL times its size it is split into the
//! pieces it says, each a node with a particle; far enough, merged back.
//! Its parts are weighed so their masses and volumes add up to its own:
//! what generators estimate is kept exactly. That is the eye's cut, of
//! what is asleep. What moves is cut by need: woken as coarse as it holds
//! together (World::gathered), split where its parts would do other than
//! it does (World::rend), and made one again where they keep to each
//! other (World::knit). Split and merged in motion, matter goes on as it
//! went (World::going).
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
use crate::heat::{ASH, GRAM};
use crate::noise::mix;
use crate::sim::DROWSE;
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
/**
 * As far, of what moves or is about to: one particle for its parts lies
 * where its first part has it, and what it then meets pushes it out at
 * once, however fast that is; asleep, nothing does.
 */
const EXACTLY: f64 = 0.001;

/** How particles go, as one (World::going). */
pub(crate) struct Going {
    pub middle: V3,
    pub vel: V3,
    pub turning: V3,
    pub inertia: Mat,
}

impl World {
    pub(crate) fn node(&mut self, piece: Arc<dyn Piece>, matter: Matter, parent: u32, path: u64) -> u32 {
        let half = piece.sides().map(|s| (s / 2.0) as f32);
        let off = piece.middle().map_or([0.0; 3], |m| [0, 1, 2].map(|i| (m[i] - matter.centre[i]) as f32));
        let bounds = piece.bounds();
        let (span, mid) = (bounds.sides().map(|s| (s / 2.0) as f32), [0, 1, 2].map(|i| (bounds.centre()[i] - matter.centre[i]) as f32));
        let node = Node { piece, matter, half, off, span, mid, children: None, particle: None, pinned: false, parent, path };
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
        let (half, off) = (self.nodes[n as usize].half, self.nodes[n as usize].off);
        // A shade of its material, by where it was generated.
        let born = fixed(matter.centre);
        let particle = Particle {
            pos,
            vel: [0.0; 3],
            turn,
            spin: [0.0; 3],
            half,
            off,
            round: 0.0,
            mass: matter.mass as f32,
            material: matter.material,
            heat: 0,
            alight: 0,
            burnt: 0,
            fire: [0.0; 3],
            level: 0,
            shade: mix(born.iter().fold(0, |h, &x| mix(h ^ x as u64))) as u8,
            awake: false,
            woken: false,
            calm: 0.0,
            anchor: (pos, turn),
            asked: f64::NEG_INFINITY,
            node: n,
            bonds: Vec::new(),
        };
        let p = self.add(particle);
        self.particle_mut(p).level = class(self.far(p));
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
     * warm; and what of it is alight and burnt out, theirs by how near
     * they are to the middle of it (`kindled`).
     */
    pub(crate) fn split(&mut self, n: u32) {
        let centre = self.nodes[n as usize].matter.centre;
        // A node with no particle has no matter, or it was taken away: its parts are where it would be.
        let (mut pos, mut turn, mut held, mut went, mut heat, mut fire) = (fixed(centre), UNTURNED, Vec::new(), None, 0, (0, 0, [0.0; 3]));
        if let Some(p) = self.nodes[n as usize].particle {
            let particle = self.particle(p);
            (pos, turn, held, heat, fire) =
                (particle.pos, particle.turn, self.bonded(p), particle.heat, (particle.alight, particle.burnt, particle.fire));
            went = particle.awake.then(|| (self.going(&[p]), particle.calm));
            self.remove(p);
        }
        let (parts, path) = (self.nodes[n as usize].piece.split(), self.nodes[n as usize].path);
        let mut children = Vec::with_capacity(parts.len());
        // Weighed as they were unburnt: the whole with what of it went up in smoke.
        let whole = self.nodes[n as usize].matter;
        let unburnt = Matter { mass: whole.mass + (1.0 - ASH) * fire.1 as f64 / GRAM, ..whole };
        let mut parts = weighed(&unburnt, parts);
        let passed = kindled(&whole, &mut parts, fire);
        for (i, ((part, matter), (alight, burnt, fire))) in parts.into_iter().zip(passed).enumerate() {
            let child = self.node(part, matter, n, mix(path ^ (i as u64 + 1)));
            self.birth(child, placed(pos, turn, [0, 1, 2].map(|k| matter.centre[k] - centre[k])), turn);
            if let Some(p) = self.nodes[child as usize].particle.filter(|_| alight + burnt > 0) {
                let particle = self.particle_mut(p);
                (particle.alight, particle.burnt, particle.fire) = (alight, burnt, fire);
                self.hot.push(p);
            }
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
        let Some((went, calm)) = went.filter(|_| !born.is_empty()) else { return };
        // As still as it was: cut anew, matter has not moved.
        for &p in &born {
            self.rouse(p);
            self.particle_mut(p).calm = calm;
        }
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
     * It holds their heat, and what of them is alight and burnt out, the
     * middle of it where theirs is; and is ash if they all are.
     * Whether it merged.
     */
    fn merge(&mut self, n: u32, near: f64) -> bool {
        if !self.mergeable(n, near) {
            return false;
        }
        let children = self.nodes[n as usize].children.clone().expect("children");
        let parts: Vec<u32> = children.iter().filter_map(|&c| self.nodes[c as usize].particle).collect();
        let centre = self.nodes[n as usize].matter.centre;
        let lies = parts.first().map(|&p| {
            let (first, born) = (self.particle(p), self.nodes[self.particle(p).node as usize].matter.centre);
            (placed(first.pos, first.turn, [0, 1, 2].map(|k| centre[k] - born[k])), first.turn)
        });
        let went = parts.first().filter(|&&p| self.particle(p).awake).map(|_| self.going(&parts));
        let heat: i64 = parts.iter().map(|&p| self.particle(p).heat).sum();
        let asked = parts.iter().map(|&p| self.particle(p).asked).fold(f64::NEG_INFINITY, f64::max);
        // As still as the least still of them.
        let calm = parts.iter().map(|&p| self.particle(p).calm).fold(f32::MAX, f32::min);
        // What has passed of each, and where the middle of it is, from the whole's centre of mass.
        let passed = parts.iter().map(|&p| {
            let (particle, born) = (self.particle(p), self.nodes[self.particle(p).node as usize].matter.centre);
            (particle.alight, particle.burnt, [0, 1, 2].map(|k| (born[k] - centre[k]) as f32 + particle.fire[k]))
        });
        let passed: Vec<(i64, i64, V3)> = passed.collect();
        let (alight, burnt) = (passed.iter().map(|p| p.0).sum::<i64>(), passed.iter().map(|p| p.1).sum::<i64>());
        let fire =
            passed.iter().fold([0.0; 3], |sum, &(a, b, at)| add(sum, at, (a + b) as f32)).map(|c| c / ((alight + burnt) as f32).max(1.0));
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
            let particle = self.particle_mut(p);
            (particle.asked, particle.alight, particle.burnt, particle.fire) = (asked, alight, burnt, fire);
            if alight > 0 {
                self.hot.push(p);
            }
            self.share(heat, &[p]);
            for q in held {
                self.bond(p, q);
            }
            if let Some(went) = went {
                self.rouse(p);
                let spin = apply(&inverted(&self.going(&[p]).inertia), went.turning);
                let particle = self.particle_mut(p);
                (particle.vel, particle.spin, particle.calm) = (went.vel, spin, calm);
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

    /** Whether node `n`, not split, is to be: near enough, and asleep. What was taken away is not split anew; what moves is split by need. */
    fn wants_split(&self, n: u32, eye: [f64; 3]) -> bool {
        let node = &self.nodes[n as usize];
        let asleep = node.particle.is_none_or(|p| !self.particle(p).awake);
        node.piece.divisible() && !node.pinned && asleep && self.distance(n, node.particle, eye) < self.reach(n)
    }

    /**
     * Whether node `n`'s parts may be one particle again: none of them
     * split, nothing broken under it, all awake or all asleep, none asked
     * to be finer within DROWSE, and all lying together, within `near` of
     * where its first part's frame has them (World::apart), and going on so
     * (World::keeps).
     */
    fn mergeable(&self, n: u32, near: f64) -> bool {
        let node = &self.nodes[n as usize];
        let Some(children) = &node.children else { return false };
        if node.pinned || children.iter().any(|&c| self.nodes[c as usize].children.is_some()) {
            return false;
        }
        let parts: Vec<u32> = children.iter().filter_map(|&c| self.nodes[c as usize].particle).collect();
        let awake = parts.iter().filter(|&&p| self.particle(p).awake).count();
        (awake == 0 || awake == parts.len())
            && parts.iter().all(|&p| {
                self.particle(p).asked + f64::from(DROWSE) <= self.now && self.apart(parts[0], p) < near && self.keeps(parts[0], p)
            })
    }

    /**
     * Whether `q` keeps to `p`, moving: going as `p`'s frame carries it,
     * and turning as it does, so nearly that it would not leave where
     * that frame has it, by TOGETHER, within DROWSE.
     */
    fn keeps(&self, p: u32, q: u32) -> bool {
        let (a, b) = (self.particle(p), self.particle(q));
        let carried = add(a.vel, cross(a.spin, delta(b.pos, a.pos)), 1.0);
        f64::from(length(sub(b.vel, carried)) + length(sub(b.spin, a.spin)) * length(b.half)) * f64::from(DROWSE) < TOGETHER
    }

    /**
     * Whether node `n`'s particle would stand for its parts, moving: they
     * are one piece of matter, each holding to another of them as
     * generated; and its box takes as much room as theirs together, so
     * none reaches where it does not. A tree whole is not its trunk and
     * its crown: mostly empty, its box is as large as its matter.
     */
    fn fits(&self, n: u32) -> bool {
        let node = &self.nodes[n as usize];
        let room = |n: u32| self.nodes[n as usize].half.iter().product::<f32>();
        let parts: Vec<u32> = node.children.iter().flatten().copied().filter(|&c| self.nodes[c as usize].matter.mass > 0.0).collect();
        // One part alone is no coarser as its whole.
        if parts.len() < 2 || parts.iter().map(|&c| room(c)).sum::<f32>() > room(n) * 1.01 {
            return false;
        }
        // Those the first holds to, and those they hold to: all.
        let mut held = vec![false; parts.len()];
        let mut stack = vec![0];
        while let Some(i) = stack.pop().filter(|&i| i < parts.len()) {
            if !std::mem::replace(&mut held[i], true) {
                stack.extend((0..parts.len()).filter(|&j| !held[j] && self.holds(parts[i], parts[j]) == [true; 2]));
            }
        }
        held.iter().all(|&h| h)
    }

    /** Whether node `n`, split, is to be merged: far enough, and its parts asleep. */
    fn wants_merge(&self, n: u32, eye: [f64; 3]) -> bool {
        let children = self.nodes[n as usize].children.as_ref().expect("children");
        let mut parts = children.iter().filter_map(|&c| self.nodes[c as usize].particle);
        parts.clone().all(|p| !self.particle(p).awake) && self.distance(n, parts.next(), eye) > self.reach(n) * HYSTERESIS
    }

    /**
     * Makes node `n` one particle, its parts first, if they would be one
     * (World::fits) and may (World::mergeable): whether it is one.
     * `stuck`: those found not to be, not to be asked again.
     */
    fn gather(&mut self, n: u32, stuck: &mut std::collections::HashSet<u32>) -> bool {
        let Some(children) = self.nodes[n as usize].children.clone() else { return true };
        if stuck.contains(&n) {
            return false;
        }
        let one =
            !self.nodes[n as usize].pinned && self.fits(n) && children.iter().all(|&c| self.gather(c, stuck)) && self.merge(n, EXACTLY);
        if !one {
            stuck.insert(n);
        }
        one
    }

    /** The node over `n`, or `n`, that is one particle now: the highest that could be made one. */
    pub(crate) fn gathered(&mut self, mut n: u32, stuck: &mut std::collections::HashSet<u32>) -> u32 {
        loop {
            let parent = self.nodes[n as usize].parent;
            if parent == NONE || !self.gather(parent, stuck) {
                return n;
            }
            n = parent;
        }
    }

    /**
     * Makes one particle again of awake parts that keep to each other:
     * each node whose parts, awake, would be one and may, and would not
     * be asked to be finer by what it meets (World::asked_finer; then
     * its parts are, now). Matter in motion is as coarse as it holds
     * together, wherever the eye is. `dt`: how long a step is.
     */
    pub(crate) fn knit(&mut self, dt: f32) {
        let parent = |world: &World, p: u32| world.nodes.get(world.particle(p).node as usize).map(|n| n.parent);
        let mut nodes: Vec<u32> = self.awake.iter().filter_map(|&p| parent(self, p)).collect();
        nodes.sort_unstable();
        nodes.dedup();
        while let Some(n) = nodes.pop() {
            if n == NONE || !self.mergeable(n, EXACTLY) || !self.fits(n) {
                continue;
            }
            if self.asked_finer(n, dt) {
                for c in self.nodes[n as usize].children.clone().expect("parts") {
                    if let Some(p) = self.nodes[c as usize].particle {
                        self.particle_mut(p).asked = self.now;
                    }
                }
            } else if self.merge(n, EXACTLY) {
                nodes.push(self.nodes[n as usize].parent);
            }
        }
    }

    /**
     * Splits node `n` where it is within `r` of `at`, and its parts so,
     * while `finer` says of each that it is to be finer. Those born are
     * asked to be as fine, now.
     */
    pub(crate) fn rend(&mut self, n: u32, at: Pos, r: f32, finer: impl Fn(&World, u32) -> bool) {
        let mut stack = vec![n];
        while let Some(n) = stack.pop() {
            let Some(p) = self.nodes[n as usize].particle else { continue };
            if self.particle(p).out(at) > r || !self.nodes[n as usize].piece.divisible() || !finer(self, p) {
                continue;
            }
            self.split(n);
            for c in self.nodes[n as usize].children.clone().expect("split") {
                if let Some(p) = self.nodes[c as usize].particle {
                    self.particle_mut(p).asked = self.now;
                }
                stack.push(c);
            }
        }
    }

    /**
     * Whether `p`'s box is mostly empty, less than half full of its
     * matter, and it has parts to say where that is: met, it is met
     * where its matter may not be.
     */
    pub(crate) fn loose(&self, p: u32) -> bool {
        let particle = self.particle(p);
        self.nodes
            .get(particle.node as usize)
            .is_some_and(|n| n.piece.divisible() && n.matter.volume < 4.0 * particle.half.iter().map(|&h| f64::from(h)).product::<f64>())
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
                    if done < budget && self.wants_merge(n, eye) && self.merge(n, TOGETHER) {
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
 * What has passed of `whole`, among its `parts` as they weighed unburnt:
 * so much alight, so much burnt out, the middle of it so far from its
 * centre of mass. To each that burns by how near it is: as much of each
 * as much as it is towards there, so that all of it is shared, and its
 * middle is where it was (as nearly as the parts allow: none holds more
 * than it is). Of that, what burnt out to the nearest first, and what is
 * alight around it. Each part then weighs less by its own smoke, and is
 * ash if all of it burnt out. What each holds: alight, burnt out, and
 * where the middle of that is, from its own centre: towards the whole's,
 * as far as it is yet unburnt.
 */
fn kindled(whole: &Matter, parts: &mut [(Arc<dyn Piece>, Matter)], (alight, burnt, fire): (i64, i64, V3)) -> Vec<(i64, i64, V3)> {
    let mut passed = vec![(0, 0, [0.0; 3]); parts.len()];
    let burns: Vec<usize> = (0..parts.len()).filter(|&i| parts[i].1.mass > 0.0 && parts[i].1.material.props().burns > 0.0).collect();
    if alight + burnt == 0 || burns.is_empty() {
        return passed;
    }
    let from = |m: &Matter| -> [f64; 3] { std::array::from_fn(|k| m.centre[k] - whole.centre[k]) };
    let all: Vec<f64> = burns.iter().map(|&i| (parts[i].1.mass * GRAM).round()).collect();
    let (fuel, total) = (all.iter().sum::<f64>(), (alight + burnt) as f64);
    // How far each is towards the middle of what passed, from the middle of what burns; and how far that is.
    let middle: [f64; 3] = std::array::from_fn(|k| burns.iter().zip(&all).map(|(&i, a)| a * from(&parts[i].1)[k]).sum::<f64>() / fuel);
    let towards: [f64; 3] = std::array::from_fn(|k| f64::from(fire[k]) - middle[k]);
    let far = towards.iter().map(|t| t * t).sum::<f64>().sqrt();
    let along: Vec<f64> =
        burns.iter().map(|&i| (0..3).map(|k| (from(&parts[i].1)[k] - middle[k]) * towards[k] / far.max(1e-9)).sum()).collect();
    // As much of each as `level` and, tilted so, `tilt` times how far it is along: all of what passed, by `level`.
    let share =
        |tilt: f64, level: f64| -> Vec<f64> { all.iter().zip(&along).map(|(a, s)| a * (level + tilt * s).clamp(0.0, 1.0)).collect() };
    let level = |tilt: f64| {
        let reach = along.iter().fold(0.0f64, |m, s| m.max(s.abs())) * tilt;
        let (mut low, mut high) = (-reach, 1.0 + reach);
        for _ in 0..50 {
            let mid = (low + high) / 2.0;
            if share(tilt, mid).iter().sum::<f64>() < total { low = mid } else { high = mid }
        }
        (low + high) / 2.0
    };
    // Tilted as far as puts the middle of it where it was.
    let moment = |tilt: f64| share(tilt, level(tilt)).iter().zip(&along).map(|(p, s)| p * s).sum::<f64>();
    let (mut low, mut high) = (0.0, 1e4);
    for _ in 0..50 {
        let mid = (low + high) / 2.0;
        if moment(mid) < total * far { low = mid } else { high = mid }
    }
    let shares = share(low, level(low));
    // In whole grams: what rounding left to those with room for it, the nearest first.
    let mut took: Vec<i64> = shares.iter().zip(&all).map(|(s, a)| (s.floor() as i64).min(*a as i64)).collect();
    let to = |m: &Matter| -> V3 { std::array::from_fn(|k| fire[k] - from(m)[k] as f32) };
    let mut nearest: Vec<usize> = (0..burns.len()).collect();
    nearest.sort_by(|&a, &b| length(to(&parts[burns[a]].1)).total_cmp(&length(to(&parts[burns[b]].1))));
    let mut left = alight + burnt - took.iter().sum::<i64>();
    for (k, &j) in nearest.iter().enumerate() {
        let more = if k + 1 == nearest.len() { left } else { left.min(all[j] as i64 - took[j]) };
        (took[j], left) = (took[j] + more, left - more);
    }
    let mut out = burnt;
    for j in nearest {
        let (matter, all) = (&mut parts[burns[j]].1, all[j] as i64);
        let gone = took[j].min(out);
        out -= gone;
        let (to, heavy) = (to(matter), (matter.mass - (1.0 - ASH) * gone as f64 / GRAM).max(matter.mass * 1e-6));
        let within =
            (matter.volume.cbrt() as f32 / 2.0 / length(to).max(1e-6)).min(1.0) * (1.0 - took[j] as f32 / all.max(1) as f32).max(0.0);
        passed[burns[j]] = (took[j] - gone, gone, to.map(|c| c * within));
        (matter.inertia, matter.mass) = (matter.inertia.map(|row| row.map(|x| x * heavy / matter.mass)), heavy);
        if gone >= all {
            matter.material = Material::Ash;
        }
    }
    passed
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
