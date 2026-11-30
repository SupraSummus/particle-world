//! The tree of matter: the world's particles are a cut through it, fine
//! near the eye and coarse far away. A node is a piece of matter
//! (generator.rs): nearer than DETAIL times its size it is split into the
//! pieces it says, each a node with a particle; far enough, merged back.
//! Its parts are weighed so their masses and volumes add up to its own:
//! what generators estimate is kept exactly.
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
use crate::turn::{Quat, UNTURNED, length, matrix};
use crate::{FINEST, NONE, Node, Particle, Pos, UNIT, World, class, delta, fixed, placed};

/** How near a piece may be, in sizes of it, before it is split. */
pub const DETAIL: f64 = 32.0;
/** As near, for a piece out of sight inside matter: only kept from showing through. */
const THROUGH: f64 = 2.0;
/** How much farther than it was split at a node is merged. */
const HYSTERESIS: f64 = 1.3;
/** How far a part may lie from where its node's parts, moved together, would have it, and they be one again, m. */
pub const TOGETHER: f64 = FINEST / 4.0;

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
     * that touch that are: the nearest, if none.
     */
    pub(crate) fn split(&mut self, n: u32) {
        let centre = self.nodes[n as usize].matter.centre;
        // A node with no particle has no matter, or it was taken away: its parts are where it would be.
        let (mut pos, mut turn, mut held) = (fixed(centre), UNTURNED, Vec::new());
        if let Some(p) = self.nodes[n as usize].particle {
            (pos, turn, held) = (self.particle(p).pos, self.particle(p).turn, self.bonded(p));
            self.remove(p);
        }
        let (parts, path) = (self.nodes[n as usize].piece.split(), self.nodes[n as usize].path);
        let mut children = Vec::with_capacity(parts.len());
        for (i, (part, matter)) in weighed(&self.nodes[n as usize].matter, parts).into_iter().enumerate() {
            let child = self.node(part, matter, n, mix(path ^ (i as u64 + 1)));
            self.birth(child, placed(pos, turn, [0, 1, 2].map(|k| matter.centre[k] - centre[k])), turn);
            children.push(child);
        }
        let born: Vec<u32> = children.iter().filter_map(|&c| self.nodes[c as usize].particle).collect();
        self.nodes[n as usize].children = Some(children);
        for q in held {
            let touching: Vec<u32> = born.iter().copied().filter(|&p| self.touching(p, q)).collect();
            let far = |p: &u32| length(delta(self.particle(*p).pos, self.particle(q).pos));
            let nearest = born.iter().copied().min_by(|a, b| far(a).total_cmp(&far(b)));
            for p in if touching.is_empty() { nearest.into_iter().collect() } else { touching } {
                self.bond(p, q);
            }
        }
    }

    /**
     * Merges node `n`'s parts into its one particle: if they lie together,
     * all as its first part's frame has them (World::together). It lies
     * where that frame has it: split again, its first part is where it
     * was, to the bit, and so is all of matter that never moved. What its
     * parts were bonded with, it is. Whether it merged.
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
            for q in held {
                self.bond(p, q);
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

    /** Whether node `n`, not split, is to be: near enough, and at rest. What was taken away is not split anew. */
    fn wants_split(&self, n: u32, eye: [f64; 3]) -> bool {
        let node = &self.nodes[n as usize];
        let still = node.particle.is_none_or(|p| !self.particle(p).awake);
        node.piece.divisible() && still && !node.pinned && self.distance(n, node.particle, eye) < self.reach(n)
    }

    /** Whether node `n`, split, is to be merged: far enough, its parts not split, none moving, and nothing broken under it. */
    fn wants_merge(&self, n: u32, eye: [f64; 3]) -> bool {
        let node = &self.nodes[n as usize];
        let children = node.children.as_ref().expect("children");
        let mut parts = children.iter().filter_map(|&c| self.nodes[c as usize].particle);
        !node.pinned
            && children.iter().all(|&c| self.nodes[c as usize].children.is_none())
            && parts.clone().all(|p| !self.particle(p).awake)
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
 */
pub fn weighed(whole: &Matter, parts: Vec<Arc<dyn Piece>>) -> Vec<(Arc<dyn Piece>, Matter)> {
    let matters: Vec<Matter> = parts.iter().map(|p| p.matter()).collect();
    let n = parts.len() as f64;
    let (mass, volume) = (matters.iter().map(|m| m.mass).sum::<f64>(), matters.iter().map(|m| m.volume).sum::<f64>());
    let share = |own: f64, all: f64, of: f64| if all > 0.0 { of * own / all } else { of / n };
    let out =
        matters.into_iter().map(|m| Matter { mass: share(m.mass, mass, whole.mass), volume: share(m.volume, volume, whole.volume), ..m });
    parts.into_iter().zip(out).collect()
}
