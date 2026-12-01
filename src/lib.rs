//! Particles, an experiment (README.md): a world of particles
//! alone, no voxels. Each particle a portion of matter, a rigid frame: its
//! place in fixed point, and how it is turned (turn.rs); bonds between
//! them, that hold them as they were to each other, and break; one solver
//! (XPBD).
//! The world is one tree of matter: its root one particle as heavy as the
//! world, split near the eye into the pieces its generator says, merged
//! far from it (lod.rs, generator.rs); what one sees is main.rs's. Matter
//! rests asleep, where its node's frame has it, till woken (sim.rs).
//! Each particle holds heat, passed to those it touches (heat.rs).

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::Arc;

pub mod buildings;
pub mod forest;
pub mod generator;
pub mod ground;
mod heat;
mod lod;
pub mod noise;
mod sim;
pub use sim::REACH;
#[cfg(test)]
mod tests;
pub mod thing;
pub mod turn;
pub mod valley;

use generator::{Matter, Piece};
use turn::{Quat, UNTURNED, V3, back, length, matrix};

/** Fixed point: units in a metre. A world's places are exact, and as fine everywhere. */
pub const UNIT: f64 = (1u64 << 24) as f64;

/** A place in the world, in UNITs. */
pub type Pos = [i64; 3];

pub fn fixed(m: [f64; 3]) -> Pos {
    m.map(|m| (m * UNIT).round() as i64)
}

pub fn metres(p: Pos) -> [f64; 3] {
    p.map(|p| p as f64 / UNIT)
}

/** `a - b`, in metres: what the physics sees, always small between neighbours. */
pub fn delta(a: Pos, b: Pos) -> [f32; 3] {
    [0, 1, 2].map(|i| ((a[i] - b[i]) as f64 / UNIT) as f32)
}

/** How far a point `d` from a box's centre, the box `half` wide, is outside it, m: 0 within. */
pub fn outside(d: [f32; 3], half: [f32; 3]) -> f32 {
    let out = [0, 1, 2].map(|i| (d[i].abs() - half[i]).max(0.0));
    (out[0] * out[0] + out[1] * out[1] + out[2] * out[2]).sqrt()
}

/** `p` moved by `d` metres. */
pub fn moved(p: Pos, d: [f32; 3]) -> Pos {
    [0, 1, 2].map(|i| p[i] + (d[i] as f64 * UNIT).round() as i64)
}

/** `by` metres off `pos`, in the frame of one there turned as `turn`: where that is. */
pub fn placed(pos: Pos, turn: Quat, by: [f64; 3]) -> Pos {
    let m = matrix(turn);
    [0, 1, 2].map(|i| pos[i] + ((0..3).map(|k| f64::from(m[i][k]) * by[k]).sum::<f64>() * UNIT).round() as i64)
}

/** The size of the finest cells of the grids particles are found by, m. */
pub const FINEST: f64 = 0.25;
/** The coarsest: the world square is 2048 m wide. */
pub const ROOT: u8 = 13;

/** The size of the cells of class `level`: they find particles up to half as wide. */
pub fn size(level: u8) -> f64 {
    FINEST * (1u64 << level) as f64
}

/** The class of a particle reaching `reach` from its centre along an axis at most: the finest whose cells are as wide as it. */
fn class(reach: f32) -> u8 {
    (0..ROOT).find(|&l| size(l) >= 2.0 * f64::from(reach)).unwrap_or(ROOT)
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Material {
    Rock,
    Soil,
    Grass,
    Sand,
    Gravel,
    Snow,
    /** Fields': wheat and pasture. */
    Wheat,
    Pasture,
    Water,
    Wood,
    Leaves,
    Hay,
    /** Buildings': walls and roofs. */
    Stone,
    Plaster,
    Tile,
    /** The walker's. */
    Flesh,
    /** What is left of what burnt. */
    Ash,
}

/**
 * What a material is like: kg/m³, its colour (sRGB), its friction; how
 * stiff it is (Young's modulus, Pa) and how strong pulled (Pa). Whether it
 * holds to another its generator says, how much its material does. What
 * a kilogram of it holds of heat a kelvin, J; how readily heat goes
 * through it, W/(m K): through what burns, as its flames carry it, not as
 * it conducts; and how warm it kindles, K over the air: never, if it does
 * not burn.
 *
 * Stone and wood are as stiff and as strong as the world's, about: a bond
 * breaks by what it carries (sim.rs). Leaves are stronger, to hold a crown
 * to its trunk by one bond.
 */
pub struct Props {
    pub density: f32,
    pub color: [u8; 3],
    pub friction: f32,
    pub stiffness: f32,
    pub strength: f32,
    pub holds: f32,
    pub passes: f32,
    pub kindles: f32,
}

impl Material {
    /** Whether it is the ground's: what roots hold to. */
    pub fn earth(self) -> bool {
        use Material::*;
        matches!(self, Rock | Soil | Grass | Sand | Gravel | Snow | Wheat | Pasture)
    }

    pub fn props(self) -> Props {
        // Heat: stone and earth, water, flesh, and what burns.
        let never = f32::INFINITY;
        let heat = |m: Material| match m {
            Material::Water => (4200.0, 0.6, never),
            Material::Flesh => (3500.0, 0.5, never),
            Material::Wood => (1700.0, 200.0, 300.0),
            Material::Leaves | Material::Hay => (1700.0, 200.0, 250.0),
            _ => (800.0, 1.0, never),
        };
        let p = |density, color, friction, (stiffness, strength)| {
            let (holds, passes, kindles) = heat(self);
            Props { density, color, friction, stiffness, strength, holds, passes, kindles }
        };
        // The ground holds roots; water and flesh hold nothing.
        let (ground, wood, soft, stony, loose) = ((2e8, 5e5), (1e10, 4e7), (4e6, 1.2e6), (2e10, 1e6), (2e9, 0.0));
        match self {
            Material::Rock => p(1500.0, [120, 118, 112], 0.8, ground),
            Material::Soil => p(1500.0, [110, 80, 52], 0.8, ground),
            Material::Grass => p(1500.0, [84, 128, 46], 0.8, ground),
            Material::Sand => p(1500.0, [196, 178, 128], 0.7, ground),
            Material::Gravel => p(1500.0, [150, 140, 122], 0.8, ground),
            Material::Snow => p(1500.0, [236, 240, 244], 0.3, ground),
            Material::Wheat => p(1500.0, [204, 172, 84], 0.8, ground),
            Material::Pasture => p(1500.0, [118, 156, 64], 0.8, ground),
            Material::Water => p(1000.0, [46, 92, 130], 0.0, loose),
            Material::Wood => p(700.0, [104, 74, 50], 0.6, wood),
            Material::Leaves => p(30.0, [56, 104, 38], 0.6, soft),
            Material::Hay => p(100.0, [214, 188, 104], 0.7, soft),
            Material::Stone => p(2200.0, [164, 158, 146], 0.8, stony),
            Material::Plaster => p(1800.0, [226, 218, 198], 0.8, stony),
            Material::Tile => p(1800.0, [160, 70, 48], 0.7, stony),
            // A walker's body as large as a sphere 0.4 m wide.
            Material::Flesh => p(300.0, [220, 180, 150], 0.0, loose),
            Material::Ash => p(35.0, [52, 50, 48], 0.6, soft),
        }
    }
}

pub struct Particle {
    pub pos: Pos,
    pub vel: [f32; 3],
    /** How it is turned, and how fast it turns, rad/s about the world's axes: born unturned. */
    pub turn: Quat,
    pub spin: V3,
    /**
     * Its box, half of each side, in its own frame: of its piece's
     * proportions, as large as its matter. It meets others, is struck by
     * rays, is drawn and casts shadow as it is: what one sees of it is what
     * there is.
     */
    pub half: [f32; 3],
    /** How much its box is rounded by: the walker's is a ball, to roll up what it walks into. */
    pub round: f32,
    pub mass: f32,
    pub material: Material,
    /** The heat it holds over what it has as warm as the air, in whole units (heat.rs). */
    pub heat: i64,
    /** The class of grid cells it is found in. */
    pub level: u8,
    /** A shade of its material, by where it was born. */
    pub shade: u8,
    pub awake: bool,
    /** Ever woken: then it is the world's own, bonded with what it holds to, till it is merged again (lod.rs). */
    pub woken: bool,
    /** How long it has been still, in s: within STILL of `anchor`, where it was and how turned. */
    pub calm: f32,
    pub anchor: (Pos, Quat),
    /** The node of the tree of matter it is of. */
    pub node: u32,
    pub bonds: Vec<u32>,
}

impl Particle {
    /** How far it reaches from its centre along each of the world's axes, turned as it is. */
    pub fn extent(&self) -> V3 {
        turn::extent(&matrix(self.turn), self.half).map(|e| e + self.round)
    }

    /** How far it reaches along an axis at most. */
    pub fn reach(&self) -> f32 {
        self.extent().into_iter().fold(0.0, f32::max)
    }

    /** `v` of the world, in its frame. */
    pub fn local(&self, v: V3) -> V3 {
        back(&matrix(self.turn), v)
    }

    /** How fast its matter goes at most, m/s: along, and turning. */
    pub fn speed(&self) -> f32 {
        length(self.vel) + length(self.spin) * (length(self.half) + self.round)
    }
}

/**
 * A bond holds two particles as they were to each other when bonded:
 * three points of each together, round the middle of a rod between them,
 * on its sides. It gives as the rod would, pulled and bent, and breaks
 * where a point is pulled harder than it bears, any way.
 */
pub struct Bond {
    pub a: u32,
    pub b: u32,
    /** The points it holds, each in each one's frame. */
    pub at: [[V3; 2]; 3],
    /** How much a point gives pulled, m/N. */
    pub compliance: f32,
    /** How hard a point is pulled before the bond breaks, N: a third of what the rod bears. */
    pub bears: f32,
}

/** A node of the tree of matter: a piece, as weighed, its parts once split, else its particle. */
pub struct Node {
    pub piece: Arc<dyn Piece>,
    /** What its piece is, its mass and volume made to add up with its siblings' to its parent's. */
    pub matter: Matter,
    pub children: Option<Vec<u32>>,
    pub particle: Option<u32>,
    /** Under it a bond broke, or matter was taken away: kept split. */
    pub pinned: bool,
    pub parent: u32,
    /** Its way down from the root, hashed: what it is is a function of it. */
    pub path: u64,
}

/** Particles by their class, and by the cell of its grid their centre is in. */
pub type Cells = [Map<[i64; 3], Vec<u32>>; ROOT as usize + 1];

/** A fast hash for cells (FxHash's). */
#[derive(Default)]
pub struct Fx(u64);

impl Fx {
    fn add(&mut self, n: u64) {
        self.0 = (self.0.rotate_left(5) ^ n).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
}

impl Hasher for Fx {
    fn write(&mut self, bytes: &[u8]) {
        bytes.iter().for_each(|b| self.add(u64::from(*b)));
    }
    fn write_u8(&mut self, n: u8) {
        self.add(u64::from(n));
    }
    fn write_u32(&mut self, n: u32) {
        self.add(u64::from(n));
    }
    fn write_u64(&mut self, n: u64) {
        self.add(n);
    }
    fn write_i64(&mut self, n: i64) {
        self.add(n as u64);
    }
    fn write_usize(&mut self, n: usize) {
        self.add(n as u64);
    }
    fn finish(&self) -> u64 {
        self.0
    }
}

pub type Map<K, V> = HashMap<K, V, BuildHasherDefault<Fx>>;

/** The world: its particles and bonds, the tree they are the cut through, the walker. */
pub struct World {
    pub particles: Vec<Option<Particle>>,
    free: Vec<u32>,
    pub bonds: Vec<Option<Bond>>,
    free_bonds: Vec<u32>,
    pub awake: Vec<u32>,
    /** Particles asleep. */
    still: Cells,
    pub nodes: Vec<Node>,
    free_nodes: Vec<u32>,
    /** The walker: a particle too, awake always. */
    pub player: u32,
    /** The walker flies: no weight, through everything. */
    pub flying: bool,
    /** The walker stood on something in the last step. */
    pub grounded: bool,
    /** How many threads contacts are found and particles moved on. */
    pub threads: usize,
    /** Particles moving matter struck, to wake. */
    pub struck: Vec<u32>,
    /** Particles that hold heat, and maybe some that no longer do: heat.rs sorts them out each step. */
    hot: Vec<u32>,
    /** All the heat ever made, by burning and by hand, and all lost, to the air and with matter taken away: the heat in matter is their difference. */
    pub made: i64,
    pub lost: i64,
}

const NONE: u32 = u32::MAX;

impl World {
    /** A world of the piece `root`, the walker at `at` (metres), not yet split anywhere: World::refine. */
    pub fn new(root: Arc<dyn Piece>, at: [f64; 3]) -> World {
        let mut world = World {
            particles: Vec::new(),
            free: Vec::new(),
            bonds: Vec::new(),
            free_bonds: Vec::new(),
            awake: Vec::new(),
            still: Cells::default(),
            nodes: Vec::new(),
            free_nodes: Vec::new(),
            player: NONE,
            flying: false,
            grounded: false,
            threads: std::thread::available_parallelism().map_or(1, |n| n.get()),
            struck: Vec::new(),
            hot: Vec::new(),
            made: 0,
            lost: 0,
        };
        let (mass, density) = (80.0, Material::Flesh.props().density);
        let round = generator::radius(f64::from(mass / density)) as f32;
        let walker = Particle {
            pos: fixed(at),
            vel: [0.0; 3],
            turn: UNTURNED,
            spin: [0.0; 3],
            half: [0.0; 3],
            round,
            mass,
            material: Material::Flesh,
            heat: 0,
            level: class(round),
            shade: 0,
            awake: true,
            woken: true,
            calm: 0.0,
            anchor: (fixed(at), UNTURNED),
            node: NONE,
            bonds: Vec::new(),
        };
        world.player = world.add(walker);
        world.awake.push(world.player);
        let matter = root.matter();
        let root = world.node(root, matter, NONE, 0);
        world.birth(root, fixed(matter.centre), UNTURNED);
        world
    }

    pub fn particle(&self, p: u32) -> &Particle {
        self.particles[p as usize].as_ref().expect("a particle")
    }

    pub fn particle_mut(&mut self, p: u32) -> &mut Particle {
        self.particles[p as usize].as_mut().expect("a particle")
    }

    /** How `p` resists turning, about its own axes, kg m²: as its node's matter does, weighed; the walker as a ball. */
    pub(crate) fn inertia(&self, p: u32) -> turn::Mat {
        let particle = self.particle(p);
        match self.nodes.get(particle.node as usize) {
            Some(node) => node.matter.inertia.map(|row| row.map(|i| i as f32)),
            None => std::array::from_fn(|i| {
                std::array::from_fn(|j| if i == j { 0.4 * particle.mass * particle.round * particle.round } else { 0.0 })
            }),
        }
    }

    /** How much room `p`'s matter takes, m³. */
    pub(crate) fn volume(&self, p: u32) -> f32 {
        let particle = self.particle(p);
        self.nodes.get(particle.node as usize).map_or(particle.mass / particle.material.props().density, |node| node.matter.volume as f32)
    }

    pub fn count(&self) -> usize {
        self.particles.len() - self.free.len()
    }

    pub fn bond_count(&self) -> usize {
        self.bonds.len() - self.free_bonds.len()
    }

    fn add(&mut self, p: Particle) -> u32 {
        match self.free.pop() {
            Some(i) => {
                self.particles[i as usize] = Some(p);
                i
            }
            None => {
                self.particles.push(Some(p));
                (self.particles.len() - 1) as u32
            }
        }
    }

    /** The cell of class `level` that `pos` is in. */
    pub fn cell(pos: Pos, level: u8) -> [i64; 3] {
        let s = (size(level) * UNIT) as i64;
        pos.map(|p| p.div_euclid(s))
    }

    fn rest(&mut self, p: u32) {
        let (pos, level) = (self.particle(p).pos, self.particle(p).level);
        self.still[level as usize].entry(World::cell(pos, level)).or_default().push(p);
    }

    fn unrest(&mut self, p: u32) {
        let (pos, level) = (self.particle(p).pos, self.particle(p).level);
        let (cells, key) = (&mut self.still[level as usize], World::cell(pos, level));
        if let Some(list) = cells.get_mut(&key) {
            list.retain(|&q| q != p);
            if list.is_empty() {
                cells.remove(&key);
            }
        }
    }

    /** Takes `p` out of the world, and its bonds. */
    pub fn remove(&mut self, p: u32) {
        let (awake, node) = (self.particle(p).awake, self.particle(p).node);
        if awake {
            self.awake.retain(|&q| q != p);
        } else {
            self.unrest(p);
        }
        for b in std::mem::take(&mut self.particle_mut(p).bonds) {
            self.unbond(b);
        }
        if let Some(n) = self.nodes.get_mut(node as usize)
            && n.particle == Some(p)
        {
            n.particle = None;
        }
        self.particles[p as usize] = None;
        self.free.push(p);
    }

    /**
     * Bonds `a` and `b` as they are to each other: by a rod as long as they
     * are apart, square, as wide as the narrower of their boxes across it,
     * half of it of each one's material; as strong as the weaker. So matter
     * is as stiff and as strong in coarse pieces as in fine ones.
     */
    pub(crate) fn bond(&mut self, a: u32, b: u32) {
        let (pa, pb) = (self.particle(a), self.particle(b));
        let d = delta(pa.pos, pb.pos);
        let rest = length(d);
        // Where one is the other is (roots in the ground) a rod has no way to hold along; and once is enough.
        if rest < 1e-6 || self.bonded(a).contains(&b) {
            return;
        }
        let across = |p: &Particle| {
            let (n, [x, y, z]) = (p.local(d.map(|x| x / rest)), p.half);
            4.0 * (n[0].abs() * y * z + n[1].abs() * z * x + n[2].abs() * x * y)
        };
        let (ma, mb) = (pa.material.props(), pb.material.props());
        // How much it gives, a pascal pulling it, a metre long and a square metre wide.
        let give = (1.0 / ma.stiffness + 1.0 / mb.stiffness) / 2.0;
        let area = across(pa).min(across(pb));
        // Round its middle, as far out as holds it bent as a square rod is: its second moment of area is its area squared over
        // 12, and three points a third of it each, r from its middle, have half its area times r squared.
        let along = d.map(|x| x / rest);
        let least = (0..3).min_by(|&i, &j| along[i].abs().total_cmp(&along[j].abs())).expect("an axis");
        let side = turn::cross(along, std::array::from_fn(|i| f32::from(u8::from(i == least))));
        let side = side.map(|x| x / length(side) * (area / 6.0).sqrt());
        let other = turn::cross(along, side);
        let at = [(1.0, 0.0), (-0.5, 0.75f32.sqrt()), (-0.5, -(0.75f32.sqrt()))].map(|(c, s)| {
            let out = turn::add(side.map(|x| x * c), other, s);
            [pa.local(turn::add(out, d, -0.5)), pb.local(turn::add(out, d, 0.5))]
        });
        let bond = Bond { a, b, at, compliance: 3.0 * rest / area * give, bears: ma.strength.min(mb.strength) * area / 3.0 };
        let id = match self.free_bonds.pop() {
            Some(i) => {
                self.bonds[i as usize] = Some(bond);
                i
            }
            None => {
                self.bonds.push(Some(bond));
                (self.bonds.len() - 1) as u32
            }
        };
        self.particle_mut(a).bonds.push(id);
        self.particle_mut(b).bonds.push(id);
    }

    /** Those `p` is bonded with. */
    pub(crate) fn bonded(&self, p: u32) -> Vec<u32> {
        let bonds = self.particle(p).bonds.iter().filter_map(|&b| self.bonds[b as usize].as_ref());
        bonds.map(|b| if b.a == p { b.b } else { b.a }).collect()
    }

    /**
     * Breaks bond `id`, for good: the node that holds both its ends, and
     * those above it, stay split from now on (pinned). Their parts no
     * longer lie as the generator says they hold: the world's memory is
     * what broke.
     */
    pub(crate) fn sever(&mut self, id: u32) {
        if let Some(bond) = &self.bonds[id as usize] {
            let (mut a, mut b) = (self.particle(bond.a).node, self.particle(bond.b).node);
            if a != NONE && b != NONE {
                let (mut da, mut db) = (self.depth(a), self.depth(b));
                // The deeper of the two, up, till they are one.
                while a != b {
                    if da >= db {
                        (a, da) = (self.nodes[a as usize].parent, da - 1);
                    } else {
                        (b, db) = (self.nodes[b as usize].parent, db - 1);
                    }
                }
                self.pin(a);
            }
        }
        self.unbond(id);
    }

    fn unbond(&mut self, id: u32) {
        let Some(bond) = self.bonds[id as usize].take() else { return };
        for p in [bond.a, bond.b] {
            if let Some(Some(particle)) = self.particles.get_mut(p as usize) {
                particle.bonds.retain(|&b| b != id);
            }
        }
        self.free_bonds.push(id);
    }

    /**
     * Whether `p` and `q` hold together: their boxes touch across a face
     * or an edge, or overlap, and each one's piece says. Held by
     * either, they are bonded; by both, they are of one piece of matter,
     * and move together. Roots hold to the ground, the ground to nothing:
     * a tree is anchored, and the ground is not of it.
     * Judged as generated: a leaf hanging from its clump is of its tree still.
     */
    fn holding(&self, p: u32, q: u32) -> [bool; 2] {
        let node = |p: u32| self.nodes.get(self.particle(p).node as usize);
        let (Some(a), Some(b)) = (node(p), node(q)) else { return [false; 2] };
        if !self.together(p, q) {
            return [false; 2];
        }
        // As generated, unturned: how far their boxes overlap, along each axis. Apart along none, within a
        // centimetre, and overlapping along one at least: touching across a face or an edge, not at a corner alone.
        let over =
            [0, 1, 2].map(|i| self.particle(p).half[i] + self.particle(q).half[i] - (a.matter.centre[i] - b.matter.centre[i]).abs() as f32);
        if over.iter().any(|&o| o < -0.01) || over.iter().all(|&o| o < 0.01) {
            return [false; 2];
        }
        [a.piece.holds(&a.matter, &b.matter), b.piece.holds(&b.matter, &a.matter)]
    }

    /**
     * Whether `p` and `q` lie to each other as they were generated: each
     * within TOGETHER of where the other's frame has it. Then what their
     * pieces say of them as generated holds of them still, and they may be
     * one particle again (lod.rs).
     */
    pub(crate) fn together(&self, p: u32, q: u32) -> bool {
        let born = |p: u32| self.nodes.get(self.particle(p).node as usize).map(|n| n.matter.centre);
        let (Some(cp), Some(cq)) = (born(p), born(q)) else { return false };
        // How far `b`'s matter is from where `a`'s frame has it: along, and turned.
        let off = |a: &Particle, b: &Particle, by: [f64; 3]| {
            let turned = length(turn::angle(turn::mul(b.turn, turn::inverse(a.turn)))) * length(b.half);
            f64::from(length(delta(b.pos, placed(a.pos, a.turn, by))) + turned)
        };
        let (a, b) = (self.particle(p), self.particle(q));
        let by = [0, 1, 2].map(|i| cq[i] - cp[i]);
        off(a, b, by).max(off(b, a, by.map(|x| -x))) < lod::TOGETHER
    }

    /** Those never woken that hold to `p` or it to them, as generated. */
    fn holders(&self, p: u32) -> Vec<u32> {
        let mut near = Vec::new();
        self.near(self.particle(p).pos, self.particle(p).reach() + 0.01, |q| near.push(q));
        near.retain(|&q| q != p && !self.particle(q).woken && self.holding(p, q).contains(&true));
        near
    }

    /** How deep node `n` is in the tree of matter: the root 0. */
    pub fn depth(&self, mut n: u32) -> u32 {
        let mut depth = 0;
        while self.nodes[n as usize].parent != NONE {
            (n, depth) = (self.nodes[n as usize].parent, depth + 1);
        }
        depth
    }

    /**
     * Wakes `p` and what is of one piece of matter with it, through and
     * through, awake or not: all that moves with it, split first, no
     * deeper in the tree of matter than `finest` (u32::MAX: to its finest).
     * What of it slept on would be fixed, and hold the rest.
     */
    pub fn wake(&mut self, p: u32, finest: u32) {
        let (mut found, mut seen, mut stack) = (Vec::new(), std::collections::HashSet::new(), vec![p]);
        while let Some(p) = stack.pop() {
            let Some(Some(particle)) = self.particles.get(p as usize) else { continue };
            let n = particle.node;
            if self.nodes.get(n as usize).is_some_and(|node| node.piece.divisible()) && self.depth(n) < finest {
                self.split(n);
                let parts: Vec<u32> =
                    self.nodes[n as usize].children.iter().flatten().filter_map(|&c| self.nodes[c as usize].particle).collect();
                stack.extend(parts);
                continue;
            }
            if !seen.insert(p) {
                continue;
            }
            found.push(p);
            // Woken, it was bonded then with all it holds to; never woken, its piece says too.
            let mut with = self.bonded(p);
            if !self.particle(p).woken {
                with.extend(self.holders(p));
            }
            stack.extend(with.into_iter().filter(|&q| self.holding(p, q) == [true; 2]).collect::<Vec<_>>());
        }
        for p in found {
            self.rouse(p);
        }
    }

    /**
     * Wakes `p` alone: it moves from now on. Woken the first time, it is
     * bonded with those near it never woken that hold to it (those woken
     * before were bonded with it then, if they hold together still).
     */
    fn rouse(&mut self, p: u32) {
        if self.particle(p).awake {
            return;
        }
        self.unrest(p);
        let particle = self.particle_mut(p);
        particle.awake = true;
        particle.calm = 0.0;
        particle.anchor = (particle.pos, particle.turn);
        self.awake.push(p);
        if self.particle(p).woken {
            return;
        }
        self.particle_mut(p).woken = true;
        for q in self.holders(p) {
            self.bond(p, q);
        }
    }

    /** Puts `p` to sleep where it is, found by as far as it reaches, turned as it is. */
    fn sleep(&mut self, p: u32) {
        let particle = self.particle_mut(p);
        particle.awake = false;
        (particle.vel, particle.spin) = ([0.0; 3], [0.0; 3]);
        particle.level = class(particle.reach());
        self.rest(p);
    }
}
