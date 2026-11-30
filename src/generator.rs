//! Generators, told coarse to fine: a world is one piece of matter, its
//! root, and each piece splits into as many pieces as it likes. A piece
//! is made from its parent alone, so it is the same whichever way it was
//! reached: no chunks, and no seams. The eye says when a piece is split,
//! the piece into what. What a piece says it weighs is an estimate: its
//! parts are weighed so as to add up to it (lod.rs), so nothing a generator
//! misses is lost or made, and a generator need only estimate well.
//! Inertia is not weighed: a piece's is as it says (README.md).

use std::sync::Arc;

use crate::Material;

/** A box, in metres. */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Box3 {
    pub min: [f64; 3],
    pub max: [f64; 3],
}

impl Box3 {
    pub fn centre(&self) -> [f64; 3] {
        [0, 1, 2].map(|i| (self.min[i] + self.max[i]) / 2.0)
    }

    /** The distance from `p` to the box, 0 inside. */
    pub fn distance(&self, p: [f64; 3]) -> f64 {
        let d = [0, 1, 2].map(|i| (self.min[i] - p[i]).max(p[i] - self.max[i]).max(0.0));
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
    }

    pub fn sides(&self) -> [f64; 3] {
        [0, 1, 2].map(|i| self.max[i] - self.min[i])
    }

    /** Its longest side. */
    pub fn size(&self) -> f64 {
        self.sides().into_iter().fold(0.0, f64::max)
    }
}

/** How matter resists turning, kg m²: about its centre of mass, along the world's axes as it was generated. */
pub type Inertia = [[f64; 3]; 3];

/** The inertia of a box of `sides`, `mass` spread evenly in it. */
pub fn even(mass: f64, sides: [f64; 3]) -> Inertia {
    let [x, y, z] = sides.map(|s| mass * s * s / 12.0);
    [[y + z, 0.0, 0.0], [0.0, x + z, 0.0], [0.0, 0.0, x + y]]
}

/** What `mass` at `d` from a point adds to the inertia about that point. */
pub fn apart(mass: f64, d: [f64; 3]) -> Inertia {
    let dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    std::array::from_fn(|i| std::array::from_fn(|j| mass * (if i == j { dd } else { 0.0 } - d[i] * d[j])))
}

/** `a + k·b`. */
pub fn plus(a: &Inertia, b: &Inertia, k: f64) -> Inertia {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + k * b[i][j]))
}

/** The inertia of `parts`, each (how heavy, where, its own), together about `centre`. */
pub fn together(parts: impl Iterator<Item = (f64, [f64; 3], Inertia)>, centre: [f64; 3]) -> Inertia {
    parts.fold([[0.0; 3]; 3], |sum, (mass, at, own)| plus(&plus(&sum, &own, 1.0), &apart(mass, [0, 1, 2].map(|i| at[i] - centre[i])), 1.0))
}

/**
 * What a piece is: how heavy (kg), how much room its matter takes (m³),
 * where its centre of mass is (m), how it resists turning, what it is of,
 * and which thing it is of: the generator's own mark, for it to say what
 * holds; NOTHING for the ground, water, and squares of many things.
 * A particle of it is of its material's colour.
 */
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Matter {
    pub mass: f64,
    pub volume: f64,
    pub centre: [f64; 3],
    pub inertia: Inertia,
    pub material: Material,
    pub thing: u32,
}

/**
 * A piece of matter. Woken, it is bonded with those near it it holds to:
 * being near is not being bound (sand), so the piece says, not the place.
 */
pub trait Piece: Send + Sync {
    fn matter(&self) -> Matter;
    /** Where its matter is. */
    fn bounds(&self) -> Box3;
    /**
     * How long its particle's box is along each of the world's axes: of its
     * bounds' proportions, as large as its matter, unless it says; a piece
     * that fills a box says that box, so that pieces side by side meet.
     */
    fn sides(&self) -> [f64; 3] {
        let sides = self.bounds().sides().map(|s| s.max(1e-3));
        let scale = (self.matter().volume / sides.iter().product::<f64>()).cbrt();
        sides.map(|s| s * scale)
    }
    /** Where the middle of that box is: its centre of mass, unless it says. */
    fn middle(&self) -> Option<[f64; 3]> {
        None
    }
    /** Whether it splits further. */
    fn divisible(&self) -> bool;
    /** Its parts: their masses and volumes are made to add up to its own, as they are to each other. */
    fn split(&self) -> Vec<Arc<dyn Piece>>;
    /** Whether it is out of sight inside matter: split only as near as it would show. */
    fn hidden(&self) -> bool {
        false
    }
    /** Whether it, `mine` as weighed, holds to `other`, their particles' boxes touching: how much, their materials say. */
    fn holds(&self, _mine: &Matter, _other: &Matter) -> bool {
        false
    }
}

/** The thing of pieces of none, or of many. */
pub const NOTHING: u32 = 0;

/** The radius of a sphere of `volume`. */
pub fn radius(volume: f64) -> f64 {
    (3.0 * volume / (4.0 * std::f64::consts::PI)).cbrt()
}
