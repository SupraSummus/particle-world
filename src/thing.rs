//! Things, and what holds them: a thing is built on a lattice of its
//! own, at any place and turned any way (a frame), each of its sites of a
//! material or empty. Whole, it is as heavy as it says; split, it is its
//! materials, then boxes of their sites halved till a site each, weighed as
//! their sites are. Squares of the quadtree hold what stands in them, as
//! heavy as that is; a whole is its parts.

use std::sync::Arc;

use crate::generator::{Box3, Inertia, Matter, NOTHING, Piece, apart, even, plus, together};
use crate::ground::square;
use crate::noise::mix;
use crate::{FINEST, Material, ROOT, size};

/** Where a thing's lattice is: its site (0, 0, 0) starts at `origin`, turned `yaw` about the vertical. */
#[derive(Clone, Copy, Debug)]
pub struct Frame {
    pub origin: [f64; 3],
    pub yaw: f64,
}

impl Frame {
    /** Where a point `local` metres along its axes is. */
    pub fn place(&self, local: [f64; 3]) -> [f64; 3] {
        let (s, c) = self.yaw.sin_cos();
        let o = self.origin;
        [o[0] + local[0] * c - local[2] * s, o[1] + local[1], o[2] + local[0] * s + local[2] * c]
    }

    /** The centre of its site `s`. */
    pub fn site(&self, s: [i64; 3]) -> [f64; 3] {
        self.place(s.map(|c| (c as f64 + 0.5) * FINEST))
    }

    /**
     * How long its sites [min, max) are along the world's axes: as high as
     * they are, a footprint as large, in the proportions of the box round it.
     */
    pub fn sides(&self, min: [i64; 3], max: [i64; 3]) -> [f64; 3] {
        let [x, y, z] = [0, 1, 2].map(|i| (max[i] - min[i]) as f64 * FINEST);
        let (s, c) = self.yaw.sin_cos();
        let (wx, wz) = (x * c.abs() + z * s.abs(), x * s.abs() + z * c.abs());
        let k = (x * z / (wx * wz)).sqrt();
        [wx * k, y, wz * k]
    }

    /** A box around its sites [min, max). */
    pub fn bounds(&self, min: [i64; 3], max: [i64; 3]) -> Box3 {
        let corners = (0..8).map(|n| {
            let pick = |i: usize| if n >> i & 1 == 0 { min[i] } else { max[i] } as f64 * FINEST;
            self.place([pick(0), pick(1), pick(2)])
        });
        let mut b = Box3 { min: [f64::MAX; 3], max: [f64::MIN; 3] };
        for c in corners {
            (0..3).for_each(|i| (b.min[i], b.max[i]) = (b.min[i].min(c[i]), b.max[i].max(c[i])));
        }
        b
    }
}

/** What a thing is. */
pub trait Shape: Send + Sync {
    fn frame(&self) -> Frame;
    /** The sites it may hold, [min, max). */
    fn extent(&self) -> ([i64; 3], [i64; 3]);
    /** What its site `s` is of, if anything. */
    fn at(&self, s: [i64; 3]) -> Option<Material>;
    /** Its mark: which thing it is. */
    fn thing(&self) -> u32;
    /** All of it, about: its parts are weighed as their sites. By its sites counted, unless it says. */
    fn matter(&self) -> Matter {
        counted(self)
    }
    /** Whether a part of it, `mine`, holds to `other`, their boxes `gap` apart: touching, or no farther than LONG. */
    fn holds(&self, mine: &Matter, other: &Matter, gap: f64) -> bool;
}

/** Sites of one material counted: how many, their centre, their inertia about it were each a kilogram, and the box they fill. */
#[derive(Clone, Copy)]
struct Count {
    n: u64,
    centre: [f64; 3],
    inertia: Inertia,
    min: [i64; 3],
    max: [i64; 3],
}

/** Counts the sites of `shape` in [min, max), by material (`only` one, if said). */
fn count<S: Shape + ?Sized>(shape: &S, (min, max): ([i64; 3], [i64; 3]), only: Option<Material>) -> Vec<(Material, Count)> {
    let frame = shape.frame();
    // From its first site, so that sums are of small numbers.
    let from = frame.site(min);
    // By material: how many, the sum of their places and of what each adds to the inertia about `from`, the box they fill.
    type Tally = (Material, u64, [f64; 3], Inertia, [i64; 3], [i64; 3]);
    let mut out: Vec<Tally> = Vec::new();
    for x in min[0]..max[0] {
        for y in min[1]..max[1] {
            for z in min[2]..max[2] {
                let s = [x, y, z];
                let Some(m) = shape.at(s) else { continue };
                if only.is_some_and(|o| o != m) {
                    continue;
                }
                let e = match out.iter().position(|e| e.0 == m) {
                    Some(i) => &mut out[i],
                    None => {
                        out.push((m, 0, [0.0; 3], [[0.0; 3]; 3], s, s));
                        out.last_mut().expect("just pushed")
                    }
                };
                let p = frame.site(s);
                let d = [0, 1, 2].map(|i| p[i] - from[i]);
                e.1 += 1;
                e.3 = plus(&e.3, &apart(1.0, d), 1.0);
                (0..3).for_each(|i| {
                    e.2[i] += d[i];
                    e.4[i] = e.4[i].min(s[i]);
                    e.5[i] = e.5[i].max(s[i] + 1);
                });
            }
        }
    }
    let counted = out.into_iter().map(|(m, n, sum, about_from, min, max)| {
        let off = sum.map(|s| s / n as f64);
        // About their centre, each site a cube.
        let inertia = plus(&plus(&about_from, &apart(n as f64, off), -1.0), &even(n as f64, [FINEST; 3]), 1.0);
        (m, Count { n, centre: [0, 1, 2].map(|i| from[i] + off[i]), inertia, min, max })
    });
    counted.collect()
}

/** What `shape` is by its sites counted. */
pub fn counted<S: Shape + ?Sized>(shape: &S) -> Matter {
    let cell = FINEST.powi(3);
    let (mut mass, mut volume, mut moment, mut most) = (0.0, 0.0, [0.0; 3], (0.0, Material::Rock));
    let counts = count(shape, shape.extent(), None);
    for (m, c) in &counts {
        let (v, w) = (c.n as f64 * cell, c.n as f64 * cell * density(*m));
        (mass, volume) = (mass + w, volume + v);
        (0..3).for_each(|i| moment[i] += w * c.centre[i]);
        if v > most.0 {
            most = (v, *m);
        }
    }
    let centre = moment.map(|m| m / mass);
    let parts =
        counts.iter().map(|(m, c)| (c.n as f64 * cell * density(*m), c.centre, c.inertia.map(|row| row.map(|i| i * cell * density(*m)))));
    Matter { mass, volume, centre, inertia: together(parts, centre), material: most.1, thing: shape.thing() }
}

pub fn density(m: Material) -> f64 {
    f64::from(m.props().density)
}

/** A thing, whole. */
pub struct Thing(pub Arc<dyn Shape>);

impl Piece for Thing {
    fn matter(&self) -> Matter {
        self.0.matter()
    }

    fn bounds(&self) -> Box3 {
        let (min, max) = self.0.extent();
        self.0.frame().bounds(min, max)
    }

    fn divisible(&self) -> bool {
        true
    }

    /** Its materials, each as heavy as its sites. */
    fn split(&self) -> Vec<Arc<dyn Piece>> {
        let thing = self.0.thing();
        let counts = count(&*self.0, self.0.extent(), None);
        counts.into_iter().map(|(m, c)| Arc::new(Sites { shape: self.0.clone(), material: m, count: c, thing }) as Arc<dyn Piece>).collect()
    }
}

/** A box of a thing's sites of one material: `count` of them. */
struct Sites {
    shape: Arc<dyn Shape>,
    material: Material,
    count: Count,
    thing: u32,
}

impl Piece for Sites {
    fn matter(&self) -> Matter {
        let volume = self.count.n as f64 * FINEST.powi(3);
        let inertia = self.count.inertia.map(|row| row.map(|i| i * FINEST.powi(3) * density(self.material)));
        Matter {
            mass: volume * density(self.material),
            volume,
            centre: self.count.centre,
            inertia,
            material: self.material,
            thing: self.thing,
        }
    }

    fn bounds(&self) -> Box3 {
        self.shape.frame().bounds(self.count.min, self.count.max)
    }

    /** The box of its sites. */
    fn sides(&self) -> [f64; 3] {
        self.shape.frame().sides(self.count.min, self.count.max)
    }

    fn divisible(&self) -> bool {
        self.count.n > 1
    }

    /** Halved across its longest side. */
    fn split(&self) -> Vec<Arc<dyn Piece>> {
        let (min, max) = (self.count.min, self.count.max);
        let axis = (0..3).max_by_key(|&a| max[a] - min[a]).expect("an axis");
        let middle = (min[axis] + max[axis]).div_euclid(2);
        let (mut low, mut high) = ((min, max), (min, max));
        low.1[axis] = middle;
        high.0[axis] = middle;
        [low, high]
            .into_iter()
            .filter_map(|h| count(&*self.shape, h, Some(self.material)).first().map(|c| c.1))
            .map(|count| Arc::new(Sites { shape: self.shape.clone(), material: self.material, count, thing: self.thing }) as Arc<dyn Piece>)
            .collect()
    }

    fn reach(&self) -> f64 {
        LONG
    }

    fn holds(&self, mine: &Matter, other: &Matter, gap: f64) -> bool {
        self.shape.holds(mine, other, gap)
    }
}

/** Whether pieces whose boxes are `gap` apart touch: across faces, edges or corners. */
pub fn touching(gap: f64) -> bool {
    gap < 0.01
}

/**
 * How far long bonds reach. A correction crosses a bond an iteration, so
 * a thing of neighbours' bonds alone is soft; some bonds farther off keep
 * it stiff (README.md), and across a slab two thick, keep it from
 * bending.
 */
pub const LONG: f64 = 0.75;

/** Whether pieces `a` and `b`, their boxes `gap` apart, hold by a long bond: some of the pairs not touching, chosen alike from either end. */
pub fn long(a: &Matter, b: &Matter, gap: f64) -> bool {
    let h = |c: [f64; 3]| mix(c.iter().fold(0, |h, x| mix(h ^ x.to_bits())));
    !touching(gap) && gap < LONG && (h(a.centre) ^ h(b.centre)) % 4 == 0
}

/** What stands on the ground: things, each standing at a place. */
pub trait Scatter: Send + Sync {
    /** The things standing in the square [x0, z0, x1, z1). */
    fn things(&self, square: [f64; 4]) -> Vec<Arc<dyn Piece>>;
    /** Squares as narrow as this hold their things, not quarters. */
    fn finest(&self) -> f64;
}

/** A square of the quadtree, holding what stands in it, as heavy as all of that. */
pub struct Region {
    scatter: Arc<dyn Scatter>,
    level: u8,
    i: i64,
    k: i64,
    matter: Matter,
    bounds: Box3,
}

impl Region {
    /** The square (i, k) at `level`, if anything stands in it. */
    pub fn new(scatter: Arc<dyn Scatter>, level: u8, i: i64, k: i64) -> Option<Region> {
        let (matter, bounds) = sum(scatter.things(square(level, i, k)).iter().map(|t| (t.matter(), t.bounds())))?;
        Some(Region { scatter, level, i, k, matter, bounds })
    }

    /** The world square's. */
    pub fn root(scatter: Arc<dyn Scatter>) -> Option<Arc<dyn Piece>> {
        Region::new(scatter, ROOT, 0, 0).map(|r| Arc::new(r) as Arc<dyn Piece>)
    }
}

/** What pieces are together, and where: of many things, of the heaviest's material. */
fn sum(pieces: impl Iterator<Item = (Matter, Box3)>) -> Option<(Matter, Box3)> {
    let (mut mass, mut volume, mut moment, mut heaviest) = (0.0, 0.0, [0.0; 3], (0.0, Material::Rock));
    let mut bounds: Option<Box3> = None;
    let pieces: Vec<(Matter, Box3)> = pieces.collect();
    for &(m, b) in &pieces {
        (mass, volume) = (mass + m.mass, volume + m.volume);
        (0..3).for_each(|i| moment[i] += m.mass * m.centre[i]);
        if m.mass > heaviest.0 {
            heaviest = (m.mass, m.material);
        }
        let u = bounds.get_or_insert(b);
        (0..3).for_each(|i| (u.min[i], u.max[i]) = (u.min[i].min(b.min[i]), u.max[i].max(b.max[i])));
    }
    let centre = moment.map(|m| m / mass);
    let inertia = together(pieces.iter().map(|(m, _)| (m.mass, m.centre, m.inertia)), centre);
    let matter = Matter { mass, volume, centre, inertia, material: heaviest.1, thing: NOTHING };
    bounds.map(|b| (matter, b))
}

impl Piece for Region {
    fn matter(&self) -> Matter {
        self.matter
    }

    fn bounds(&self) -> Box3 {
        self.bounds
    }

    fn divisible(&self) -> bool {
        true
    }

    /** Its four quarters while wider than its scatter's finest; then what stands in it. */
    fn split(&self) -> Vec<Arc<dyn Piece>> {
        if size(self.level) > self.scatter.finest() {
            let (level, i, k) = (self.level - 1, self.i * 2, self.k * 2);
            let quarter = |a: i64, b: i64| Region::new(self.scatter.clone(), level, i + a, k + b);
            let quarters = [quarter(0, 0), quarter(1, 0), quarter(0, 1), quarter(1, 1)];
            return quarters.into_iter().flatten().map(|r| Arc::new(r) as Arc<dyn Piece>).collect();
        }
        self.scatter.things(square(self.level, self.i, self.k))
    }
}

/** Pieces together: the world, its ground and what stands on it. */
pub struct Many(pub Vec<Arc<dyn Piece>>);

impl Piece for Many {
    fn matter(&self) -> Matter {
        self.whole().0
    }

    fn bounds(&self) -> Box3 {
        self.whole().1
    }

    fn divisible(&self) -> bool {
        true
    }

    fn split(&self) -> Vec<Arc<dyn Piece>> {
        self.0.clone()
    }
}

impl Many {
    fn whole(&self) -> (Matter, Box3) {
        sum(self.0.iter().map(|p| (p.matter(), p.bounds()))).expect("parts")
    }
}
