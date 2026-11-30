//! Turning: how a particle is turned is a unit quaternion, [x, y, z, w],
//! taking its own frame to the world's; unturned, its box lies along the
//! world's axes. And vectors of three, and the matrices that turn them.

pub type V3 = [f32; 3];
pub type Quat = [f32; 4];
/** Rows: its columns are the turned frame's axes. */
pub type Mat = [[f32; 3]; 3];

pub const UNTURNED: Quat = [0.0, 0.0, 0.0, 1.0];

pub fn dot(a: V3, b: V3) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/** `a + k·b`. */
pub fn add(a: V3, b: V3, k: f32) -> V3 {
    [a[0] + b[0] * k, a[1] + b[1] * k, a[2] + b[2] * k]
}

pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

pub fn length(a: V3) -> f32 {
    dot(a, a).sqrt()
}

/** The turn `b`, then the turn `a`. */
pub fn mul(a: Quat, b: Quat) -> Quat {
    [
        a[3] * b[0] + a[0] * b[3] + a[1] * b[2] - a[2] * b[1],
        a[3] * b[1] - a[0] * b[2] + a[1] * b[3] + a[2] * b[0],
        a[3] * b[2] + a[0] * b[1] - a[1] * b[0] + a[2] * b[3],
        a[3] * b[3] - a[0] * b[0] - a[1] * b[1] - a[2] * b[2],
    ]
}

/** The turn back. */
pub fn inverse(q: Quat) -> Quat {
    [-q[0], -q[1], -q[2], q[3]]
}

/** The turn as a matrix: unturned, the identity to the bit. */
pub fn matrix([x, y, z, w]: Quat) -> Mat {
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w)],
        [2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w)],
        [2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

/** `v` of a frame turned as `m`, in the world. */
pub fn apply(m: &Mat, v: V3) -> V3 {
    [dot(m[0], v), dot(m[1], v), dot(m[2], v)]
}

/** `v` of the world, in a frame turned as `m`. */
pub fn back(m: &Mat, v: V3) -> V3 {
    [0, 1, 2].map(|k| m[0][k] * v[0] + m[1][k] * v[1] + m[2][k] * v[2])
}

/** `q` turned on by `by`, a turn about its direction by its length, radians: small. */
pub fn turned(q: Quat, by: V3) -> Quat {
    let d = mul([by[0], by[1], by[2], 0.0], q);
    let q = [q[0] + 0.5 * d[0], q[1] + 0.5 * d[1], q[2] + 0.5 * d[2], q[3] + 0.5 * d[3]];
    let l = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]).sqrt();
    q.map(|c| c / l)
}

/** The turn `q` as a vector: about its direction by its length, radians; exact for small turns, less than it for large. */
pub fn angle(q: Quat) -> V3 {
    let k = if q[3] < 0.0 { -2.0 } else { 2.0 };
    [q[0] * k, q[1] * k, q[2] * k]
}

/** How far a box `half` wide, turned as `m`, reaches along each of the world's axes. */
pub fn extent(m: &Mat, half: V3) -> V3 {
    [0, 1, 2].map(|i| m[i][0].abs() * half[0] + m[i][1].abs() * half[1] + m[i][2].abs() * half[2])
}

/** `a`, a symmetric matrix along a frame's axes, in the world: the frame turned as `m`. */
pub fn about(m: &Mat, a: &Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| dot(m[i], a[k]) * m[j][k]).sum()))
}

/** The inverse of `a`, symmetric. */
pub fn inverted(a: &Mat) -> Mat {
    let c = |i: usize, j: usize| {
        a[(i + 1) % 3][(j + 1) % 3] * a[(i + 2) % 3][(j + 2) % 3] - a[(i + 1) % 3][(j + 2) % 3] * a[(i + 2) % 3][(j + 1) % 3]
    };
    let det = a[0][0] * c(0, 0) + a[0][1] * c(0, 1) + a[0][2] * c(0, 2);
    std::array::from_fn(|i| std::array::from_fn(|j| c(i, j) / det))
}
