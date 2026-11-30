//! Where two particles meet: boxes turned any way, at more than one point
//! where faces or edges meet, so a pole lying on the ground does not rock.
//! The way out is the shortest, along an axis of either box or across an
//! edge of each (the separating axes); the points are each one's corners
//! inside the other. A rounded particle is a ball, the walker: a point,
//! met where the box is nearest to it.

use crate::turn::{Mat, V3, add, apply, back, cross, dot, length, sub};

/** A particle as contacts see it: where, how turned, how wide. */
#[derive(Clone, Copy)]
pub(super) struct Solid<'a> {
    pub x: V3,
    pub turn: &'a Mat,
    pub half: V3,
    pub round: f32,
}

/**
 * A point where two particles meet: a point of each, in its own frame,
 * the way out for the first (from the second), and how far in they were
 * as found: the second's point less the first's, along the way out.
 */
#[derive(Clone, Copy)]
pub(super) struct Point {
    pub at: [V3; 2],
    pub normal: V3,
    pub depth: f32,
}

impl Solid<'_> {
    fn axis(&self, k: usize) -> V3 {
        [self.turn[0][k], self.turn[1][k], self.turn[2][k]]
    }

    /** `p` of the world, in its frame. */
    fn local(&self, p: V3) -> V3 {
        back(self.turn, sub(p, self.x))
    }

    /** Whether `l` is within it, or on it: boxes side by side, as wide, have their corners on each other's sides, give or take rounding. */
    fn holds(&self, l: V3) -> bool {
        (0..3).all(|k| l[k].abs() <= self.half[k] + 1e-4)
    }

    /** How far from `l` within it, along `n` (both in its frame), its side is. */
    fn out(&self, l: V3, n: V3) -> f32 {
        let sides = (0..3).filter(|&k| n[k].abs() > 1e-6).map(|k| (self.half[k].copysign(n[k]) - l[k]) / n[k]);
        sides.fold(f32::MAX, f32::min)
    }

    fn clamped(&self, l: V3) -> V3 {
        [0, 1, 2].map(|k| l[k].clamp(-self.half[k], self.half[k]))
    }
}

impl Point {
    /** It, as the second of the two sees it. */
    pub(super) fn turned_about(self) -> Point {
        Point { at: [self.at[1], self.at[0]], normal: self.normal.map(|n| -n), depth: self.depth }
    }
}

/** Where a ball about `ball`'s centre and the box `b` meet, if they do: the ball the first. */
fn ball(ball: Solid, b: Solid) -> Option<Point> {
    let (l, r) = (b.local(ball.x), ball.round + b.round);
    let gap = [0, 1, 2].map(|k| l[k].abs() - b.half[k]);
    let (n, depth) = if gap.iter().all(|&g| g <= 0.0) {
        // Within: out the shortest way.
        let k = (0..3).max_by(|&i, &j| gap[i].total_cmp(&gap[j])).expect("an axis");
        let mut n = [0.0; 3];
        n[k] = 1f32.copysign(l[k]);
        (n, r - gap[k])
    } else {
        let out = gap.map(|g| g.max(0.0));
        let len = length(out);
        if len >= r {
            return None;
        }
        ([0, 1, 2].map(|k| (out[k] / len).copysign(l[k])), r - len)
    };
    let n = apply(b.turn, n);
    let on_ball = add(ball.x, n, -ball.round);
    Some(Point { at: [ball.local(on_ball), b.local(add(on_ball, n, depth))], normal: n, depth })
}

/** The points where `a` and `b` meet, onto `out`. */
pub(super) fn meet(a: Solid, b: Solid, out: &mut Vec<Point>) {
    if a.round > 0.0 || b.round > 0.0 {
        out.extend(if a.round > 0.0 { ball(a, b) } else { ball(b, a).map(Point::turned_about) });
        return;
    }
    let t = sub(a.x, b.x);
    let reach = length(a.half) + length(b.half);
    if dot(t, t) >= reach * reach {
        return;
    }
    // The way out: along the axis they overlap least along. A box's own
    // axes before those across edges, unless clearly deeper: they tell
    // which corners are in.
    let (mut normal, mut depth, mut least) = ([0.0; 3], 0.0, f32::MAX);
    for k in 0..15 {
        let (axis, edge) = match k {
            0..3 => (a.axis(k), false),
            3..6 => (b.axis(k - 3), false),
            _ => (cross(a.axis((k - 6) / 3), b.axis((k - 6) % 3)), true),
        };
        let len = length(axis);
        // Edges along each other: across them is across a face.
        if len < 1e-4 {
            continue;
        }
        let axis = axis.map(|c| c / len);
        let wide = |s: &Solid| (0..3).map(|k| s.half[k] * dot(s.axis(k), axis).abs()).sum::<f32>();
        let along = dot(t, axis);
        let over = wide(&a) + wide(&b) - along.abs();
        if over <= 0.0 {
            return;
        }
        if (if edge { over * 1.05 + 1e-4 } else { over }) < least {
            (normal, depth, least) = (axis.map(|c| c.copysign(c * along)), over, over);
        }
    }
    let found = out.len();
    let corner = |s: &Solid, c: usize| [0, 1, 2].map(|k| if c >> k & 1 == 0 { -s.half[k] } else { s.half[k] });
    // Each one's corners in the other: out along the way out, and the other back.
    for c in 0..8 {
        let (ca, cb) = (corner(&a, c), corner(&b, c));
        let (in_b, in_a) = (b.local(add(a.x, apply(a.turn, ca), 1.0)), a.local(add(b.x, apply(b.turn, cb), 1.0)));
        let (to_b, to_a) = (back(b.turn, normal), back(a.turn, normal).map(|n| -n));
        let (deep_b, deep_a) = (b.out(in_b, to_b), a.out(in_a, to_a));
        if b.holds(in_b) && deep_b > 0.0 {
            out.push(Point { at: [ca, add(in_b, to_b, deep_b)], normal, depth: deep_b });
        }
        if a.holds(in_a) && deep_a > 0.0 {
            out.push(Point { at: [add(in_a, to_a, deep_a), cb], normal, depth: deep_a });
        }
    }
    // No corner in: edges crossed, or faces. One point, about where they cross.
    if out.len() == found {
        let on_b = b.clamped(b.local(add(a.x, apply(a.turn, a.clamped(a.local(b.x))), 1.0)));
        let on_a = a.local(add(add(b.x, apply(b.turn, on_b), 1.0), normal, -depth));
        out.push(Point { at: [on_a, on_b], normal, depth });
    }
}
