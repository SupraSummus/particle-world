// Particles drawn as a print: each its box, turned as it is, of each only
// the three faces towards the eye, so none hides another of its own, and
// the GPU keeps its early depth test. A face is one flat colour, warm
// where the low sun strikes it and cold where not, and what is in shade
// is hatched with ink, each way a face looks its own way of line. What is
// far fades into the sky behind it, and the sky is drawn last, where
// nothing else was. All of it is one pass, a face's colour reckoned at
// its corners: a pixel costs a line of hatching.
// Places are relative to the eye; depth reversed, the far plane at
// infinity.

struct View {
    right: vec4f,
    up: vec4f,
    forward: vec4f,
    // Towards the sun, in the world.
    sun: vec4f,
    // The focal length over the aspect, the focal length, the near plane, the fog's density.
    lens: vec4f,
    // Pixels from one line of hatching to the next.
    hatch: vec4f,
}

@group(0) @binding(0) var<uniform> view: View;

const ZENITH = vec3f(0.04, 0.13, 0.36);
const DUSK = vec3f(0.80, 0.25, 0.36);
const HORIZON = vec3f(1.0, 0.55, 0.22);
const DISC = vec3f(1.0, 0.90, 0.62);
const INK = vec3f(0.07, 0.05, 0.20);

// The air's colour that way: bands from the horizon up, as a print's blocks.
fn air(d: vec3f) -> vec3f {
    let up = floor(sqrt(max(d.y, 0.0)) * 8.0) / 3.0;
    return mix(mix(HORIZON, DUSK, min(up, 1.0)), ZENITH, clamp(up - 1.0, 0.0, 1.0));
}

struct Particle {
    @location(0) at: vec3f,
    @location(1) half: vec3f,
    // How it is turned: a quaternion, its frame to the world's.
    @location(2) turn: vec4f,
    @location(3) color: u32,
}

// `v` turned by the quaternion `q`.
fn turned(q: vec4f, v: vec3f) -> vec3f {
    return v + 2.0 * cross(q.xyz, cross(q.xyz, v) + q.w * v);
}

struct Face {
    @builtin(position) clip: vec4f,
    @location(0) @interpolate(flat) color: vec3f,
    // Across its lines of hatching, in lines a pixel, and how much of it they cover.
    @location(1) @interpolate(flat) hatch: vec3f,
}

@vertex
fn vertex(@builtin(vertex_index) i: u32, particle: Particle) -> Face {
    let p = particle.at;
    // Face i / 6 is across axis `a`, on the side the eye is; corner i % 6 of its two triangles.
    let a = i / 6u;
    let k = i % 6u;
    let u = select(-1.0, 1.0, k == 1u || k == 4u || k == 5u);
    let v = select(-1.0, 1.0, k == 2u || k == 3u || k == 5u);
    // In its own frame: where the eye is from it tells which side.
    let eye = turned(vec4f(-particle.turn.xyz, particle.turn.w), -p);
    var side = vec3f(0.0);
    side[a] = select(-1.0, 1.0, eye[a] > 0.0);
    var corner = side;
    corner[(a + 1u) % 3u] = u;
    corner[(a + 2u) % 3u] = v;
    let n = turned(particle.turn, side);
    let at = p + turned(particle.turn, corner * particle.half);
    let c = vec3f(dot(at, view.right.xyz), dot(at, view.up.xyz), dot(at, view.forward.xyz));
    var out: Face;
    out.clip = vec4f(c.x * view.lens.x, c.y * view.lens.y, view.lens.z, c.z);
    let sun = dot(n, view.sun.xyz);
    let color = pow(unpack4x8unorm(particle.color).rgb, vec3f(2.2));
    // Three blocks: struck full, struck aslant, and in shade, where little of its own colour is left.
    let full = color * vec3f(1.7, 1.2, 0.65);
    let aslant = color * vec3f(1.2, 0.85, 0.5);
    let shade = mix(color * vec3f(0.25, 0.3, 0.7), INK, 0.3 - 0.15 * n.y);
    let lit = select(select(shade, aslant, sun > 0.0), full, sun > 0.5);
    let far = 1.0 - exp(-length(p) * view.lens.w);
    out.color = mix(lit, air(normalize(p)), far);
    out.hatch = vec3f(vec2f(0.7, 0.7) / view.hatch.x, select(0.45, 0.0, sun > 0.0) * (1.0 - far));
    return out;
}

@fragment
fn fragment(in: Face) -> @location(0) vec4f {
    // How far from the middle of a line, 0 to 1, against how wide the line is, in pixels.
    let off = abs(fract(dot(in.clip.xy, in.hatch.xy)) - 0.5) * 2.0;
    let ink = clamp((in.hatch.z - off) / length(in.hatch.xy), 0.0, 1.0);
    return vec4f(mix(in.color, in.color * INK, ink), 1.0);
}

// The sky: one triangle over the whole picture, at the far plane.
struct Sky {
    @builtin(position) clip: vec4f,
    @location(0) way: vec3f,
}

@vertex
fn sky_vertex(@builtin(vertex_index) i: u32) -> Sky {
    let at = vec2f(f32(i32(i) / 2) * 4.0 - 1.0, f32(i32(i) % 2) * 4.0 - 1.0);
    var out: Sky;
    out.clip = vec4f(at, 0.0, 1.0);
    out.way = view.forward.xyz + view.right.xyz * at.x / view.lens.x + view.up.xyz * at.y / view.lens.y;
    return out;
}

@fragment
fn sky_fragment(in: Sky) -> @location(0) vec4f {
    let d = normalize(in.way);
    return vec4f(select(air(d), DISC, dot(d, view.sun.xyz) > 0.995), 1.0);
}
