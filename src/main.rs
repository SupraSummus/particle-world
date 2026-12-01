//! A walk in a world of particles (README.md): the valley or the
//! forest, split around the eye, drawn as boxes; trees and houses to
//! chop and push over. In a window like parallax-world's (window.rs, its panel
//! lists the keys), or headless (`--shot`): a picture after `--seconds`,
//! a tree felled before if `--fell`, or what a window's log tells of
//! struck again if `--replay`. What happens is told on stderr, by the
//! world's clock (README.md, "Working on it").

use std::time::Instant;

use clap::Parser;
use particles::{FINEST, Pos, REACH, World, fixed, forest, metres, moved, valley};

mod png;
mod render;
mod window;
use render::{Eye, Renderer};

#[derive(Parser)]
struct Args {
    /** Which world: valley or forest. */
    #[arg(long, default_value = "valley")]
    world: String,
    #[arg(long, default_value_t = 1)]
    seed: u64,
    /** Headless: save a picture here, and quit. */
    #[arg(long)]
    shot: Option<String>,
    #[arg(long, default_value = "1280x720")]
    size: String,
    /** Where the eye is, x,y,z in metres; by default over the walker. */
    #[arg(long, allow_hyphen_values = true)]
    camera: Option<String>,
    /** Which way it looks, yaw,pitch in degrees. */
    #[arg(long, allow_hyphen_values = true, default_value = "0,-10")]
    look: String,
    /** The field of view, in degrees: what the picture's longer side spans. */
    #[arg(long, default_value_t = 90.0)]
    fov: f32,
    /** Headless: how long the world runs before the shot. */
    #[arg(long, default_value_t = 0.0)]
    seconds: f32,
    /** Headless: chop the nearest tree through and push it, first. */
    #[arg(long)]
    fell: bool,
    /** Headless: this many shots over the seconds, numbered. */
    #[arg(long, default_value_t = 1)]
    shots: usize,
    /** Headless: strike as a window's log says, each in its frame, seen as it was struck. */
    #[arg(long)]
    replay: Option<String>,
}

const DT: f32 = 1.0 / 60.0;
const SUBSTEPS: usize = 10;
/** Splits and merges a frame. */
const BUDGET: usize = 6000;
/** Metres a second the walker walks at. */
const WALK: f32 = 4.0;
/** How high the eye is over the walker's centre, m. */
const EYE: f64 = 1.3;

fn pair<T: std::str::FromStr>(s: &str) -> Vec<T> {
    s.split([',', 'x']).map(|v| v.trim().parse().ok().expect("numbers")).collect()
}

/** The world and the walker in it. */
struct Game {
    world: World,
    /** Degrees, as the options and the panel say them; Eye's are radians. */
    yaw: f32,
    pitch: f32,
    fov: f32,
    /** Metres a second the walker flies at. */
    speed: f32,
    /** Where the eye is, if not over the walker. */
    camera: Option<[f64; 3]>,
    /** The forest's, to find its trees by. */
    forest: forest::Forest,
    /** Where the eye was when the world was last split all around it. */
    refined: Option<[f64; 3]>,
    stats: Stats,
    /** What the stats said last. */
    told: String,
    /** Steps the world has gone, a DT each: its clock. */
    frame: usize,
}

/** What the walker does to what it looks at. */
#[derive(Clone, Copy, Debug)]
enum Strike {
    Chop,
    Push,
    Kindle,
}

/** A place, to the centimetre. */
fn at([x, y, z]: [f64; 3]) -> String {
    format!("{x:.2} {y:.2} {z:.2}")
}

/** The strikes a log tells of (Game::strike): in which frame, how, from where in metres, and which way. */
fn strikes(log: &str) -> Vec<(usize, Strike, [f64; 3], [f32; 3])> {
    let numbers = |s: &str| s.split(", ").map(|n| n.parse().ok()).collect::<Option<Vec<f64>>>();
    let strike = |line: &str| {
        let (when, told) = line.split_once(" s: ")?;
        let how = [Strike::Chop, Strike::Push, Strike::Kindle].into_iter().find(|h| told.starts_with(&format!("{h:?} struck")))?;
        let (from, along) = told.rsplit_once("; from [")?.1.strip_suffix(']')?.split_once("] along [")?;
        let (from, along) = (numbers(from)?, numbers(along)?);
        let frame = (when.parse::<f32>().ok()? / DT).round() as usize;
        Some((frame, how, [from[0], from[1], from[2]], [0, 1, 2].map(|i| along[i] as f32)))
    };
    log.lines().filter_map(strike).collect()
}

/** How many of each, the most first: "3 Stone, 1 Tile". */
fn tally(names: impl Iterator<Item = String>) -> String {
    let mut counts = std::collections::BTreeMap::<String, usize>::new();
    names.for_each(|n| *counts.entry(n).or_default() += 1);
    let mut counts: Vec<_> = counts.into_iter().collect();
    counts.sort_by_key(|(_, n)| std::cmp::Reverse(*n));
    counts.iter().map(|(name, n)| format!("{n} {name}")).collect::<Vec<_>>().join(", ")
}

#[derive(Default)]
struct Stats {
    frames: usize,
    step: f64,
    refine: f64,
    draw: f64,
    since: Option<Instant>,
}

impl Game {
    fn new(args: &Args) -> Game {
        let start = Instant::now();
        let (root, at, forest) = match args.world.as_str() {
            "forest" => {
                let (root, at) = forest::world(args.seed);
                (root, at, forest::forest(args.seed))
            }
            "valley" => valley::world(args.seed),
            w => panic!("no world {w}: valley or forest"),
        };
        eprintln!("planned in {:.1} s", start.elapsed().as_secs_f32());
        let world = World::new(root, at);
        let look = pair::<f32>(&args.look);
        let camera = args.camera.as_ref().map(|c| {
            let c = pair::<f64>(c);
            [c[0], c[1], c[2]]
        });
        let mut game = Game {
            world,
            yaw: look[0],
            pitch: look[1],
            fov: args.fov,
            speed: 15.0,
            camera,
            forest,
            refined: None,
            stats: Stats::default(),
            told: String::new(),
            frame: 0,
        };
        let start = Instant::now();
        while game.world.refine(game.eye_metres(), usize::MAX) > 0 {}
        eprintln!("{} particles in {:.1} s", game.world.count(), start.elapsed().as_secs_f32());
        game
    }

    fn eye_metres(&self) -> [f64; 3] {
        self.camera.unwrap_or_else(|| {
            let p = metres(self.world.particle(self.world.player).pos);
            [p[0], p[1] + EYE, p[2]]
        })
    }

    fn eye(&self) -> Eye {
        let [yaw, pitch, fov] = [self.yaw, self.pitch, self.fov].map(f32::to_radians);
        Eye { at: fixed(self.eye_metres()), yaw, pitch, fov }
    }

    /**
     * The walker goes as keys held say, each -1 to 1: forward, right, up
     * (walking, up jumps); the world a step on, split anew around the eye.
     */
    fn update(&mut self, [forward, right, up]: [f32; 3]) {
        let (sy, cy) = self.yaw.to_radians().sin_cos();
        let flying = self.world.flying;
        let speed = if flying { self.speed } else { WALK };
        let grounded = self.world.grounded;
        let player = self.world.player;
        let p = self.world.particle_mut(player);
        p.vel[0] = (sy * forward + cy * right) * speed;
        p.vel[2] = (cy * forward - sy * right) * speed;
        if flying {
            p.vel[1] = up * speed;
        } else if grounded && up > 0.0 {
            p.vel[1] = 5.0;
        }
        let start = Instant::now();
        let broken = self.world.step(DT, SUBSTEPS);
        self.frame += 1;
        self.tell_broken(&broken);
        self.world.wake_struck();
        self.world.warm(DT);
        let stepped = Instant::now();
        // Split anew once the eye has gone a finest particle's size, or what was left to do.
        let eye = self.eye_metres();
        let moved = self.refined.is_none_or(|r| (0..3).map(|i| (eye[i] - r[i]).powi(2)).sum::<f64>() > FINEST * FINEST);
        if moved {
            let done = self.world.refine(eye, BUDGET);
            self.refined = (done < BUDGET).then_some(eye);
        }
        self.stats.step += (stepped - start).as_secs_f64();
        self.stats.refine += stepped.elapsed().as_secs_f64();
    }

    /** The world's clock, as the log and the panel say it. */
    fn when(&self) -> String {
        format!("{:.2} s", self.frame as f32 * DT)
    }

    /** The stats over the last second, once it is over: told, and to the log. */
    fn report(&mut self) {
        self.stats.frames += 1;
        let since = *self.stats.since.get_or_insert_with(Instant::now);
        let seconds = since.elapsed().as_secs_f64();
        if seconds < 1.0 {
            return;
        }
        let n = self.stats.frames as f64;
        let per = |t: f64| t / n * 1000.0;
        let s = &self.stats;
        let world = &self.world;
        let fastest = world.awake.iter().filter(|&&a| a != world.player).map(|&a| world.particle(a).speed()).fold(0.0, f32::max);
        self.told = format!(
            "{:.0} fps, step {:.1} ms, detail {:.1} ms, draw {:.1} ms; {} particles, {} awake, the fastest at {:.1} m/s, {} bonds{}",
            n / seconds,
            per(s.step),
            per(s.refine),
            per(s.draw),
            world.count(),
            world.awake.len() - 1,
            fastest,
            world.bond_count(),
            if world.flying { ", flying" } else { "" },
        );
        eprintln!("{}: {}", self.when(), self.told);
        self.stats = Stats { since: Some(Instant::now()), ..Stats::default() };
    }

    /** Tells the log of the bonds that broke in a step, by their ends: between what, and where. */
    fn tell_broken(&self, broken: &[[u32; 2]]) {
        if broken.is_empty() {
            return;
        }
        let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
        for ends in broken {
            let [a, b] = ends.map(|p| metres(self.world.particle(p).pos));
            for i in 0..3 {
                (lo[i], hi[i]) = (lo[i].min((a[i] + b[i]) / 2.0), hi[i].max((a[i] + b[i]) / 2.0));
            }
        }
        let pair = |ends: &[u32; 2]| {
            let mut names = ends.map(|p| format!("{:?}", self.world.particle(p).material));
            names.sort();
            names.join("-")
        };
        let between = tally(broken.iter().map(pair));
        eprintln!("{}: {} bonds broke, {between}; between {} and {}", self.when(), broken.len(), at(lo), at(hi));
    }

    /**
     * Strikes what is seen from `eye` along `ray`, as `how` says, and tells
     * the log what it struck, what came of it, and from where and which
     * way, to the bit: to strike so again (`--replay`).
     */
    fn strike(&mut self, how: Strike, eye: Pos, ray: [f32; 3]) {
        let world = &self.world;
        let struck = world.ray(eye, ray, REACH).map_or("nothing".to_string(), |(p, far)| {
            let q = world.particle(p);
            let [x, y, z] = q.half.map(|h| 2.0 * h);
            let coarse = world.nodes.get(q.node as usize).is_some_and(|n| n.piece.divisible());
            format!(
                "{:?} {x:.2}x{y:.2}x{z:.2} m, {:.1} kg, {}, {} {} deep, at {}, {far:.1} m off",
                q.material,
                q.mass,
                if q.awake { "awake" } else { "asleep" },
                if coarse { "coarse" } else { "finest" },
                world.depth(q.node),
                at(metres(q.pos)),
            )
        });
        let came = match how {
            Strike::Chop => {
                let took = self.world.chop(eye, ray);
                let kg: f32 = took.iter().map(|t| t.1).sum();
                format!("took {} ({kg:.1} kg)", tally(took.iter().map(|t| format!("{:?}", t.0))))
            }
            Strike::Push => format!("pushed: {}", self.world.push(eye, ray, 4.0)),
            Strike::Kindle => format!("burns: {}", self.world.light(eye, ray)),
        };
        eprintln!(
            "{}: {how:?} struck {struck}; {came}; {} awake; from {:?} along {ray:?}",
            self.when(),
            self.world.awake.len() - 1,
            metres(eye)
        );
    }

    /**
     * Fells the nearest tree, as a walker would: stands by it, chops a
     * notch through its trunk at a metre's height, and pushes it.
     */
    fn fell(&mut self) {
        let eye = self.eye_metres();
        let tree = self.forest.nearest(eye[0], eye[2]).expect("a tree");
        let [x, y, z] = tree.base;
        let (dx, dz) = (x - eye[0], z - eye[2]);
        let l = dx.hypot(dz);
        let dir = [(dx / l) as f32, 0.0, (dz / l) as f32];
        let side = [-dir[2], 0.0, dir[0]];
        let stand = [x - dx / l * 2.0, y + 1.0, z - dz / l * 2.0];
        while self.world.refine(stand, usize::MAX) > 0 {}
        let mut chops = 0;
        for _ in 0..12 {
            for h in [-0.1f32, 0.1] {
                let mut s = -tree.trunk as f32;
                while s <= tree.trunk as f32 {
                    let from = moved(fixed(stand), [side[0] * s, h, side[2] * s]);
                    chops += usize::from(!self.world.chop(from, dir).is_empty());
                    s += FINEST as f32 / 2.0;
                }
            }
        }
        let high = moved(fixed(stand), [0.0, 2.0, 0.0]);
        let up = [dir[0] * 0.8, 0.6, dir[2] * 0.8];
        self.world.push(high, up.map(|u| u / (0.8f32 * 0.8 + 0.6 * 0.6).sqrt()), 3.0);
        eprintln!("felled a tree {:.1} m high, {chops} chops; {} awake", tree.height, self.world.awake.len() - 1);
        // Seen from aside, if from nowhere else.
        if self.camera.is_none() {
            let back = [-side[0] as f64 * 14.0 - dir[0] as f64 * 4.0, 0.0, -side[2] as f64 * 14.0 - dir[2] as f64 * 4.0];
            self.camera = Some([x + back[0], y + 3.0, z + back[2]]);
            self.yaw = (-back[0]).atan2(-back[2]).to_degrees() as f32;
            self.pitch = 3.0;
        }
    }
}

/** The headless run: shots of the world as it goes on. */
fn headless(args: &Args, path: &str) {
    let mut game = Game::new(args);
    game.world.flying = game.camera.is_some();
    if args.fell {
        game.fell();
    }
    let size = pair::<u32>(&args.size);
    let pixels = [size[0], size[1]];
    let instance = wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle());
    let adapter = pollster::block_on(instance.request_adapter(&Default::default())).expect("an adapter");
    let (device, queue) = pollster::block_on(adapter.request_device(&Default::default())).expect("a device");
    let format = wgpu::TextureFormat::Rgba8UnormSrgb;
    let mut renderer = Renderer::new(&device, format);
    let texture = device.create_texture(&wgpu::TextureDescriptor {
        label: Some("shot"),
        size: wgpu::Extent3d { width: pixels[0], height: pixels[1], depth_or_array_layers: 1 },
        mip_level_count: 1,
        sample_count: 1,
        dimension: wgpu::TextureDimension::D2,
        format,
        usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::COPY_SRC,
        view_formats: &[],
    });
    let log = args.replay.as_ref().map(|path| std::fs::read_to_string(path).expect("the log"));
    let strikes = strikes(log.as_deref().unwrap_or_default());
    let frames = (args.seconds / DT).round() as usize;
    let shots = args.shots.max(1);
    let mut frame = 0;
    for shot in 0..shots {
        let until = if shots == 1 { frames } else { frames * shot / (shots - 1) };
        while frame < until {
            for &(_, how, eye, ray) in strikes.iter().filter(|s| s.0 == frame) {
                while game.world.refine(eye, usize::MAX) > 0 {}
                game.strike(how, fixed(eye), ray);
                // Seen as it was struck, if from nowhere else.
                if args.camera.is_none() {
                    (game.camera, game.yaw, game.pitch) = (Some(eye), ray[0].atan2(ray[2]).to_degrees(), ray[1].asin().to_degrees());
                }
            }
            game.update([0.0; 3]);
            frame += 1;
            game.report();
        }
        renderer.draw(&device, &queue, &texture, [0, 0, pixels[0], pixels[1]], &game.world, &game.eye());
        let row = (pixels[0] * 4).div_ceil(256) * 256;
        let buffer = device.create_buffer(&wgpu::BufferDescriptor {
            label: None,
            size: (row * pixels[1]) as u64,
            usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
            mapped_at_creation: false,
        });
        let mut encoder = device.create_command_encoder(&Default::default());
        let layout = wgpu::TexelCopyBufferLayout { offset: 0, bytes_per_row: Some(row), rows_per_image: None };
        encoder.copy_texture_to_buffer(texture.as_image_copy(), wgpu::TexelCopyBufferInfo { buffer: &buffer, layout }, texture.size());
        queue.submit([encoder.finish()]);
        buffer.slice(..).map_async(wgpu::MapMode::Read, |r| r.expect("map"));
        device.poll(wgpu::PollType::wait_indefinitely()).expect("poll");
        let mapped = buffer.slice(..).get_mapped_range().expect("mapped").to_vec();
        let rgba: Vec<u8> = mapped.chunks(row as usize).flat_map(|r| &r[..(pixels[0] * 4) as usize]).copied().collect();
        let name = if shots == 1 { path.to_string() } else { path.replace(".png", &format!("-{shot}.png")) };
        std::fs::write(&name, png::encode(pixels[0] as usize, pixels[1] as usize, 4, &rgba)).expect("the shot");
        eprintln!("{name}: {} particles drawn, {} awake, at {:.2} s", renderer.drawn, game.world.awake.len() - 1, frame as f32 * DT);
    }
}

fn main() {
    let args = Args::parse();
    if let Some(path) = &args.shot {
        return headless(&args, path);
    }
    window::run(Game::new(&args));
}
