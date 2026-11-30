//! The world of particles: places exact far away; the contract its
//! generators keep (a node is what its way down makes it, its parts weigh
//! what it does, as its generator estimated near enough); a post that
//! stands and falls once cut, a tree woken that stands and wakes whole
//! again, and falls the same on any number of threads; a tree that falls
//! as its first parts, a trunk and a crown; a post moved, merged far off
//! and split again where it lay; a block that moves as worked out by hand,
//! and split and merged in flight goes on as it went; a post struck hard
//! that lies; heat kept, that goes as far through coarse matter as through
//! fine, and a fire seen near and from far.

use std::sync::Arc;

use crate::forest::{BASE, Rolling, Tree, Trees, whole};
use crate::generator::{Matter, Piece, together};
use crate::thing::{Frame, Many, Region, Scatter, Shape, Thing};
use crate::turn::{about, apply, dot, matrix, sub};
use crate::{FINEST, Material, World, delta, fixed, metres, moved, outside};

#[test]
fn places_are_as_exact_far_away() {
    let far = 1e9;
    let (a, b) = (fixed([far, 0.0, -far]), fixed([far + 0.1, 0.0, -far]));
    assert!((delta(b, a)[0] - 0.1).abs() < 1e-6);
}

/** Where the post stands, on flat ground at BASE, 4 m high and 0.9 m wide, a tree with no crown. */
const POST: [f64; 3] = [BASE, BASE, BASE];
const ID: u32 = 7;
/** Where it is looked at from. */
const EYE: [f64; 3] = [BASE + 3.0, BASE + 1.7, BASE];

fn post() -> World {
    let trees = Trees::Listed(vec![Tree::new(ID, POST, 4.0, 0.45, 0.0, 7)]);
    let mut world = World::new(whole(Arc::new(Rolling::new(1, 0.0)), trees), EYE);
    world.flying = true;
    while world.refine(EYE, usize::MAX) > 0 {}
    world
}

/** Which thing `p` is of, as its generator marked it. */
fn thing(world: &World, p: &crate::Particle) -> u32 {
    world.nodes.get(p.node as usize).map_or(u32::MAX, |n| n.matter.thing)
}

/** The post's particles. */
fn of_post(world: &World) -> Vec<&crate::Particle> {
    world.particles.iter().flatten().filter(|p| thing(world, p) == ID).collect()
}

/** The post's top: the mean place of its highest particles. */
fn top(world: &World) -> [f64; 3] {
    let post = of_post(world);
    let high = post.iter().map(|p| metres(p.pos)[1]).fold(f64::MIN, f64::max);
    let tops: Vec<_> = post.iter().map(|p| metres(p.pos)).filter(|p| p[1] > high - 0.2).collect();
    [0, 1, 2].map(|i| tops.iter().map(|p| p[i]).sum::<f64>() / tops.len() as f64)
}

/** Steps `world` on for `seconds`. */
fn run(world: &mut World, seconds: f32) {
    for _ in 0..(seconds * 60.0) as usize {
        world.step(1.0 / 60.0, 10);
        world.wake_struck();
    }
}

#[test]
fn the_generators_matter_comes_back_the_same() {
    let mut world = post();
    let seen = |world: &World| {
        let all = world.particles.iter().flatten().filter(|p| thing(world, p) != u32::MAX);
        let mut all: Vec<_> = all.map(|p| (p.pos, p.mass.to_bits(), p.half.map(f32::to_bits))).collect();
        all.sort();
        all
    };
    let before = seen(&world);
    assert!(of_post(&world).len() > 100, "the post split all the way: {}", of_post(&world).len());
    while world.refine([-1e5; 3], usize::MAX) > 0 {}
    assert!(seen(&world).len() < before.len() / 4);
    while world.refine(EYE, usize::MAX) > 0 {}
    assert_eq!(seen(&world), before);
}

#[test]
fn a_post_stands_and_once_cut_falls() {
    let mut world = post();
    let q = world.particles.iter().position(|p| p.as_ref().is_some_and(|p| thing(&world, p) == ID)).expect("the post");
    world.wake(q as u32, u32::MAX);
    let count = of_post(&world).len();
    assert_eq!(world.awake.len(), 1 + count);
    let before = top(&world);
    run(&mut world, 6.0);
    let after = top(&world);
    assert!(delta(fixed(after), fixed(before)).iter().all(|d| d.abs() < 0.1), "it stands: {before:?} {after:?}");
    assert_eq!(world.awake.len(), 1, "and sleeps");
    // Cut through at the ground, pushed: it falls.
    for dz in [-0.4, -0.2, 0.0, 0.2, 0.4] {
        for _ in 0..8 {
            world.chop(fixed([EYE[0], BASE + FINEST / 2.0, BASE + dz]), [-1.0, 0.0, 0.0]);
        }
    }
    // Pushed gently, a post 0.9 m wide on its stump only rocks: it is stiff.
    world.push(fixed([EYE[0], BASE + 3.5, BASE]), [-1.0, 0.0, 0.0], 8.0);
    run(&mut world, 6.0);
    let fallen = top(&world);
    assert!(fallen[1] < BASE + 1.0, "it fell: {fallen:?}");
}

/** The forest world, split around each of `eyes` in turn. */
fn forest_at(eyes: &[[f64; 3]]) -> World {
    let (root, at) = crate::forest::world(1);
    let mut world = World::new(root, at);
    world.flying = true;
    for &eye in eyes {
        while world.refine(eye, usize::MAX) > 0 {}
    }
    world
}

/** The nodes of `world` in use, by their way down: what each is. */
fn by_path(world: &World) -> crate::Map<u64, String> {
    let used = world.nodes.iter().filter(|n| n.children.is_some() || n.particle.is_some());
    used.map(|n| (n.path, format!("{:?}", n.matter))).collect()
}

#[test]
fn a_node_is_what_its_way_down_makes_it() {
    // Which nodes are split depends on the way (merging lags splitting);
    // what each is may not.
    let (_, at) = crate::forest::world(1);
    let there = [at[0] + 300.0, at[1] + 40.0, at[2] - 200.0];
    let (direct, roundabout) = (by_path(&forest_at(&[at])), by_path(&forest_at(&[there, at])));
    let common: Vec<_> = direct.keys().filter(|k| roundabout.contains_key(k)).collect();
    assert!(common.len() > direct.len() * 9 / 10, "{} of {}", common.len(), direct.len());
    for k in common {
        assert_eq!(direct[k], roundabout[k]);
    }
}

/**
 * Checks `world`'s split nodes: their parts weigh what they do, as their
 * generator estimated near enough, and their centres of mass near enough
 * where it said its own was; on average by mass: a sliver of water at a
 * square's edge may be estimated badly, and only weighs less.
 */
fn weighed(world: &World) {
    let (mut split, mut off) = (0, 0.0f64);
    let (mut wrong, mut all) = (0.0, 0.0);
    let mut turning = 0.0;
    for node in &world.nodes {
        let Some(children) = &node.children else { continue };
        let whole = node.matter;
        let parts: Vec<_> = children.iter().map(|&c| &world.nodes[c as usize]).collect();
        let mass: f64 = parts.iter().map(|n| n.matter.mass).sum();
        let volume: f64 = parts.iter().map(|n| n.matter.volume).sum();
        assert!((mass - whole.mass).abs() <= 1e-9 * whole.mass, "mass {mass} of {}", whole.mass);
        assert!((volume - whole.volume).abs() <= 1e-9 * whole.volume, "volume {volume} of {}", whole.volume);
        // How far its parts' inertias, about their centre of mass, are from its own: how well its generator estimated that.
        let middle = [0, 1, 2].map(|i| parts.iter().map(|n| n.matter.mass * n.matter.centre[i]).sum::<f64>() / mass);
        let inertia = together(parts.iter().map(|n| (n.matter.mass, n.matter.centre, n.matter.inertia)), middle);
        let size = (0..3).map(|i| whole.inertia[i][i]).sum::<f64>();
        let apart =
            (0..3).flat_map(|i| (0..3).map(move |j| (i, j))).map(|(i, j)| (inertia[i][j] - whole.inertia[i][j]).abs()).fold(0.0, f64::max)
                / size;
        turning += mass * apart;
        // A thing's sites are counted, and theirs add up; whole, split into its materials, it may only estimate.
        if whole.thing != 0 {
            let estimated = parts.iter().any(|n| n.matter.material != whole.material);
            assert!(apart < if estimated { 0.03 } else { 1e-9 }, "a thing's inertia adds up: {apart:.1e} off");
        }
        // How much weighing changed what the generator said.
        let said: f64 = parts.iter().map(|n| n.piece.matter().mass).sum();
        wrong += mass * (said / mass).ln().abs();
        all += mass;
        // The centre of mass is kept only near enough, by mass too.
        let centre = [0, 1, 2].map(|i| parts.iter().map(|n| n.matter.mass * n.matter.centre[i]).sum::<f64>() / mass);
        let d = (0..3).map(|i| (centre[i] - whole.centre[i]).powi(2)).sum::<f64>().sqrt() / node.piece.bounds().size();
        off += mass * d;
        split += 1;
    }
    assert!(split > 1000, "{split} split");
    let mean = wrong / all;
    assert!(mean < 0.05f64.ln_1p(), "estimates off by {:.1}% on average", mean.exp_m1() * 100.0);
    assert!(off / all < 0.02, "centres of mass off by {:.3} of their pieces' sizes on average", off / all);
    assert!(turning / all < 0.01, "inertias off by {:.2}% of their pieces' on average", turning / all * 100.0);
}

#[test]
fn a_pieces_parts_weigh_what_it_does() {
    let (_, at) = crate::forest::world(1);
    weighed(&forest_at(&[at]));
}

#[test]
fn a_tree_woken_stands_as_it_was_generated() {
    let (_, at) = crate::forest::world(1);
    let tree = crate::forest::forest(1).nearest(at[0], at[2]).expect("a tree");
    let mut world = forest_at(&[at, [tree.base[0], tree.base[1] + 2.0, tree.base[2]]]);
    let wood = world.particles.iter().position(|p| p.as_ref().is_some_and(|p| thing(&world, p) == tree.id)).expect("its wood");
    world.wake(wood as u32, u32::MAX);
    let of_tree = |world: &World| -> Vec<(Material, [f64; 3])> {
        let of = world.particles.iter().flatten().filter(|p| thing(world, p) == tree.id);
        of.map(|p| (p.material, metres(p.pos))).collect()
    };
    let before = of_tree(&world);
    assert!(before.len() > 1000, "all of it woken: {}", before.len());
    // Settling, it sways a while.
    run(&mut world, 16.0);
    let after = of_tree(&world);
    assert_eq!(before.len(), after.len(), "none of it broke off");
    let moved = |m: Material| {
        let moved = before.iter().zip(&after).filter(|(a, _)| a.0 == m);
        moved.map(|((_, a), (_, b))| (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()).fold(0.0, f64::max)
    };
    // Born with its bonds at rest, it sags under its weight once woken: a
    // little; a clump of leaves at its crown's edge, held by an edge, hangs.
    eprintln!("a tree woken: its wood moved {:.4} m at most, its leaves {:.4}", moved(Material::Wood), moved(Material::Leaves));
    assert!(moved(Material::Wood) < 0.05, "its trunk stands: {:.3} m", moved(Material::Wood));
    assert!(moved(Material::Leaves) < 1.0, "its leaves hang: {:.3} m", moved(Material::Leaves));
    assert_eq!(world.awake.len(), 1, "and it sleeps again");
    // Woken again, its hanging leaves too: one asleep would be fixed, holding it up.
    world.wake(wood as u32, u32::MAX);
    assert_eq!(world.awake.len(), 1 + after.len(), "all of it wakes again");
}

#[test]
fn a_tree_falls_the_same_on_one_thread_as_on_several() {
    let (_, at) = crate::forest::world(1);
    let tree = crate::forest::forest(1).nearest(at[0], at[2]).expect("a tree");
    let [x, y, z] = tree.base;
    let fallen = |threads: usize| {
        let mut world = forest_at(&[at, [x, y + 2.0, z]]);
        world.threads = threads;
        // Its trunk chopped through at a metre, from the west, and pushed east.
        for dz in [-0.4, -0.2, 0.0, 0.2, 0.4] {
            for _ in 0..6 {
                world.chop(fixed([x - 2.0, y + 1.0, z + dz]), [1.0, 0.0, 0.0]);
            }
        }
        world.push(fixed([x - 2.0, y + 3.0, z]), [1.0, 0.0, 0.0], 3.0);
        let start = std::time::Instant::now();
        run(&mut world, 2.0);
        let cost = start.elapsed().as_secs_f64() / 120.0 * 1000.0;
        eprintln!("a tree felled, {} awake, on {threads} threads: {cost:.0} ms a step", world.awake.len() - 1);
        let mut all: Vec<_> = world.particles.iter().flatten().filter(|p| p.awake).map(|p| (p.pos, p.vel.map(f32::to_bits))).collect();
        all.sort();
        all
    };
    let one = fallen(1);
    assert!(one.len() > 1000, "it moves: {}", one.len());
    assert!(one == fallen(4), "the same bit for bit");
}

/** The valley world, split around each of `eyes` in turn. */
fn valley_at(eyes: &[[f64; 3]]) -> World {
    let (root, at, _) = crate::valley::world(1);
    let mut world = World::new(root, at);
    world.flying = true;
    for &eye in eyes {
        while world.refine(eye, usize::MAX) > 0 {}
    }
    world
}

#[test]
fn the_valleys_parts_weigh_what_it_does() {
    let (_, at, _) = crate::valley::world(1);
    weighed(&valley_at(&[at]));
}

/** Wakes the thing `id` in `world`, all of it, and checks it stands as it was, then sleeps. */
fn stands(mut world: World, id: u32, most: f64) {
    let p = world.particles.iter().position(|p| p.as_ref().is_some_and(|p| thing(&world, p) == id)).expect("the thing");
    world.wake(p as u32, u32::MAX);
    let of = |world: &World| -> Vec<[f64; 3]> {
        world.particles.iter().flatten().filter(|p| thing(world, p) == id).map(|p| metres(p.pos)).collect()
    };
    let before = of(&world);
    assert!(before.len() > 1000, "all of it woken: {}", before.len());
    run(&mut world, 8.0);
    let after = of(&world);
    assert_eq!(before.len(), after.len(), "none of it broke off");
    let moved = before.iter().zip(&after).map(|(a, b)| (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()).fold(0.0, f64::max);
    eprintln!("a thing woken, {} particles, {} bonds: moved {moved:.4} m at most", before.len(), world.bond_count());
    assert!(moved < most, "it stands: moved {moved:.3} m");
    assert_eq!(world.awake.len(), 1, "and sleeps again");
}

#[test]
fn a_house_woken_stands_as_it_was_built() {
    let valley = crate::valley::Valley::new(1);
    let house = valley.houses.iter().find(|h| h.wall > 5.0 && h.tower.is_none()).expect("a house of two storeys");
    let [x, y, z] = house.frame.origin;
    // Its floor and roof sag by centimetres: groups take a bond to be no stiffer than an iteration does (README.md).
    stands(valley_at(&[[x, y + 2.0, z]]), house.id, 0.06);
}

#[test]
fn the_bridge_woken_stands_as_it_was_built() {
    let valley = crate::valley::Valley::new(1);
    let [x, y, z] = valley.bridge.frame.origin;
    // Its middle too, many bonds from its ends: groups carry it (sim/coarse.rs), sagging.
    stands(valley_at(&[[x, y + 2.0, z]]), valley.bridge.id, 0.09);
}

/**
 * What a post's bonds carry through a level is what stands over it, about, whether substeps are long or short:
 * what a limit on how hard rests on (README.md).
 */
#[test]
fn a_posts_bonds_carry_what_stands_on_them() {
    for substeps in [5, 10, 20] {
        let mut world = post();
        let q = world.particles.iter().position(|p| p.as_ref().is_some_and(|p| thing(&world, p) == ID)).expect("the post");
        world.wake(q as u32, u32::MAX);
        for _ in 0..50 {
            world.step(1.0 / 60.0, substeps);
        }
        for level in [0.5, 2.0] {
            let over = |p: u32| metres(world.particle(p).pos)[1] > BASE + level;
            let weight: f32 = of_post(&world).iter().filter(|p| metres(p.pos)[1] > BASE + level).map(|p| p.mass * 9.81).sum();
            let through = (0..world.bonds.len()).filter_map(|id| world.bonds[id].as_ref().map(|b| (id as u32, over(b.a), over(b.b))));
            let up = |(id, a, b): (u32, bool, bool)| world.carried(id, 1.0 / 60.0 / substeps as f32)[1] * (f32::from(a) - f32::from(b));
            let carried = through.map(up).sum::<f32>() / weight;
            eprintln!("a post's bonds, {substeps} substeps, {level} m up: carry {carried:.2} of the {weight:.0} N over them");
            assert!(carried > 0.5 && carried < 0.9, "what stands on them: {carried}");
        }
    }
}

/** Where the thing a test moves stands, on flat ground. */
const STANDS: [f64; 3] = [BASE + 5.0, BASE, BASE + 5.0];
const TREE: u32 = 9;

/** The particles of `world` that `of` holds of, by index. */
fn those(world: &World, of: impl Fn(&crate::Particle) -> bool) -> Vec<u32> {
    let all = world.particles.iter().enumerate().filter(|(_, p)| p.as_ref().is_some_and(&of));
    all.map(|(i, _)| i as u32).collect()
}

/**
 * A world of `root`, seen from afar, the thing at STANDS in it one
 * particle, of `material`: woken, split no deeper under it than `parts`.
 */
fn seen_from_afar(root: Arc<dyn Piece>, material: Material, parts: u32) -> World {
    let mut world = World::new(root, [STANDS[0], STANDS[1] + 2.0, STANDS[2] - 10.0]);
    world.flying = true;
    while world.refine([BASE + 700.0, BASE + 50.0, BASE], usize::MAX) > 0 {}
    // The square it stands in is one particle: split, down to the thing.
    let mut n = world.particles.iter().flatten().find(|p| p.material == material).expect("its square").node;
    while world.nodes[n as usize].matter.thing != TREE {
        world.split(n);
        n = world.nodes[n as usize].children.as_ref().expect("split")[0];
    }
    let depth = world.depth(n);
    world.wake(world.nodes[n as usize].particle.expect("the thing"), depth.saturating_add(parts));
    world
}

/** Frees the tree from the ground: the bonds that hold it to what is not of it broken. */
fn free(world: &mut World) {
    let held: Vec<u32> = those(world, |p| thing(world, p) == TREE).iter().flat_map(|&p| world.particle(p).bonds.clone()).collect();
    for id in held {
        let Some(bond) = &world.bonds[id as usize] else { continue };
        if thing(world, world.particle(bond.a)) != thing(world, world.particle(bond.b)) {
            world.unbond(id);
        }
    }
}

/** Woken as a trunk and a crown, two particles, a tree struck falls over the way it was struck, lies on its crown, and sleeps. */
#[test]
fn a_tree_falls_as_a_trunk_and_a_crown() {
    let tree = Tree { roots: 0.0, ..Tree::new(TREE, STANDS, 12.0, 0.4, 2.6, 7) };
    let mut world = seen_from_afar(whole(Arc::new(Rolling::new(1, 0.0)), Trees::Listed(vec![tree])), Material::Leaves, 1);
    assert_eq!(world.awake.len(), 1 + 2);
    free(&mut world);
    let trunk = those(&world, |p| p.material == Material::Wood)[0];
    world.blow(fixed([STANDS[0], STANDS[1] + 8.0, STANDS[2]]), [9000.0, 0.0, 0.0]);
    run(&mut world, 20.0);
    // Its top: the end of its trunk that was up.
    let particle = world.particle(trunk);
    let top = metres(moved(particle.pos, apply(&matrix(particle.turn), [0.0, particle.half[1], 0.0])));
    let [along, up, across] = [0, 1, 2].map(|k| top[k] - STANDS[k]);
    assert!(
        along > 8.0 && up > 1.0 && up < 5.0 && across.abs() < 1.0,
        "it fell over: its top {along:.2} m along, {up:.2} up, {across:.2} across"
    );
    assert_eq!(world.awake.len(), 1, "and sleeps");
}

/**
 * A post woken: it sways, and sleeps; then felled, and asleep where it
 * fell. Each time the eye is taken away till it is merged, and brought
 * back till it is split again: its particles lie where they lay, and far
 * off it is fewer particles, as heavy, its centre of mass where it was.
 * Swayed, it is one particle again; fallen, as few as what broke lets it be.
 */
#[test]
fn moved_matter_merged_and_split_again_lies_where_it_lay() {
    let post = Tree { roots: 0.0, ..Tree::new(TREE, STANDS, 4.0, 0.45, 0.0, 7) };
    let (near, far) = ([STANDS[0] + 3.0, STANDS[1] + 1.7, STANDS[2]], [BASE + 700.0, BASE + 50.0, BASE]);
    let mut world = World::new(whole(Arc::new(Rolling::new(1, 0.0)), Trees::Listed(vec![post])), near);
    world.flying = true;
    while world.refine(near, usize::MAX) > 0 {}
    // Its particles: the wood there is, as far off it is of the square it stands in.
    let its = |world: &World| those(world, |p| p.material == Material::Wood);
    let sleeps = |world: &mut World| {
        for _ in 0..20 * 60 {
            world.step(1.0 / 60.0, 10);
            if world.awake.len() == 1 {
                break;
            }
        }
        assert_eq!(world.awake.len(), 1, "it sleeps");
    };
    // Where each lies, by its node's way down; how heavy all are, and where their centre of mass is.
    let lay = |world: &World| -> (crate::Map<u64, crate::Pos>, f64, [f64; 3]) {
        let all = its(world).into_iter().map(|p| world.particle(p));
        let all: Vec<_> = all.map(|p| (world.nodes[p.node as usize].path, p.pos, world.nodes[p.node as usize].matter.mass)).collect();
        let mass: f64 = all.iter().map(|a| a.2).sum();
        let centre = [0, 1, 2].map(|k| all.iter().map(|a| metres(a.1)[k] * a.2).sum::<f64>() / mass);
        (all.iter().map(|a| (a.0, a.1)).collect(), mass, centre)
    };
    // The eye away and back: how many particles it was far off, and how far its particles lie from where they lay.
    let away_and_back = |world: &mut World, what: &str| -> usize {
        let (before, mass, centre) = lay(world);
        while world.refine(far, usize::MAX) > 0 {}
        let (few, far_mass, far_centre) = lay(world);
        let off = (0..3).map(|k| (far_centre[k] - centre[k]).powi(2)).sum::<f64>().sqrt();
        // What is left split far off is what broke.
        let split = world.nodes.iter().filter(|n| n.matter.thing == TREE && n.children.is_some());
        assert!(split.clone().all(|n| n.pinned), "all of it not broken is merged");
        let broken = split.count();
        while world.refine(near, usize::MAX) > 0 {}
        let (after, ..) = lay(world);
        assert_eq!(after.len(), before.len(), "it is split again");
        let moved = before.iter().map(|(path, was)| f64::from(crate::turn::length(delta(after[path], *was)))).fold(0.0, f64::max);
        eprint!("{what}: {} particles, far off {} ({broken} nodes broken); ", before.len(), few.len());
        eprintln!(
            "as heavy within {:.0e}, its centre of mass {off:.4} m off; back, they lie within {moved:.4} m of where they lay",
            (far_mass / mass - 1.0).abs()
        );
        assert!((far_mass / mass - 1.0).abs() < 1e-9 && off < 0.01, "as heavy, and where it was");
        assert!(moved < crate::lod::TOGETHER, "they lie where they lay: {moved:.4} m off");
        assert_eq!(world.awake.len(), 1, "and sleep on");
        few.len()
    };
    world.wake(its(&world)[0], u32::MAX);
    sleeps(&mut world);
    assert_eq!(away_and_back(&mut world, "swayed"), 1, "one particle again");
    // Freed from the ground and struck, it topples.
    world.wake(its(&world)[0], u32::MAX);
    assert_eq!(world.awake.len(), 1 + its(&world).len(), "all of it wakes again");
    free(&mut world);
    world.blow(fixed([STANDS[0], STANDS[1] + 3.0, STANDS[2]]), [2500.0, 0.0, 0.0]);
    sleeps(&mut world);
    let top = its(&world).iter().map(|&p| metres(world.particle(p).pos)[1]).fold(f64::MIN, f64::max);
    assert!(top < STANDS[1] + 1.5, "it fell: its top {:.2} m up", top - STANDS[1]);
    let all = its(&world).len();
    assert!(away_and_back(&mut world, "fallen") * 2 < all, "fewer particles far off");
}

/** A block of wood on flat ground at STANDS, so many sites wide, high and deep: one thing, held together where its sites touch, and to nothing else. */
#[derive(Clone, Copy)]
struct Block([i64; 3]);

impl Shape for Block {
    fn frame(&self) -> Frame {
        let half = |k: usize| self.0[k] as f64 * FINEST / 2.0;
        Frame { origin: [STANDS[0] - half(0), STANDS[1], STANDS[2] - half(2)], yaw: 0.0 }
    }
    fn extent(&self) -> ([i64; 3], [i64; 3]) {
        ([0; 3], self.0)
    }
    fn at(&self, _: [i64; 3]) -> Option<Material> {
        Some(Material::Wood)
    }
    fn thing(&self) -> u32 {
        TREE
    }
    fn holds(&self, mine: &Matter, other: &Matter) -> bool {
        other.thing == mine.thing
    }
}

impl Scatter for Block {
    fn things(&self, [x0, z0, x1, z1]: [f64; 4]) -> Vec<Arc<dyn Piece>> {
        let here = STANDS[0] >= x0 && STANDS[0] < x1 && STANDS[2] >= z0 && STANDS[2] < z1;
        here.then(|| Arc::new(Thing(Arc::new(*self))) as Arc<dyn Piece>).into_iter().collect()
    }
    fn finest(&self) -> f64 {
        16.0
    }
}

/** How a block is set moving: how fast along, how fast turning, and about what point. */
type Kick = [[f64; 3]; 3];

/**
 * A block set moving, as one particle or split to its finest: at `along`
 * (m/s), and turning at `turning` (rad/s) about the point `about` (m from
 * the middle of its foot). Where its middle and the middle of its top
 * are, from the middle of its foot as it stood, each sixtieth of a second
 * for `seconds`.
 */
fn kicked(block: Block, fine: bool, [along, turning, about]: Kick, seconds: f64) -> Vec<[[f64; 3]; 2]> {
    let ground = crate::ground::layer(Arc::new(Rolling::new(1, 0.0)), crate::ground::Layer::Ground);
    let root = Many(ground.into_iter().chain(Region::root(Arc::new(block))).collect());
    let mut world = seen_from_afar(Arc::new(root), Material::Wood, if fine { u32::MAX } else { 0 });
    let its = those(&world, |p| thing(&world, p) == TREE);
    let high = block.0[1] as f64 * FINEST;
    // A point of it, carried by a particle that holds it, in its frame.
    let held = |up: f64| -> (u32, [f32; 3]) {
        let point = fixed([STANDS[0], STANDS[1] + up, STANDS[2]]);
        let holds = |p: &&u32| outside(delta(point, world.particle(**p).pos), world.particle(**p).half) < 0.01;
        let p = *its.iter().find(holds).expect("held");
        (p, delta(point, world.particle(p).pos))
    };
    let marks = [held(high / 2.0), held(high - FINEST / 2.0)];
    for &p in &its {
        let particle = world.particle_mut(p);
        let r = [0, 1, 2].map(|k| metres(particle.pos)[k] - STANDS[k] - about[k]);
        let swept = [turning[1] * r[2] - turning[2] * r[1], turning[2] * r[0] - turning[0] * r[2], turning[0] * r[1] - turning[1] * r[0]];
        (particle.vel, particle.spin) = ([0, 1, 2].map(|k| (along[k] + swept[k]) as f32), turning.map(|t| t as f32));
    }
    let mut track = Vec::new();
    for _ in 0..(seconds * 60.0) as usize {
        world.step(1.0 / 60.0, 10);
        track.push(marks.map(|(p, arm)| {
            let particle = world.particle(p);
            let at = metres(moved(particle.pos, apply(&matrix(particle.turn), arm)));
            [0, 1, 2].map(|k| at[k] - STANDS[k])
        }));
    }
    track
}

/**
 * What moves coarsely moves as it should, and as its parts do: a block of
 * wood, as one particle and split to its finest, a hundred or so, in
 * cases each with an answer worked out by hand. Within 3% of it; but that
 * toppled, a block of many particles lies 4.6% far, which is not checked
 * of it (README.md).
 */
#[test]
fn a_block_moves_as_it_should() {
    let (pole, slab, still) = (Block([3, 12, 3]), Block([8, 2, 8]), [0.0; 3]);
    let (wide, high, g) = (0.75f64, 3.0f64, 9.81);
    // Toppled over an edge of its foot, turning about it: when it lies, by the angle of its middle from over that edge, stepped finely.
    let reach = (wide * wide + high * high).sqrt() / 2.0;
    let (lying, mut angle, mut rate, mut lies) = (std::f64::consts::FRAC_PI_2 - (wide / high).atan(), -(wide / high).atan(), 1.0, 0.0);
    while angle < lying {
        rate += 3.0 * g / (4.0 * reach) * angle.sin() * 1e-5;
        (angle, lies) = (angle + rate * 1e-5, lies + 1e-5);
    }
    type Track = [[[f64; 3]; 2]];
    // What is asked of a block's track: what, the answer by hand, how it is read off, and whether it holds of many particles too.
    type Asked = (&'static str, f64, fn(&Track) -> f64, bool);
    type Case = (Block, Kick, f64, Vec<Asked>);
    let cases: [Case; 4] = [
        (
            pole,
            [[0.0, 5.0, 0.0], still, still],
            2.0,
            vec![
                (
                    "thrown up at 5 m/s, how high it goes, m",
                    25.0 / (2.0 * g),
                    |t| t.iter().map(|m| m[0][1]).fold(f64::MIN, f64::max) - 1.5,
                    true,
                ),
                (
                    "and when it is down again, s",
                    10.0 / g,
                    |t| (t.iter().skip(20).position(|m| m[0][1] < 1.505).expect("down") + 21) as f64 / 60.0,
                    true,
                ),
            ],
        ),
        (
            pole,
            [[0.0, 6.0, 0.0], [0.0, 0.0, -2.0], [0.0, 1.5, 0.0]],
            0.5,
            vec![(
                "thrown up turning at 2 rad/s, how far it has turned in 0.5 s, rad",
                1.0,
                |t| (t[29][1][0] - t[29][0][0]).atan2(t[29][1][1] - t[29][0][1]),
                true,
            )],
        ),
        (
            slab,
            [[3.0, 0.0, 0.0], still, still],
            4.0,
            vec![("sliding at 3 m/s, how far it goes, m", 9.0 / (2.0 * 0.6 * g), |t| t[t.len() - 1][0][0], true)],
        ),
        (
            pole,
            [still, [0.0, 0.0, -1.0], [0.375, 0.0, 0.0]],
            5.0,
            vec![
                (
                    "toppled over an edge at 1 rad/s, when it lies, s",
                    lies,
                    |t| (t.iter().position(|m| m[0][1] < 0.425).expect("lies") + 1) as f64 / 60.0,
                    true,
                ),
                ("and where its middle lies, m", 1.875, |t| t[t.len() - 1][0][0], false),
            ],
        ),
    ];
    for (block, kick, seconds, asked) in cases {
        let (one, many) = (kicked(block, false, kick, seconds), kicked(block, true, kick, seconds));
        for (what, should, measured, of_many) in asked {
            let (one, many) = (measured(&one), measured(&many));
            eprintln!("{what}: by hand {should:.3}, one particle {one:.3}, to its finest {many:.3}");
            assert!((one / should - 1.0).abs() < 0.03, "{what}: one particle {one:.3} for {should:.3}");
            assert!(!of_many || (many / should - 1.0).abs() < 0.03, "{what}: to its finest {many:.3} for {should:.3}");
        }
    }
}

/**
 * Matter in motion, split and merged, goes on as it went: a block thrown
 * up turning, split to its finest in flight, and merged again. Its
 * momentum, its angular momentum about its centre of mass, and its energy
 * of motion are what they were, each time.
 */
#[test]
fn moving_matter_split_and_merged_goes_on_as_it_went() {
    let ground = crate::ground::layer(Arc::new(Rolling::new(1, 0.0)), crate::ground::Layer::Ground);
    let root = Many(ground.into_iter().chain(Region::root(Arc::new(Block([3, 12, 3])))).collect());
    let mut world = seen_from_afar(Arc::new(root), Material::Wood, 0);
    let moving = |world: &World| -> Vec<u32> { world.awake.iter().copied().filter(|&p| p != world.player).collect() };
    let block = moving(&world)[0];
    (world.particle_mut(block).vel, world.particle_mut(block).spin) = ([1.0, 9.0, 0.5], [0.3, 0.2, -2.0]);
    // How it goes: how many particles, how fast their centre of mass (as heavy, their momentum), their angular momentum about it, their energy of motion.
    let goes = |world: &World| -> (usize, [f32; 3], [f32; 3], f32) {
        let all = moving(world);
        let going = world.going(&all);
        (all.len(), going.vel, going.turning, all.iter().map(|&p| motion(world, p)).sum())
    };
    // How far `b` is off `a`, of how large `a` is.
    let off = |a: [f32; 3], b: [f32; 3]| crate::turn::length(sub(a, b)) / crate::turn::length(a);
    let (near, far) = ([STANDS[0] + 3.0, STANDS[1] + 1.7, STANDS[2]], [BASE + 700.0, BASE + 50.0, BASE]);
    run(&mut world, 0.2);
    let whole = goes(&world);
    while world.refine(near, usize::MAX) > 0 {}
    let split = goes(&world);
    assert!(whole.0 == 1 && split.0 > 100, "split in flight: {} particles of {}", split.0, whole.0);
    let (momentum, turning, energy) = (off(whole.1, split.1), off(whole.2, split.2), (split.3 / whole.3 - 1.0).abs());
    eprintln!(
        "split in flight, {} particles: momentum off by {momentum:.1e}, angular momentum {turning:.1e}, energy {energy:.1e}",
        split.0
    );
    assert!(momentum < 1e-4 && turning < 1e-4 && energy < 1e-4, "split, it goes on as it went");
    run(&mut world, 0.2);
    let flown = goes(&world);
    while world.refine(far, usize::MAX) > 0 {}
    let merged = goes(&world);
    assert_eq!(merged.0, 1, "merged in flight");
    let (momentum, turning, energy) = (off(flown.1, merged.1), off(flown.2, merged.2), merged.3 / flown.3 - 1.0);
    eprintln!("merged in flight: momentum off by {momentum:.1e}, angular momentum {turning:.1e}, energy {energy:.1e}");
    // Its parts' motion past each other, bonds giving, is lost: no more.
    assert!(momentum < 1e-4 && turning < 1e-3 && energy <= 1e-4 && energy > -1e-2, "merged, it goes on as it went");
}

/** The energy of `p`'s motion, J: going, and turning. */
fn motion(world: &World, p: u32) -> f32 {
    let particle = world.particle(p);
    let own = apply(&about(&matrix(particle.turn), &world.inertia(p)), particle.spin);
    (particle.mass * dot(particle.vel, particle.vel) + dot(particle.spin, own)) / 2.0
}

/** The energy of what is awake, J: of its motion, and of its height over the ground. */
fn energy(world: &World) -> f64 {
    let moving = world.awake.iter().filter(|&&p| p != world.player);
    moving
        .map(|&p| f64::from(motion(world, p)) + f64::from(world.particle(p).mass) * 9.81 * (metres(world.particle(p).pos)[1] - STANDS[1]))
        .sum()
}

/**
 * A post struck hard at its top: it falls and lies, most of its bonds whole, and no
 * energy is made. It flew apart, its pieces at 50 m/s (README.md).
 */
#[test]
fn a_post_struck_hard_lies_and_makes_no_energy() {
    let ground = crate::ground::layer(Arc::new(Rolling::new(1, 0.0)), crate::ground::Layer::Ground);
    let root = Many(ground.into_iter().chain(Region::root(Arc::new(Block([4, 16, 4])))).collect());
    let mut world = seen_from_afar(Arc::new(root), Material::Wood, u32::MAX);
    let its = those(&world, |p| thing(&world, p) == TREE);
    for &p in &its {
        if metres(world.particle(p).pos)[1] > STANDS[1] + 2.5 {
            world.particle_mut(p).vel = [10.0, 0.0, 0.0];
        }
    }
    let (bonds, struck) = (world.bond_count(), energy(&world));
    let (mut most, mut fastest) = (struck, 0.0f32);
    for _ in 0..4 * 60 {
        world.step(1.0 / 60.0, 10);
        world.wake_struck();
        most = most.max(energy(&world));
        fastest = its.iter().map(|&p| crate::turn::length(world.particle(p).vel)).fold(fastest, f32::max);
    }
    let high = its.iter().map(|&p| metres(world.particle(p).pos)[1] - STANDS[1]).fold(f64::MIN, f64::max);
    let low = its.iter().map(|&p| metres(world.particle(p).pos)[1] - STANDS[1]).fold(f64::MAX, f64::min);
    let broken = bonds.saturating_sub(world.bond_count());
    eprint!("struck, {struck:.0} J: at most {most:.0} J, its fastest {fastest:.1} m/s; {broken} of {bonds} bonds broken; ");
    eprintln!("it lies from {low:.3} m up to {high:.3}");
    assert!(high < 1.5 && low > 0.1, "it lies on the ground: from {low:.3} m up to {high:.3}");
    assert!(most < struck * 1.1 && fastest < 20.0, "no energy is made: {most:.0} J of {struck:.0}, {fastest:.1} m/s");
    assert!(broken * 4 < bonds, "most of its bonds hold: {broken} of {bonds} broken");
}

/** All the heat in matter, in heat's units. */
fn held(world: &World) -> i64 {
    world.particles.iter().flatten().map(|p| p.heat).sum()
}

/** Heat is kept: what there is in matter is what was made, less what was lost, to the unit; burning, passed on, split and merged. */
#[test]
fn heat_is_kept_and_a_nodes_is_its_parts() {
    let mut world = post();
    let kept = |world: &World, when: &str| assert_eq!(held(world), world.made - world.lost, "heat is kept, {when}");
    let wood = those(&world, |p| thing(&world, p) == ID && metres(p.pos)[1] > BASE + 1.0)[0];
    assert!(world.kindle(wood));
    let (set, weighed) = (world.made, world.nodes[0].matter.mass);
    for _ in 0..20 * 60 {
        world.warm(1.0 / 60.0);
        kept(&world, "passed on");
    }
    let warm = world.particles.iter().flatten().filter(|p| p.heat != 0).count();
    let burnt = weighed - world.nodes[0].matter.mass;
    eprintln!(
        "a post set on fire, 20 s: {warm} particles hold heat, {burnt:.1} kg burnt, {:.0} MJ made, {:.2} lost",
        (world.made - set) as f64 / 1e9,
        world.lost as f64 / 1e9
    );
    assert!(warm > 50 && burnt > 1.0 && world.lost > 0, "it burns, and heat goes on");
    let before = held(&world);
    while world.refine([-1e5; 3], usize::MAX) > 0 {}
    assert!(world.count() < 100, "merged");
    assert_eq!(held(&world), before, "merged, a node's heat is its parts'");
    assert!((weighed - burnt - world.nodes[0].matter.mass).abs() < 1e-6 * burnt, "and it is as much lighter");
    while world.refine(EYE, usize::MAX) > 0 {}
    assert_eq!(held(&world), before, "and split again");
    kept(&world, "split and merged");
}

/**
 * Heat goes as far through coarse matter as through fine: a beam of
 * wood, 1 m by 1 m by 12, as 8 particles, as 32 and as its 768 sites, the
 * same 1.5 m of its end warmed by 200 K, too little to burn. How much of
 * that heat its wood still holds, and how far along the beam the middle
 * of it is, after as long (README.md).
 */
#[test]
fn heat_goes_as_far_through_coarse_matter_as_through_fine() {
    let beam = Block([4, 4, 48]);
    let along = |p: &crate::Particle| metres(p.pos)[2] - STANDS[2] + 6.0;
    let goes = |parts: u32| -> Vec<(usize, f64, f64)> {
        let ground = crate::ground::layer(Arc::new(Rolling::new(1, 0.0)), crate::ground::Layer::Ground);
        let root = Many(ground.into_iter().chain(Region::root(Arc::new(beam))).collect());
        let mut world = seen_from_afar(Arc::new(root), Material::Wood, parts);
        let its = those(&world, |p| thing(&world, p) == TREE);
        for &p in &its {
            if along(world.particle(p)) < 1.5 {
                world.heat(p, 200.0);
            }
        }
        let given = world.made as f64;
        let mut after = Vec::new();
        for step in 1..=3600 {
            world.warm(2.0);
            if [600, 1800, 3600].contains(&step) {
                let held: f64 = its.iter().map(|&p| world.particle(p).heat as f64).sum();
                let middle = its.iter().map(|&p| world.particle(p).heat as f64 * along(world.particle(p))).sum::<f64>() / held;
                after.push((its.len(), held / given, middle));
            }
        }
        assert_eq!(held(&world), world.made - world.lost, "heat is kept");
        after
    };
    let (coarse, middling, fine) = (goes(4), goes(6), goes(u32::MAX));
    for (k, minutes) in [20, 60, 120].into_iter().enumerate() {
        for (n, held, middle) in [coarse[k], middling[k], fine[k]] {
            eprintln!(
                "a beam warmed at its end, after {minutes} min, as {n} particles: its wood holds {held:.3} of the heat, its middle {middle:.2} m along"
            );
        }
        let (c, f) = (coarse[k], fine[k]);
        assert!((c.1 / f.1 - 1.0).abs() < 0.1 && (c.2 - f.2).abs() < 0.3, "coarse as fine, after {minutes} min");
    }
}

/**
 * A fire set in a wood, seen near and seen from far: the forest's tree
 * nearest where one stands, kindled where it is struck a metre up, the
 * eye by it, 150 m off, and 700. How much has burnt, and how far from the
 * tree's foot the farthest ash lies, after as long. They do not agree,
 * and are not made to (README.md). Checked: seen by it, the fire spreads
 * from the site lit to a hundred times as much; and heat is kept.
 */
#[test]
fn a_fire_set_in_a_wood_burns_seen_near_and_from_far() {
    let (_, at) = crate::forest::world(1);
    let tree = crate::forest::forest(1).nearest(at[0], at[2]).expect("a tree");
    let [x, y, z] = tree.base;
    for (seen, eye) in [("by it", [x, y + 2.0, z]), ("150 m off", [x + 150.0, y + 20.0, z]), ("700 m off", [x + 700.0, y + 50.0, z])] {
        let mut world = forest_at(&[eye]);
        let struck = fixed([x, y + 1.0, z]);
        let burns = those(&world, |p| p.material.props().kindles.is_finite());
        let far = |world: &World, p: u32| f64::from(outside(delta(struck, world.particle(p).pos), world.particle(p).half));
        let lit = *burns.iter().min_by(|&&a, &&b| far(&world, a).total_cmp(&far(&world, b))).expect("what burns");
        let (weighed, set) = (world.nodes[0].matter.mass, f64::from(world.particle(lit).mass));
        world.kindle(lit);
        for step in 1..=600 {
            world.warm(1.0);
            if [60, 180, 600].contains(&step) {
                let ash = those(&world, |p| p.material == Material::Ash);
                let reach = ash.iter().map(|&p| far(&world, p) + f64::from(world.particle(p).half[0])).fold(0.0, f64::max);
                let burnt = weighed - world.nodes[0].matter.mass;
                eprintln!(
                    "a fire set in a wood, seen {seen} (what was lit {set:.0} kg), after {} s: {burnt:.0} kg burnt, ash {reach:.1} m from the tree's foot at most, in {} particles",
                    step,
                    ash.len()
                );
            }
        }
        let burnt = weighed - world.nodes[0].matter.mass;
        assert!(
            burnt > if seen == "by it" { 100.0 * set } else { 0.8 * set },
            "what was lit burns, and from a site the fire spreads: {burnt:.0} kg"
        );
        assert_eq!(held(&world), world.made - world.lost, "heat is kept");
    }
}
