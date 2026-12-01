//! The world of particles: places exact far away; the contract its
//! generators keep (a node is what its way down makes it, its parts weigh
//! what it does, as its generator estimated near enough); a post that
//! stands and falls once cut, a tree woken that stands and wakes whole
//! again, and falls the same on any number of threads; a tree that falls
//! as its first parts, a trunk and a crown; a post moved, merged far off
//! and split again where it lay; a block that moves as worked out by hand,
//! and split and merged in flight goes on as it went; a post struck hard
//! that lies; what is held kept, heat that goes as far through coarse
//! matter as through fine, and a fire seen near and from far; and, left
//! out as they take minutes, what a step costs as things of growing size
//! are felled, a tree felled in the window as its log says, and a beam
//! held at one end, stiff and soft.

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
        world.recut(1.0 / 60.0);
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
    world.wake(q as u32);
    assert_eq!((world.awake.len(), of_post(&world).len()), (2, 1), "woken, it is one particle");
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

/** Where the particles of the thing `id` lie, and of what they are, by their nodes' ways down. */
fn lie(world: &World, id: u32) -> crate::Map<u64, (Material, [f64; 3])> {
    let of = world.particles.iter().flatten().filter(|p| thing(world, p) == id);
    of.map(|p| (world.nodes[p.node as usize].path, (p.material, metres(p.pos)))).collect()
}

/** How far the particles of `before` have gone at most, in `after`: those `of` holds of. */
fn gone(
    before: &crate::Map<u64, (Material, [f64; 3])>,
    after: &crate::Map<u64, (Material, [f64; 3])>,
    of: impl Fn(Material) -> bool,
) -> f64 {
    let moved = before.iter().filter(|(_, a)| of(a.0)).map(|(path, (_, a))| {
        let (_, b) = after.get(path).expect("none of it broke off");
        (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
    });
    moved.fold(0.0, f64::max)
}

/**
 * A tree woken, as its finest particles and as coarse as it holds
 * together, a trunk and a crown: it stands as it was generated, and
 * sleeps; seen again, its particles lie where they lay.
 */
#[test]
fn a_tree_woken_stands_as_it_was_generated() {
    let (_, at) = crate::forest::world(1);
    let tree = crate::forest::forest(1).nearest(at[0], at[2]).expect("a tree");
    let eyes = [at, [tree.base[0], tree.base[1] + 2.0, tree.base[2]]];
    for finest in [true, false] {
        let mut world = forest_at(&eyes);
        world.finest = finest;
        let wood = |world: &World| those(world, |p| thing(world, p) == tree.id && p.material == Material::Wood)[0];
        let before = lie(&world, tree.id);
        assert!(before.len() > 1000, "all of it seen: {}", before.len());
        world.wake(wood(&world));
        let woken = world.awake.len() - 1;
        assert!(if finest { woken == before.len() } else { woken * 10 < before.len() }, "all of it woken: {woken} particles");
        // Settling, it sways a while.
        run(&mut world, 16.0);
        assert_eq!(world.awake.len(), 1, "and it sleeps again");
        while world.refine(eyes[1], usize::MAX) > 0 {}
        let after = lie(&world, tree.id);
        assert_eq!(before.len(), after.len(), "none of it broke off");
        let (trunk, leaves) = (gone(&before, &after, |m| m == Material::Wood), gone(&before, &after, |m| m == Material::Leaves));
        // Born with its bonds at rest, it sags under its weight once woken: a
        // little; a clump of leaves at its crown's edge, held by an edge, hangs.
        eprintln!("a tree woken as {woken} particles: its wood moved {trunk:.4} m at most, its leaves {leaves:.4}");
        assert!(trunk < 0.05, "its trunk stands: {trunk:.3} m");
        assert!(leaves < 1.0, "its leaves hang: {leaves:.3} m");
        // Woken again, its hanging leaves too: one asleep would be fixed, holding it up. (As fewer
        // particles, clumps that hung by an edge came off: those are of it no longer.)
        world.wake(wood(&world));
        let awake = world.particles.iter().flatten().filter(|p| thing(&world, p) == tree.id && p.awake).count();
        assert!(if finest { awake == after.len() } else { awake > 0 }, "all of it wakes again: {awake} of {}", after.len());
    }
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
    assert!(one.len() > 10, "it moves: {}", one.len());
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

/**
 * Wakes the thing `id` in the valley seen from `eye`, all of it, as its
 * finest particles and as coarse as it holds together, and checks it
 * stands as it was, within `most` as its finest, then sleeps.
 */
fn stands(eye: [f64; 3], id: u32, most: f64) {
    for finest in [true, false] {
        let mut world = valley_at(&[eye]);
        world.finest = finest;
        let before = lie(&world, id);
        assert!(before.len() > 1000, "all of it seen: {}", before.len());
        world.wake(those(&world, |p| thing(&world, p) == id)[0]);
        let (woken, bonds) = (world.awake.len() - 1, world.bond_count());
        run(&mut world, 8.0);
        assert_eq!(world.awake.len(), 1, "and sleeps again");
        while world.refine(eye, usize::MAX) > 0 {}
        let moved = gone(&before, &lie(&world, id), |_| true);
        eprintln!("a thing woken, {} particles, as {woken}, {bonds} bonds: moved {moved:.4} m at most", before.len());
        assert!(moved < most, "it stands: moved {moved:.3} m");
    }
}

#[test]
fn a_house_woken_stands_as_it_was_built() {
    let valley = crate::valley::Valley::new(1);
    let house = valley.houses.iter().find(|h| h.wall > 5.0 && h.tower.is_none()).expect("a house of two storeys");
    let [x, y, z] = house.frame.origin;
    // Its floor and roof sag by centimetres: groups take a bond to be no stiffer than an iteration does (README.md).
    stands([x, y + 2.0, z], house.id, 0.04);
}

#[test]
fn the_bridge_woken_stands_as_it_was_built() {
    let valley = crate::valley::Valley::new(1);
    let [x, y, z] = valley.bridge.frame.origin;
    // Its middle too, many bonds from its ends: groups carry it (sim/coarse.rs), sagging.
    stands([x, y + 2.0, z], valley.bridge.id, 0.07);
}

/**
 * What a post's bonds are read to carry through a level, of what stands over it, is about as much whether
 * substeps are long or short: what a limit on how hard rests on. Not all of it: the reading is what the
 * particles' own iteration closes, after their groups have moved them (README.md, too stiff to resolve).
 */
#[test]
fn a_posts_bonds_carry_what_stands_on_them() {
    for substeps in [5, 10, 20] {
        let mut world = post();
        let q = world.particles.iter().position(|p| p.as_ref().is_some_and(|p| thing(&world, p) == ID)).expect("the post");
        world.finest = true;
        world.wake(q as u32);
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
            assert!(carried > 0.5 && carried < 0.9, "about as much, whatever the substep: {carried}");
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
 * particle, of `material`: split no deeper under it than `parts`, asleep.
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
    let (depth, mut nodes) = (world.depth(n).saturating_add(parts), vec![n]);
    while let Some(n) = nodes.pop() {
        if world.depth(n) < depth && world.nodes[n as usize].piece.divisible() {
            world.split(n);
            nodes.extend(world.nodes[n as usize].children.clone().expect("split"));
        }
    }
    world
}

/** Wakes the thing at STANDS in `world`: as its finest particles, if `finest`, and kept so; else as coarse as it holds together. */
fn woken(mut world: World, finest: bool) -> World {
    world.finest = finest;
    world.wake(those(&world, |p| thing(&world, p) == TREE)[0]);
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

/**
 * Woken as a trunk and a crown, two particles, a tree struck falls over
 * the way it was struck, lies on its crown, and sleeps. Its crown, a box
 * mostly empty, is split where it meets the ground, and its trunk where
 * it meets its leaves: its top lies within three metres of the way it was
 * struck, for one; and within a minute its trunk sleeps, and all but a
 * few of its leaves, where all of it slept within twenty seconds.
 */
#[test]
fn a_tree_falls_as_a_trunk_and_a_crown() {
    let tree = Tree { roots: 0.0, ..Tree::new(TREE, STANDS, 12.0, 0.4, 2.6, 7) };
    let mut world = woken(seen_from_afar(whole(Arc::new(Rolling::new(1, 0.0)), Trees::Listed(vec![tree])), Material::Leaves, 1), false);
    assert_eq!(world.awake.len(), 1 + 2);
    free(&mut world);
    world.blow(fixed([STANDS[0], STANDS[1] + 8.0, STANDS[2]]), [9000.0, 0.0, 0.0]);
    run(&mut world, 20.0);
    // Its top: the end of its trunk that was up, of its wood's ends the one farthest along.
    let ends = those(&world, |p| p.material == Material::Wood).into_iter().flat_map(|p| {
        let particle = world.particle(p);
        [-1.0, 1.0].map(|up| metres(moved(particle.pos, apply(&matrix(particle.turn), [0.0, up * particle.half[1], 0.0]))))
    });
    let top = ends.max_by(|a, b| a[0].total_cmp(&b[0])).expect("its trunk");
    let [along, up, across] = [0, 1, 2].map(|k| top[k] - STANDS[k]);
    eprintln!(
        "a tree fallen as a trunk and a crown: its top {along:.2} m along, {up:.2} up, {across:.2} across; {} particles",
        those(&world, |p| thing(&world, p) == TREE).len()
    );
    assert!(
        along > 8.0 && up > 1.0 && up < 5.0 && across.abs() < 4.0,
        "it fell over: its top {along:.2} m along, {up:.2} up, {across:.2} across"
    );
    // Its leaves, as fine where they lie on the ground as they are, tremble a while, and a few on.
    run(&mut world, 40.0);
    let (awake, all) = (world.awake.len() - 1, those(&world, |p| thing(&world, p) == TREE).len());
    let wood = world.awake.iter().filter(|&&p| world.particle(p).material == Material::Wood).count();
    eprintln!("after a minute {awake} of its {all} particles are awake, {wood} of them wood");
    assert!(wood == 0 && awake * 20 < all, "and sleeps, but for a few leaves: {awake} awake of {all}, {wood} of them wood");
}

/**
 * A post woken: it sways, and sleeps; then felled, and asleep where it
 * fell. Each time the eye is taken away till it is merged, and brought
 * back till it is split again: its particles lie where they lay, and far
 * off it is fewer particles, as heavy, its centre of mass where it was.
 * Swayed, it is one particle again; fallen, as few as what broke lets it be.
 * As its finest particles, and as coarse as it holds together.
 */
#[test]
fn moved_matter_merged_and_split_again_lies_where_it_lay() {
    for finest in [true, false] {
        let post = Tree { roots: 0.0, ..Tree::new(TREE, STANDS, 4.0, 0.45, 0.0, 7) };
        let (near, far) = ([STANDS[0] + 3.0, STANDS[1] + 1.7, STANDS[2]], [BASE + 700.0, BASE + 50.0, BASE]);
        let mut world = World::new(whole(Arc::new(Rolling::new(1, 0.0)), Trees::Listed(vec![post])), near);
        (world.flying, world.finest) = (true, finest);
        while world.refine(near, usize::MAX) > 0 {}
        // Its particles: the wood there is, as far off it is of the square it stands in.
        let its = |world: &World| those(world, |p| p.material == Material::Wood);
        // Till it sleeps; then seen again, as fine as the eye has it.
        let sleeps = |world: &mut World| {
            for _ in 0..20 * 60 {
                world.step(1.0 / 60.0, 10);
                world.recut(1.0 / 60.0);
                if world.awake.len() == 1 {
                    break;
                }
            }
            assert_eq!(world.awake.len(), 1, "it sleeps");
            while world.refine(near, usize::MAX) > 0 {}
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
        world.wake(its(&world)[0]);
        eprint!("woken as {} particles, ", world.awake.len() - 1);
        sleeps(&mut world);
        assert_eq!(away_and_back(&mut world, "swayed"), 1, "one particle again");
        // Freed from the ground and struck, it topples.
        world.wake(its(&world)[0]);
        assert!(its(&world).iter().all(|&p| world.particle(p).awake), "all of it wakes again");
        free(&mut world);
        world.blow(fixed([STANDS[0], STANDS[1] + 3.0, STANDS[2]]), [2500.0, 0.0, 0.0]);
        sleeps(&mut world);
        let top = its(&world).iter().map(|&p| metres(world.particle(p).pos)[1]).fold(f64::MIN, f64::max);
        assert!(top < STANDS[1] + 1.5, "it fell: its top {:.2} m up", top - STANDS[1]);
        let all = its(&world).len();
        assert!(away_and_back(&mut world, "fallen") * 2 < all, "fewer particles far off");
    }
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
    let mut world = woken(seen_from_afar(Arc::new(root), Material::Wood, 0), fine);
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
 * cases each with an answer worked out by hand. Within 3% of it; but a
 * block of many particles slides 5.0% far, and toppled lies 6.4% far,
 * which are not checked of it (README.md).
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
            vec![("sliding at 3 m/s, how far it goes, m", 9.0 / (2.0 * 0.6 * g), |t| t[t.len() - 1][0][0], false)],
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
    let mut world = woken(seen_from_afar(Arc::new(root), Material::Wood, 0), false);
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
    run(&mut world, 0.2);
    let whole = goes(&world);
    let node = world.particle(moving(&world)[0]).node;
    world.rend(node, |_, _| true);
    let split = goes(&world);
    assert!(whole.0 == 1 && split.0 > 100, "split in flight: {} particles of {}", split.0, whole.0);
    let (momentum, turning, energy) = (off(whole.1, split.1), off(whole.2, split.2), (split.3 / whole.3 - 1.0).abs());
    eprintln!(
        "split in flight, {} particles: momentum off by {momentum:.1e}, angular momentum {turning:.1e}, energy {energy:.1e}",
        split.0
    );
    assert!(momentum < 1e-4 && turning < 1e-4 && energy < 1e-4, "split, it goes on as it went");
    // Asked to be so fine, it stays so a while: then its parts, keeping to each other, are one again.
    run(&mut world, 0.2);
    let flown = goes(&world);
    assert_eq!(flown.0, split.0, "it stays split");
    world.now += 1.0;
    world.knit(1.0 / 60.0);
    let merged = goes(&world);
    eprintln!("merged in flight: {} particles", merged.0);
    assert!(merged.0 < 4, "merged in flight");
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

/**
 * A post struck hard at its top: it falls and lies, most of its bonds whole, and no
 * energy is made. It flew apart, its pieces at 50 m/s (README.md).
 * It stood 4 m high, and lies no higher than 2: on ground split to its
 * finest where it was struck, and woken, a piece of it lies on the rest.
 */
#[test]
fn a_post_struck_hard_lies_and_makes_no_energy() {
    let ground = crate::ground::layer(Arc::new(Rolling::new(1, 0.0)), crate::ground::Layer::Ground);
    let root = Many(ground.into_iter().chain(Region::root(Arc::new(Block([4, 16, 4])))).collect());
    let mut world = woken(seen_from_afar(Arc::new(root), Material::Wood, u32::MAX), true);
    let its = those(&world, |p| thing(&world, p) == TREE);
    for &p in &its {
        if metres(world.particle(p).pos)[1] > STANDS[1] + 2.5 {
            world.particle_mut(p).vel = [10.0, 0.0, 0.0];
        }
    }
    let (bonds, struck) = (world.bond_count(), energy_of(&world, TREE, STANDS[1]));
    let (mut most, mut fastest) = (struck, 0.0f32);
    for _ in 0..4 * 60 {
        world.step(1.0 / 60.0, 10);
        world.recut(1.0 / 60.0);
        most = most.max(energy_of(&world, TREE, STANDS[1]));
        fastest = its.iter().map(|&p| crate::turn::length(world.particle(p).vel)).fold(fastest, f32::max);
    }
    let high = its.iter().map(|&p| metres(world.particle(p).pos)[1] - STANDS[1]).fold(f64::MIN, f64::max);
    let low = its.iter().map(|&p| metres(world.particle(p).pos)[1] - STANDS[1]).fold(f64::MAX, f64::min);
    let broken = bonds.saturating_sub(world.bond_count());
    eprint!("struck, {struck:.0} J: at most {most:.0} J, its fastest {fastest:.1} m/s; {broken} of {bonds} bonds broken; ");
    eprintln!("it lies from {low:.3} m up to {high:.3}");
    assert!(high < 2.0 && low > 0.1, "it lies on the ground: from {low:.3} m up to {high:.3}");
    assert!(most < struck * 1.1 && fastest < 20.0, "no energy is made: {most:.0} J of {struck:.0}, {fastest:.1} m/s");
    assert!(broken * 4 < bonds, "most of its bonds hold: {broken} of {bonds} broken");
}

/** All the heat in matter, in heat's units. */
fn held(world: &World) -> i64 {
    world.particles.iter().flatten().map(|p| p.heat).sum()
}

/** All the matter alight and burnt out, in grams. */
fn passed(world: &World) -> i64 {
    world.particles.iter().flatten().map(|p| p.alight + p.burnt).sum()
}

/** Where the middle of all the matter alight and burnt out is, m. */
fn fire(world: &World) -> [f64; 3] {
    let all = world.particles.iter().flatten().filter(|p| p.alight + p.burnt > 0);
    let sum = all.fold([0.0; 3], |sum, p| {
        let at = metres(moved(p.pos, apply(&matrix(p.turn), p.fire)));
        [0, 1, 2].map(|k| sum[k] + at[k] * (p.alight + p.burnt) as f64)
    });
    sum.map(|s| s / passed(world) as f64)
}

/**
 * What a particle holds is kept, to the unit: the heat in matter is what
 * was made, less what was lost; the matter alight and burnt out is what
 * was set alight; burning, passed on, split and merged. And a fire merged
 * goes on, and split again is where it was.
 */
#[test]
fn what_is_held_is_kept_and_a_nodes_is_its_parts() {
    let mut world = post();
    let kept = |world: &World, when: &str| {
        assert_eq!(held(world), world.made - world.lost, "heat is kept, {when}");
        assert_eq!(passed(world), world.lit, "what is alight and burnt out is kept, {when}");
    };
    let wood = those(&world, |p| thing(&world, p) == ID && metres(p.pos)[1] > BASE + 1.0)[0];
    assert!(world.kindle(wood, world.particle(wood).pos));
    let weighed = world.nodes[0].matter.mass;
    for _ in 0..20 * 60 {
        world.warm(1.0 / 60.0);
        kept(&world, "passed on");
    }
    let (warm, alight) = (
        world.particles.iter().flatten().filter(|p| p.heat != 0).count(),
        world.particles.iter().flatten().filter(|p| p.alight > 0).count(),
    );
    let burnt = weighed - world.nodes[0].matter.mass;
    eprintln!(
        "a post set on fire, 20 s: {warm} particles hold heat, {alight} are alight, {:.1} kg set alight, {burnt:.1} kg gone, {:.0} MJ made, {:.2} lost",
        world.lit as f64 / 1e3,
        world.made as f64 / 1e9,
        world.lost as f64 / 1e9
    );
    assert!(warm > 50 && alight > 10 && burnt > 1.0 && world.lost > 0, "it burns, and heat goes on");
    // Seen from so far that it is one particle with the square it stands in: of wood still, as the post is all that stands there.
    let (heat, lit, at) = (held(&world), passed(&world), fire(&world));
    while world.refine([BASE + 700.0, BASE + 50.0, BASE], usize::MAX) > 0 {}
    assert_eq!(world.particles.iter().flatten().filter(|p| p.alight > 0).count(), 1, "merged");
    assert_eq!((held(&world), passed(&world)), (heat, lit), "merged, a node's is its parts'");
    assert!((weighed - burnt - world.nodes[0].matter.mass).abs() < 1e-6 * burnt, "and it is as much lighter");
    let far = fire(&world);
    // Merged, it burns on: as fast, about, as its parts would have.
    for _ in 0..5 * 60 {
        world.warm(1.0 / 60.0);
    }
    let on = (world.lit - lit) as f64 / 1e3;
    kept(&world, "merged, burning on");
    let (heat, lit, merged) = (held(&world), passed(&world), fire(&world));
    while world.refine(EYE, usize::MAX) > 0 {}
    assert_eq!((held(&world), passed(&world)), (heat, lit), "and split again");
    kept(&world, "split and merged");
    let off = |a: [f64; 3], b: [f64; 3]| (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt();
    let alight = world.particles.iter().flatten().filter(|p| p.alight > 0).count();
    eprintln!(
        "merged, the middle of what has passed {:.3} m off; {on:.1} kg more set alight in 5 s; split again, {:.3} m off where it was merged, {alight} particles alight",
        off(at, far),
        off(merged, fire(&world))
    );
    assert!(off(at, far) < 0.01 && off(merged, fire(&world)) < 0.25 && on > 1.0, "a fire merged goes on, and split is where it was");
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
 * eye by it, 150 m off, and 700. How much has gone up in smoke after as
 * long, how much is alight, in how many particles; how many hold heat or
 * fire, and what a step of it costs. As much is lit whatever the level,
 * and fire goes as fast through matter coarse as fine; where a wood is
 * and is not is the generator's to say, and coarse it says less
 * (README.md). Checked: seen from far, about as much has burnt after as
 * long as seen by it, within twice; and what is held is kept.
 */
#[test]
fn a_fire_set_in_a_wood_burns_seen_near_and_from_far() {
    let (_, at) = crate::forest::world(1);
    let tree = crate::forest::forest(1).nearest(at[0], at[2]).expect("a tree");
    let [x, y, z] = tree.base;
    let mut gone = Vec::new();
    for (seen, eye) in [("by it", [x, y + 2.0, z]), ("150 m off", [x + 150.0, y + 20.0, z]), ("700 m off", [x + 700.0, y + 50.0, z])] {
        let mut world = forest_at(&[eye]);
        let struck = fixed([x, y + 1.0, z]);
        let burns = those(&world, |p| p.material.props().burns > 0.0);
        let far = |world: &World, p: u32| f64::from(world.particle(p).out(struck));
        let lit = *burns.iter().min_by(|&&a, &&b| far(&world, a).total_cmp(&far(&world, b))).expect("what burns");
        let (weighed, set) = (world.nodes[0].matter.mass, f64::from(world.particle(lit).mass));
        world.kindle(lit, struck);
        let (mut spent, mut most) = (0.0, 0);
        for step in 1..=600 {
            let start = std::time::Instant::now();
            world.warm(1.0);
            spent += start.elapsed().as_secs_f64();
            most = most.max(world.hot.len());
            if [60, 180, 600].contains(&step) {
                let alight: Vec<&crate::Particle> = world.particles.iter().flatten().filter(|p| p.alight > 0).collect();
                let reach = alight.iter().map(|p| f64::from(p.out(struck))).fold(0.0, f64::max);
                eprintln!(
                    "a fire set in a wood, seen {seen} (what was struck {set:.0} kg), after {step} s: {:.0} kg gone, {:.0} kg alight in {} particles, {reach:.1} m from where it was set at most; {} hold heat or fire, {most} at most, {:.2} ms a step",
                    weighed - world.nodes[0].matter.mass,
                    alight.iter().map(|p| p.alight).sum::<i64>() as f64 / 1e3,
                    alight.len(),
                    world.hot.len(),
                    spent / step as f64 * 1000.0
                );
            }
        }
        gone.push(weighed - world.nodes[0].matter.mass);
        assert_eq!(held(&world), world.made - world.lost, "heat is kept");
        assert_eq!(passed(&world), world.lit, "what is alight and burnt out is kept");
        // The fire out and the eye gone: what is kept of it.
        let before = kept(&world);
        while world.refine([-1e5; 3], usize::MAX) > 0 {}
        eprintln!(
            "  kept: {} nodes, {} particles; the eye gone, {} nodes, {} particles",
            before[0],
            before[1],
            kept(&world)[0],
            kept(&world)[1]
        );
        assert_eq!(passed(&world), world.lit, "and merged");
    }
    assert!(gone.iter().all(|g| g / gone[0] > 0.5 && g / gone[0] < 2.0), "seen from far, about as much has burnt: {gone:?}");
}

/** What `world` holds: nodes, particles and bonds, and about how many bytes they take. */
fn kept(world: &World) -> [usize; 4] {
    let (nodes, particles, bonds) = (world.nodes.len() - world.free_nodes.len(), world.count(), world.bond_count());
    let bytes = nodes * size_of::<crate::Node>() + particles * size_of::<crate::Particle>() + bonds * (size_of::<crate::Bond>() + 8);
    [nodes, particles, bonds, bytes]
}

/** In how many pieces the thing `id` is: its particles, by what holds them to each other. */
fn pieces(world: &World, id: u32) -> usize {
    let (its, mut seen, mut pieces) = (those(world, |p| thing(world, p) == id), std::collections::HashSet::new(), 0);
    for &p in &its {
        let mut stack = vec![p];
        pieces += usize::from(!seen.contains(&p));
        while let Some(p) = stack.pop().filter(|&p| seen.insert(p)) {
            let mut with = world.bonded(p);
            if !world.particle(p).woken {
                with.extend(world.holders(p));
            }
            stack.extend(with.into_iter().filter(|&q| thing(world, world.particle(q)) == id && !seen.contains(&q)));
        }
    }
    pieces
}

/** The energy of the thing `id`, J: of its motion, and of its height over `ground`. */
fn energy_of(world: &World, id: u32, ground: f64) -> f64 {
    let its = those(world, |p| thing(world, p) == id);
    its.iter()
        .map(|&p| f64::from(motion(world, p)) + f64::from(world.particle(p).mass) * 9.81 * (metres(world.particle(p).pos)[1] - ground))
        .sum()
}

/** A thing to fell: what it is called, its mark, where it stands, where it is seen from, and how it is felled. */
type Fell<'a> = (&'a str, u32, [f64; 3], [f64; 3], &'a dyn Fn(&mut World));

/**
 * A thing felled, the eye by it: what its steps cost, and what came of
 * it. To its finest, as it was, or split by need; on so many threads, for
 * `seconds` at most, or till all sleeps. One line of the README's table.
 */
fn felled(mut world: World, (name, id, base, eye, fell): Fell, finest: bool, threads: usize, seconds: f64) -> String {
    (world.finest, world.threads) = (finest, threads);
    let sites =
        (those(&world, |p| thing(&world, p) == id).iter().map(|&p| f64::from(world.volume(p))).sum::<f64>() / FINEST.powi(3)).round();
    let before = kept(&world);
    let start = std::time::Instant::now();
    fell(&mut world);
    let waking = start.elapsed().as_secs_f64() * 1000.0;
    let woken = world.awake.len() - 1;
    let began = energy_of(&world, id, base[1]);
    let (mut most, mut sum, mut steps, mut spent, mut held, mut shifted, mut highest) = (0, 0, 0, 0.0, kept(&world), 0.0, began);
    for _ in 0..(seconds * 60.0) as usize {
        let start = std::time::Instant::now();
        world.step(1.0 / 60.0, 10);
        spent += start.elapsed().as_secs_f64();
        let energy = energy_of(&world, id, base[1]);
        let start = std::time::Instant::now();
        world.recut(1.0 / 60.0);
        spent += start.elapsed().as_secs_f64();
        shifted += (energy_of(&world, id, base[1]) - energy).abs();
        highest = energy.max(highest);
        let awake = world.awake.len() - 1;
        (most, sum, steps) = (most.max(awake), sum + awake, steps + 1);
        if kept(&world)[3] > held[3] {
            held = kept(&world);
        }
        // The eye is by it: what sleeps is seen as fine as it is near.
        world.refine(eye, 6000);
        if awake == 0 {
            break;
        }
    }
    let awake = world.awake.len() - 1;
    while world.refine(eye, usize::MAX) > 0 {}
    let asleep = kept(&world);
    let its = those(&world, |p| thing(&world, p) == id);
    let mass: f64 = its.iter().map(|&p| f64::from(world.particle(p).mass)).sum();
    let lies = [0, 1, 2]
        .map(|k| its.iter().map(|&p| f64::from(world.particle(p).mass) * (metres(world.particle(p).pos)[k] - base[k])).sum::<f64>() / mass);
    let reach = its.iter().map(|&p| metres(world.particle(p).middle())).map(|m| (m[0] - base[0]).hypot(m[2] - base[2])).fold(0.0, f64::max);
    let (parts, broken) = (pieces(&world, id), world.nodes.iter().filter(|n| n.matter.thing == id && n.pinned).count());
    while world.refine([-1e5; 3], usize::MAX) > 0 {}
    let gone = kept(&world);
    let memory = |k: [usize; 4]| format!("{} nodes, {} particles, {} bonds, {} kB", k[0], k[1], k[2], k[3] / 1000);
    format!(
        "{name}, {sites} sites, {}, {threads} threads: woken as {woken} in {waking:.0} ms; awake {most} at most, {:.0} on average, {:.2} ms a step, {} asks a step, over {:.1} s{}\n  \
         it lies {:.2} m along, {:.2} up, {:.2} across, reaching {reach:.2} m, in {parts} pieces, {broken} nodes broken; \
         its energy {began:.0} J, at most {highest:.0}, shifted by {shifted:.0} as it was cut anew\n  \
         kept before: {}; at most: {}; asleep: {}; the eye gone: {}",
        if finest { "to its finest" } else { "by need" },
        sum as f64 / steps as f64,
        spent / steps as f64 * 1000.0,
        world.asks / steps,
        steps as f64 / 60.0,
        if awake > 0 { format!(", {awake} awake still") } else { String::new() },
        lies[0],
        lies[1],
        lies[2],
        memory(before),
        memory(held),
        memory(asleep),
        memory(gone),
    )
}

/** Chops the trunk at (x, z), `wide` across, through at `high` from the west, as a walker would, chop by chop. */
fn chop_through(world: &mut World, [x, y, z]: [f64; 3], wide: f64, high: f64) {
    for _ in 0..(2.0 * wide / 0.1) as usize + 4 {
        for up in [-0.1, 0.1] {
            for k in 0..=(2.0 * wide / 0.125) as usize {
                world.chop(fixed([x - wide - 2.0, y + high + up, z - wide + k as f64 * 0.125]), [1.0, 0.0, 0.0]);
            }
        }
    }
}

/**
 * What a step costs, by what happens (README.md): things of growing size
 * felled, the eye by them, to their finest and split by need. Posts of a
 * hundred sites, a thousand and ten thousand, cut through and toppled; the
 * forest's tree, cut and pushed; a house, pushed. To be run alone:
 * `cargo test --release costs_by_what_happens -- --ignored --nocapture`.
 */
#[test]
#[ignore]
fn a_step_costs_by_what_happens() {
    // A post: how high, how wide; cut through a metre up, and set turning over the edge of its stump, three times as fast as would just topple it.
    let posts = [(4.75, 0.3), (8.9, 0.7), (28.25, 1.3)];
    for (high, wide) in posts {
        let post = || {
            let trees = Trees::Listed(vec![Tree::new(ID, POST, high, wide, 0.0, 7)]);
            let mut world = World::new(whole(Arc::new(Rolling::new(1, 0.0)), trees), EYE);
            world.flying = true;
            while world.refine(EYE, usize::MAX) > 0 {}
            world
        };
        let fell = |world: &mut World| {
            chop_through(world, POST, wide, 1.0);
            let (turning, about) =
                (3.0 * (1.5 * 9.81 * 4.0 * wide * wide / (high * high * high)).sqrt(), [POST[0] + wide, POST[1] + 1.0, POST[2]]);
            for p in those(world, |p| thing(world, p) == ID && p.awake && metres(p.pos)[1] > POST[1] + 1.0) {
                let particle = world.particle_mut(p);
                let r = [0, 1, 2].map(|k| metres(particle.pos)[k] - about[k]);
                (particle.vel, particle.spin) = ([(turning * r[1]) as f32, (-turning * r[0]) as f32, 0.0], [0.0, 0.0, -turning as f32]);
            }
        };
        for (finest, threads, seconds) in [(true, 1, 2.0), (true, 4, 30.0), (false, 1, 2.0), (false, 4, 30.0)] {
            eprintln!("{}", felled(post(), ("a post", ID, POST, EYE, &fell), finest, threads, seconds));
        }
    }
    let (_, at) = crate::forest::world(1);
    let tree = crate::forest::forest(1).nearest(at[0], at[2]).expect("a tree");
    let [x, y, z] = tree.base;
    let eye = [x - 2.0, y + 2.0, z];
    let fell = |world: &mut World| {
        chop_through(world, tree.base, tree.trunk, 1.0);
        world.push(fixed([x - 2.0, y + 3.0, z]), [1.0, 0.0, 0.0], 3.0);
    };
    for (finest, threads, seconds) in [(true, 1, 2.0), (true, 4, 30.0), (false, 1, 2.0), (false, 4, 30.0)] {
        eprintln!("{}", felled(forest_at(&[at, eye]), ("a tree", tree.id, tree.base, eye, &fell), finest, threads, seconds));
    }
    let valley = crate::valley::Valley::new(1);
    let house = valley.houses.iter().find(|h| h.wall > 5.0 && h.tower.is_none()).expect("a house of two storeys");
    let base = house.frame.place([0.0; 3]);
    let eye = house.frame.place([0.0, 2.0, -house.d / 2.0 - 3.0]);
    let (s, c) = house.frame.yaw.sin_cos();
    let fell = |world: &mut World| {
        world.push(fixed(eye), [-s as f32, 0.0, c as f32], 3.0);
    };
    for (finest, threads, seconds) in [(true, 1, 2.0), (true, 4, 30.0), (false, 1, 2.0), (false, 4, 30.0)] {
        eprintln!("{}", felled(valley_at(&[eye]), ("a house", house.id, base, eye, &fell), finest, threads, seconds));
    }
}

/** The chops into a tree in the valley, as a window's log told them (README.md): in which frame, from where, which way. */
const FELLED: [(usize, [f64; 3], [f32; 3]); 12] = [
    (1374, [1098.4641112089157, 1038.5973868370056, 880.1639880537987], [-0.5743302, -0.35429817, -0.7379821]),
    (1412, [1098.4641112089157, 1038.5973868370056, 880.1639880537987], [-0.5743302, -0.35429817, -0.7379821]),
    (1442, [1098.4641112089157, 1038.5973868370056, 880.1639880537987], [-0.5485109, -0.3610172, -0.75418997]),
    (1485, [1098.4641112089157, 1038.5973868370056, 880.1639880537987], [-0.4872215, -0.36174634, -0.79482996]),
    (1515, [1098.4641112089157, 1038.5973868370056, 880.1639880537987], [-0.4660428, -0.35860285, -0.8088314]),
    (1552, [1098.4641112089157, 1038.5973868370056, 880.1639880537987], [-0.44998154, -0.35963196, -0.8174237]),
    (1801, [1099.5727391839027, 1038.60131585598, 880.0627878308296], [-0.7396687, -0.26153407, -0.62007266]),
    (1870, [1099.5727391839027, 1038.60131585598, 880.0627878308296], [-0.74307317, -0.2478589, -0.62161744]),
    (2404, [1098.3392305374146, 1038.6109347343445, 881.0505818724632], [-0.14803012, -0.13788666, -0.97932345]),
    (2628, [1098.3392305374146, 1038.6109347343445, 881.0505818724632], [-0.18288177, -0.15315562, -0.97113204]),
    (2645, [1098.3392305374146, 1038.6109347343445, 881.0505818724632], [-0.18288177, -0.15315562, -0.97113204]),
    (2805, [1099.6892201304436, 1038.5937846899033, 879.5835008621216], [-0.79250634, -0.253412, -0.55472165]),
];

/**
 * The tree felled in the window (README.md, what was found), chopped as its log says, each chop in
 * its frame: it falls and lies, nothing of it goes faster than its fall would make it, and it
 * sleeps. Not in the tests run, as it takes minutes; and chaotic: a margin 0.1% wider
 * decides whether it sleeps (README.md).
 */
#[test]
#[ignore]
fn the_tree_felled_in_the_window() {
    let mut world = valley_at(&[FELLED[0].1]);
    let (mut tree, mut eye, mut stood, mut fastest) = (u32::MAX, FELLED[0].1, None, 0.0f32);
    let centre = |world: &World, tree: u32| {
        let its = those(world, |p| thing(world, p) == tree);
        let mass: f64 = its.iter().map(|&p| f64::from(world.particle(p).mass)).sum();
        its.iter().map(|&p| f64::from(world.particle(p).mass) * metres(world.particle(p).pos)[1]).sum::<f64>() / mass
    };
    for frame in 0..90 * 60 {
        for &(_, from, along) in FELLED.iter().filter(|c| c.0 == frame) {
            eye = from;
            while world.refine(from, usize::MAX) > 0 {}
            if let Some((p, _)) = world.ray(fixed(from), along, crate::REACH) {
                tree = thing(&world, world.particle(p));
            }
            world.chop(fixed(from), along);
            stood = stood.or(Some(centre(&world, tree)));
        }
        world.step(1.0 / 60.0, 10);
        world.recut(1.0 / 60.0);
        world.refine(eye, 6000);
        let its = world.awake.iter().filter(|&&a| thing(&world, world.particle(a)) == tree);
        fastest = its.map(|&a| world.particle(a).speed()).fold(fastest, f32::max);
        if let Some(stood) = stood.filter(|_| frame % 60 == 59) {
            let awake = world.awake.iter().filter(|&&a| thing(&world, world.particle(a)) == tree).count();
            eprintln!(
                "{} s: {awake} of it awake, {:.2} m lower than it stood, its fastest {fastest:.1} m/s",
                (frame + 1) / 60,
                stood - centre(&world, tree)
            );
        }
    }
    let fallen = stood.unwrap_or_default() - centre(&world, tree);
    assert!(fastest < 30.0, "nothing of it goes faster than a fall: {fastest:.1} m/s");
    assert!(fallen > 2.0, "it lies: its centre of mass {fallen:.2} m lower than it stood");
    // The river it fell across flows on: water holds to nothing, and slides with no friction (README.md).
    assert!(world.awake.iter().all(|&p| thing(&world, world.particle(p)) != tree), "and it sleeps");
}

/** A beam out of a wall at STANDS, so many sites long, high and deep: wood, held to the wall, which holds only to itself. */
#[derive(Clone, Copy)]
struct Beam([i64; 3]);

impl Shape for Beam {
    fn frame(&self) -> Frame {
        Frame { origin: [STANDS[0], STANDS[1], STANDS[2]], yaw: 0.0 }
    }
    fn extent(&self) -> ([i64; 3], [i64; 3]) {
        ([0; 3], [2 + self.0[0], 4 + self.0[1], self.0[2]])
    }
    fn at(&self, [x, y, _]: [i64; 3]) -> Option<Material> {
        if x < 2 { Some(Material::Stone) } else { (y >= 4).then_some(Material::Wood) }
    }
    fn thing(&self) -> u32 {
        TREE
    }
    fn holds(&self, mine: &Matter, other: &Matter) -> bool {
        other.thing == mine.thing && (mine.material == Material::Wood || other.material == Material::Stone)
    }
}

impl Scatter for Beam {
    fn things(&self, [x0, z0, x1, z1]: [f64; 4]) -> Vec<Arc<dyn Piece>> {
        let here = STANDS[0] >= x0 && STANDS[0] < x1 && STANDS[2] >= z0 && STANDS[2] < z1;
        here.then(|| Arc::new(Thing(Arc::new(*self))) as Arc<dyn Piece>).into_iter().collect()
    }
    fn finest(&self) -> f64 {
        16.0
    }
}

/**
 * A beam held at one end, its particles `size` wide, as stiff as `stiff` (Pa), in `substeps` a step:
 * how far its tip sags, on average over `seconds`, and how long one swing takes, s.
 */
fn swings(beam: Beam, size: f32, stiff: f32, substeps: usize, seconds: f64) -> (f64, f64) {
    let ground = crate::ground::layer(Arc::new(Rolling::new(1, 0.0)), crate::ground::Layer::Ground);
    let root = Many(ground.into_iter().chain(Region::root(Arc::new(beam))).collect());
    let mut world = seen_from_afar(Arc::new(root), Material::Wood, 0);
    // Split to particles `size` wide, the wall too.
    loop {
        let coarse = those(&world, |p| {
            thing(&world, p) == TREE && p.half.iter().any(|&h| h > size / 2.0 + 1e-3) && world.nodes[p.node as usize].piece.divisible()
        });
        if coarse.is_empty() {
            break;
        }
        coarse.into_iter().for_each(|p| world.split(world.particle(p).node));
    }
    world.finest = true;
    let wood = those(&world, |p| thing(&world, p) == TREE && p.material == Material::Wood);
    wood.iter().for_each(|&p| world.rouse(p));
    let give = Material::Wood.props().stiffness / stiff;
    for bond in world.bonds.iter_mut().flatten() {
        (bond.compliance, bond.bears) = (bond.compliance * give, f32::MAX);
    }
    let tip = beam.0[0] as f64 * FINEST + 2.0 * FINEST - f64::from(size);
    let at_tip: Vec<u32> = wood.iter().copied().filter(|&p| metres(world.particle(p).pos)[0] - STANDS[0] > tip).collect();
    let height = |world: &World| at_tip.iter().map(|&p| metres(world.particle(p).pos)[1]).sum::<f64>() / at_tip.len() as f64;
    let rest = height(&world);
    let mut track = Vec::new();
    for _ in 0..(seconds * 60.0) as usize {
        world.step(1.0 / 60.0, substeps);
        wood.iter().for_each(|&p| world.particle_mut(p).calm = 0.0);
        track.push(rest - height(&world));
    }
    // Over its second half: the mean sag, and the swing by when it crosses it, upward.
    let late = &track[track.len() / 2..];
    let sag = late.iter().sum::<f64>() / late.len() as f64;
    let ups: Vec<usize> = (1..late.len()).filter(|&k| late[k - 1] > sag && late[k] <= sag).collect();
    let swing = if ups.len() > 1 { (ups[ups.len() - 1] - ups[0]) as f64 / (ups.len() - 1) as f64 / 60.0 } else { f64::NAN };
    (sag, swing)
}

/**
 * Matter too stiff to resolve (README.md): a beam held at one end, as particles 0.5 m wide and
 * 0.25, at 5, 10 and 20 substeps a step. Soft enough, it sags about as far coarse as fine, within
 * 10% at 20; wood sags as the substep says, 10 times less at 20 than at 5. Not in the tests run,
 * as it takes minutes.
 */
#[test]
#[ignore]
fn a_beam_held_at_one_end_sags_and_swings() {
    let beam = Beam([8, 4, 4]);
    for (what, stiff) in [("wood", 1e10f32), ("soft", 700.0 * 50.0 * 50.0)] {
        let sags = [0.5f32, 0.25].map(|size| {
            [5, 10, 20].map(|substeps| {
                let (sag, swing) = swings(beam, size, stiff, substeps, 6.0);
                eprintln!("a beam of {what}, {size} m particles, {substeps} substeps: sags {:.2} mm, swings in {swing:.3} s", sag * 1000.0);
                sag
            })
        });
        if what == "soft" {
            assert!((sags[0][2] / sags[1][2] - 1.0).abs() < 0.1, "about as far coarse as fine: {sags:?}");
        } else {
            assert!(sags.iter().all(|s| s[0] > 10.0 * s[2]), "as the substep says: {sags:?}");
        }
    }
}
