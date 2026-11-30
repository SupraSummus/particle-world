# Particles, an experiment

Quick and dirty:
a world of particles alone, no voxels,
to walk in, see drawn, fell trees in,
and to learn how a world generator is written for it.
It began in [parallax-world](https://github.com/SupraSummus/parallax-world),
a world of voxels, and stands apart from it:
its generators are not to be ported here;
this world is to have a contract of its own (below).

```bash
cargo run --release
cargo run --release -- --world forest --shot out.png --fell --seconds 6 --shots 4
```

Its options are in `src/main.rs`.
The window is like parallax-world's, and its panel lists the keys
(`src/window.rs`).

## The model

One primitive, the particle:
a portion of matter, a rigid frame:
a place and how it is turned, how fast it goes and turns,
a mass and an inertia, a box in its own frame,
a material, and one colour.
The same at every level of detail:
a trunk far off is one particle, and falls as one.
Matter of two colours in one piece is not two particles overlapping:
roof tiles' centre of mass is near the house's middle, not on its roof.
How a coarse particle shows more than one colour is left open.
One interaction: bonds, which hold two particles as they were to each other
and break stretched or bent too far,
and contacts, which keep particles apart.
One solver, XPBD, in substeps of one iteration each
(`src/sim.rs`).

**Places are fixed point**, 2^24 units a metre in `i64`:
as exact everywhere in the world.
The solver sees only differences between places,
taken in fixed point and then made floats, small.

**A particle is a box** in its own frame (`src/turn.rs`),
born along the world's axes, so nothing generated is turned,
as large as its piece says (`sides` in `src/generator.rs`).
It meets others, is struck by rays, is drawn and casts shadow as it is:
what one sees of it is what there is,
as light is to be a mechanic, not a picture (below).
A piece that fills a box says that box:
a column of ground, a box of a thing's sites,
so that pieces side by side meet, and a trunk far off is a pole.
Particles were spheres as large as their matter:
a coarse piece of a trunk, a few metres of it,
was a ball wider than the trunk, with gaps between the balls,
and the ground a heap of them.
Other pieces, mostly empty (a square of trees far off),
are boxes of their bounds' proportions, as large as their matter.
A thing turned on its lattice keeps its height and its footprint's area:
its particles are born unturned still.
Particles were points with boxes that did not turn,
and what turned was groups of them:
the primitive was already the group.

**Born overlapping stays so.**
Pieces of different things overlap (roots in the ground):
a contact keeps two boxes apart,
or as little of them as kept them apart as they were generated
(their nodes keep where),
so what was generated overlapping rests as it was,
and nothing comes closer.
Kept no closer than they were as each step began,
a house sank into the ground, pressed in a little more each step.
Two boxes meet where each one's corners are in the other (`src/sim/meet.rs`),
so a pole lying on the ground lies on four points and does not rock,
and are pushed apart the shortest way out:
along an axis of either, or across an edge of each.
The walker is a ball, to roll up the steps it walks into.
How much of two boxes born overlapping is kept apart
is judged of them as generated, unturned:
of matter that has moved apart since (below), all of it is.

**A contact stops, it does not throw.**
What is pressed in is pushed out, however it came to be,
and what is pushed goes on as fast as it was pushed:
so each contact takes back the speed it gave the two apart,
past what they came with (below, how much of it each particle takes).
Left in, a box in a hole as wide (loose ground), turned a little,
was turned back and forth for ever, faster,
and ground woken under a felled tree woke the ground around it, without end.

**The solver is local.**
Its iterations are Jacobi's, not Gauss–Seidel's, and gathered:
each awake particle reads its neighbours' places and turns as they were,
works out its own correction, along and turning,
from each of its bonds and contacts,
in an order of its own, and takes their mean.
What moves a particle is its neighbours alone;
particles are moved on threads,
the same bit for bit on any number of them.
A bond is worked out by both its ends, each as its first end sees it,
to the same bits,
so both find it broken together: twice the work, and no waiting.
Sleep is local too:
a particle none of whose matter has gone 3 cm for a second, along or turning,
among bonded neighbours as still, sleeps,
and is fixed from then on, bearing what is bonded to it.
The air holds matter back by how much room it takes for how heavy,
so leaves settle and trunks hardly feel it,
a piece as its parts.

**What is far moves as soon as what is near.**
Each substep, before particles settle their own,
groups of them are moved together, coarse to fine:
a multigrid (`src/sim/coarse.rs`).
Its levels are not the tree of detail, which is how matter was generated:
they are groups of awake matter, by the cells of the grids that find it
and by what is bonded within each, made anew each step,
so what is cut apart is two groups at once.
A group moves as a rigid piece, and turns, its particles with it.
A particle bonded to none is of no group, and settles its own:
moved by a group of one, loose ground was thrown out of what it was pressed into.
A bond is to a group what it is to its particles:
a point of each held together, and each turned as the other,
strained as far (`strain` in `src/sim.rs`),
and as stiff as one iteration takes it to be to the two,
along the line between them and across it:
stiffer, the two pulled toward different rests, and fed the motion energy.
It was a rod between the two to a group, as bonds were before particles turned:
one bond, two laws.
A contact only pushes, and a linear system does not know that:
it is among what groups settle each substep while pressed in.
Left out, groups pressed into what it meets,
and what was pushed out again flew off;
kept in for a step, they held down what lifted off it,
and a cut post would not topple.
Friction is as strong as the push, by groups or by particles,
wherever two were pressed together as the substep began:
where groups had pushed them apart already it was left out,
and a tree of two particles, a group, slid on what it lay on.
**Of what the points it meets others at ask of it, a particle takes the mean**,
over those that ask:
to be pushed out, to be held from sliding, to give back the speed it was given.
One rule, thrice, and apart from its bonds':
over bonds too, a contact is as weak as they are many.
So friction was already, or a fallen post slid on;
the push was not, and a tree sank into the ground it fell on
by as much as its particles have bonds,
softer to its particles than to the groups they are of.

**Matter is born asleep, as generated,** in equilibrium.
Only what is struck wakes:
by a chop, a push, or matter that comes at it faster than a metre a second
where the two meet,
and with what is struck, all of one piece of matter with it
(`wake` in `src/lib.rs`).
Judged by how fast the mover went, anywhere in it,
one turning in place woke all around it.
Waking splits matter no deeper than it is asked to:
to its finest, where the walker chops and pushes,
or a tree as its first parts, a trunk and a crown, which then fall as two particles.
The engine knows no bodies; what moves together is what holds together.
Two pieces near each other hold if either one's says so,
their boxes touching or near, and are then bonded;
if both say so, they are of one piece of matter, and wake together.
Whether they hold is judged as they were generated:
judged as they are, leaves hanging from their clumps slept on
as their tree woke again, fixed, and held it up once cut.
Roots hold to the ground, and the ground to nothing:
a tree is anchored, and wakes alone,
and a river of water, holding to nothing, wakes where struck.
Coarse matter struck is split, and what of it is struck then wakes:
waking a square of trees would wake them all.
Being near is not being bound (sand):
nearness only says which to ask, the generator whether,
and their materials how much.
A bond is a rod as long as the two are apart, square,
as wide as the narrower box across it, half of each material,
as strong as the weaker (`bond` in `src/lib.rs`):
so matter is as stiff and as strong coarse as fine,
and a generator says nothing of stiffness.
It holds a point midway between the two, in each one's frame, together,
and each turned as the other is:
it gives pulled and bent as the rod would,
and breaks stretched or bent as far as the rod's side would bear.
Bonds kept only distances, and two particles bonded hinged:
a leaf held by two bonds swung on them, and kept its neighbours from sleeping.
Trees hold together where their sites touch,
across faces, edges and corners,
and their wood holds to the ground it touches.
Touching was judged by spheres as large as pieces,
and a coarse piece of a trunk touched none of the fine ones beside it,
so half a tree woke.

## The tree of matter

No chunks, and no octree of matter:
the world is one tree of pieces (`src/lod.rs`),
its root one particle as heavy as the world.
The particles are a cut through it:
a piece nearer than 32 times its size is split into its parts,
each with a particle, and merged back farther than that.
Nothing is ever unloaded, only coarse.
The eye says when a piece is split, the piece into what, and into how many:
a block of ground halves, a tree is a trunk and a crown,
a boulder could stay whole.
Particles are of any size; grids of cells 2^ℓ·0.25 m wide only find them.

**A node's particle is its frame.**
Matter never moved is the generator's, and comes back the same.
Moved, a node is split into its parts where the generator says,
in the frame its particle lies in;
and a node whose parts are asleep and lie together,
each within 6 cm of where the others' frames have it
(`TOGETHER` in `src/lod.rs`),
is merged into one particle again, in the frame of its first part,
its parts the generator's again, in its frame.
One rule for matter moved and not:
merging undoes splitting to the bit,
so what never moved comes back the same.
Where it lay was the mean of where its parts had it,
and matter never moved a case of its own, to come back the same.
What the parts were bonded with outside it, it is;
split again, its parts that touch that are.
Only where a bond broke, or matter was taken away,
do nodes stay split, pinned: the one that holds both ends of what broke,
and those above it.
The world's memory is what broke, and where what moved lies.
Woken matter stayed split for good,
and memory grew with all that was ever touched.

**Matter in motion is split and merged as it goes.**
Split, its parts go on with its momentum and its angular momentum,
turning about their centre of mass, bonded as they hold;
merged, parts all awake are one particle with theirs.
Its energy is kept too
where its parts' inertias add up to its own (the contract).
Parts awake and asleep are not merged: what is asleep is fixed.

## Generators

A generator is a piece, the root:
what it is (mass, volume, centre of mass, inertia, material, which thing),
where it is, whether it splits and into what,
and what it holds to woken (`src/generator.rs`).
A piece is made from its parent alone,
so it is the same whichever way it was reached: there are no seams.

**What a piece says it weighs is an estimate.**
Splitting a node weighs its parts:
their masses and volumes as they are to each other,
adding up to its own (`weighed` in `src/lod.rs`).
So nothing a generator misses is lost or made,
and a generator need only estimate well:
the ground's columns are as high as the land would like them,
not exactly their children's mean,
and a tree's leaves are counted as about so many.

Generators are written of a few kinds of piece
(`src/ground.rs`, `src/thing.rs`):

- **Layers**, columns of a quadtree from a land,
  a plan saying how high the ground would be anywhere,
  what lies on top, and how deep water stands on it:
  the ground's columns from the bottom up to its height,
  the water's from there up as deep as it stands.
  A column taller than wide parts off what is under it
  as a box of its layer, out of sight, halved as it nears.
- **Things**, on lattices of their own,
  at any place and turned any way:
  a site is of a material or empty.
  Split, a thing is its materials,
  then boxes of their sites halved till a site each.
- **Squares that hold things**, as heavy as what stands in them.

The forest world (`src/forest.rs`) is rolling ground,
and trees on it.

### The valley

The valley (`src/valley.rs`), as rich as parallax-world's
and written anew, not ported, to learn what a generator needs:
a river winding down it into a lake, between mountain ranges,
rock and snow on their tops;
a road along it, over the river by a stone bridge;
towns along the road, houses facing it, a church in one;
fields round them, haystacks in some;
woods wherever nothing else is, boulders on the slopes
(`src/buildings.rs`).
It is a plan of functions of position,
and its ground, its water and what stands in it
are each told down the quadtree on their own, reading the plan:
woods grow where no road, field or house is,
the ground is levelled where the road and houses are,
and none reads another's pieces.
The plan is where the generator's complexity is,
as the world's is.

What writing it asked of the framework:

- **That generators only estimate.**
  The ground then follows the plan as it is,
  and a river cut in it needs no care to keep its volume.
- **Estimates that agree from level to level.**
  A square sampled coarsely misses a river ten metres wide,
  so wide squares estimate their water by the river's length in them.
  Slivers at squares' edges are estimated badly,
  and only weigh less.
- **Things turned any way.**
  Houses face a winding road, and the bridge crosses the river squarely,
  each on a lattice of its own: particles have no grid to align to.
- **An index over the plan.**
  The ground asks of every place whether a house stands there,
  so plots are found by cells.

### The contract

parallax-world's contract holds a coarse cell to look, on average,
as what is in it does, along six directions,
checked by statistics over surveyed regions.
Particles can be held to equalities instead
(`src/tests.rs`):

1. **A node is a function of its address** and the seed,
   whichever way it was reached.
   Which nodes are split depends on the way, as merging lags splitting;
   what each holds may not.
   Checked.
2. **What adds up is kept:**
   a piece's parts weigh what it does, and take as much room.
   Kept by weighing, so it cannot be broken;
   what is checked is how much weighing changed what generators said,
   which is how well they estimate.
   A trunk estimated as a cylinder was off by half:
   the lattice holds fewer sites of a thin one.
   Looks and light, kept as what adds up
   (albedo times area, power emitted), would be weighed too.
   The centre of mass only near enough, within a tenth of a piece's size:
   moving parts to keep it would move matter off where it was generated.
   Inertia only as well as the generator says it (below).
3. **Born in equilibrium:**
   matter woken where it was generated stays.
   Checked on a tree: born with its bonds at rest, it sags under its weight,
   and sleeps again.
4. **What a piece says of itself holds:**
   its matter within its bounds, its parts within it.
   Not checked.
5. **Moved matter merged and split again lies where it lay:**
   as heavy to the bit, its centre of mass where it was,
   its particles within `TOGETHER` of where they lay.
   Checked on a post, swayed and then fallen.
   Swayed, far off it is one particle of 192,
   its centre of mass within 0.3 mm, and back, its particles lie within 0.5 mm.
   Fallen, it broke in 28 places, and is 28 particles far off;
   back, they lie within 2 mm.
   In motion too: a block thrown up turning,
   split to its finest in flight, 108 particles, and merged again,
   keeps its momentum, its angular momentum and its energy of motion
   within a millionth split;
   merged, its momentum as well, its angular momentum within 0.012%
   (merged level by level, in floats),
   and its energy but what its parts had moving past each other, 3 millionths.
6. **What moves coarsely moves as it should, and as its parts do.**
   Checked on a block, thrown, turning, sliding and toppled,
   against answers worked out by hand (below):
   one particle within 3% of them,
   and many too, but that they slide too far.

**Inertia adds up where the generator's does.**
A piece says its inertia, about its centre of mass, as it says its mass,
and a particle's is its piece's, for how heavy it was weighed:
not its box's, which is as large as its matter and not as spread.
A thing counts its sites, as it does for its mass,
and a square of things sums theirs: those add up to the bit.
A tree whole only estimates, a pole and a ball,
0.3% off what its wood and leaves have between them, 2% at most;
a column of ground says its box's, and is off as the land under it is rough,
0.4% in the valley, by mass.
Split in motion there, matter keeps its momentum and angular momentum,
and gains or loses energy by as much.
Inertia cannot be weighed as mass is, the parts' made to add up to the whole's:
most of a whole's inertia is where its parts are, which weighing does not change,
so all it is off by falls on the little that is its parts' own,
and theirs on their parts': of a pole halved, a quarter of its own each time.
Tried: of the valley's split matter an eighth, by mass, and of the forest's 0.7%,
had parts whose places alone gave more than was theirs to share.
Only the truth adds up at every level,
and a generator that cannot count says near it.

What does not add up is what stops light:
particles overlap, so their cross sections overstate their shadow,
and a wall a particle thick taken as a medium lets half the light through.
A coarse node's transmittance is to be measured from its children
along each direction (multiplied along, averaged across),
which is exact by definition.

## Light, to come

Light is to be a mechanic, not only a picture:
a quantity each particle holds, energy, not a colour on screen;
wherever play needs it, not only in view, coarse far off as all else is;
kept (what the sun gives is what is taken in and what escapes),
and what is taken in may warm or grow.
Relaxed locally, each particle with its neighbours,
again only around what changed (as parallax-world's `light/src/relax.rs` does).
Drawing then shows a particle's colour by its light.

Stiffness and light fail alike when relaxed locally:
a correction crosses one bond an iteration,
so a trunk was rubber and light would be slow and blurred.
The cure for both is a multigrid,
coarse levels carrying what goes far (as parallax-world's `statics/src/gather.rs`
measures a level from the one below, and its `mechanics/src/solve.rs` cycles).
Stiffness has one (above).

## Drawing

Each particle its box, the three faces towards the eye, each shaded flat
(`src/render.wgsl`).

## What was found

### A block, against answers worked out by hand

Does a thing moved coarsely move as its parts would? And do they, as they should?
A block of wood on flat ground, as one particle and split to its finest,
a hundred or so, set moving four ways, each with an answer by hand
(`a_block_moves_as_it_should` in `src/tests.rs`).

| | by hand | one particle | to its finest |
|---|---|---|---|
| thrown up at 5 m/s, how high it goes | 1.274 m | 1.252 | 1.252 |
| and when it is down again | 1.019 s | 1.017 | 1.017 |
| thrown up turning at 2 rad/s, how far it has turned in 0.5 s | 1.000 rad | 0.989 | 0.981 |
| sliding at 3 m/s, how far it goes | 0.765 m | 0.748 | 2.373 |
| toppled over an edge at 1 rad/s, when it lies | 1.176 s | 1.183 | 1.150 |
| and where its middle lies | 1.875 m | 1.906 | 2.217 |

- **One particle moves as it should**, within 3%.
- **Many particles do, but that they slide three times as far.**
  Friction holds each particle on the ground by its own weight,
  not by what stands on it:
  a slab two particles thick slides as if a third as rough,
  a pole twelve high less still.
  Not worked out further; the block is what to mend it against.
- **Started a hair apart, a ten-thousandth faster or slower,
  eleven times, each answer stays within a hundredth of itself.**
- The air held a particle back by how wide it is for how heavy,
  and width does not add up:
  thrown up, the block lost 0.7% of its height as one particle
  and 1.7% as many.
  By how much room its matter takes, it loses 1.7% either way.

A tree felled as its finest particles and as a trunk and a crown
was tried first, and settled nothing:
the fine tree's foot slid, as the slab does,
and where it came to rest changed by metres
with a rounding of a tenth of a micron.
A tree is too much at once to tell a law by.
A coarse crown, one box, cannot crumple, and bounces where leaves give.

### Particles that turn

- **They cost fine matter about twice as much a step**:
  a forest tree felled, 3600 awake, 45 to 85 ms for 22 to 31.
  Every bond is a point held and a turn held, by both its ends,
  and every contact up to eight points.
- **Contacts that push out add speed.**
  The cure kept is the speed given taken back (the model, above).
  Four failed.
  Taken back in full, point after point, contacts were sticky,
  and a tree struck slid upright instead of tipping.
  Parted without speed, moved and not pushed,
  a crown pressed on the ground crawled 4 m aside.
  Parted no faster than half a metre a second,
  ground under a falling trunk was pressed through the ground under it.
  Boxes met a hair inside themselves, to have room to turn:
  more ground woke, not less.
- Awake neighbours are found by class, as the asleep are:
  in cells for fine particles alone,
  two coarse ones cost 1.4 ms a step to find each other, for 0.07 ms.
- Bonds that broke sheared let a push shear a post through:
  they break stretched and bent.
- Corners of boxes side by side, as wide, lie on each other's sides,
  give or take rounding:
  missed, unturned ground was held by one point or none, and fell.

### Particles that did not

Found while bonds kept only distances and boxes did not turn.
Not tried again since: some may no longer hold.

- **Stiffness is the price**, as foreseen, paid now by groups (above):
  Jacobi's iterations carry a correction one bond each,
  so a trunk of neighbours alone buckled like rubber under its crown.
  Long bonds within a trunk, to some of its wood up to a metre off,
  keep it straight, and the tree topples whole.
  A chop must then break the long bonds through what it takes away,
  or they bridge the cut.
- A post two particles wide and 4 m high topples by itself:
  an inverted pendulum on a base too soft.
  It stood only while sleep, judged by speed, fixed its base early.
  A post 0.9 m wide stands.
- **Contacts cost most**:
  looking up what is near each awake particle, at every level,
  outweighs the solver.
  Both are on threads.
- Over-relaxed (Jacobi's mean taken 1.5 times), a few leaves
  tremble without end between a bond and a contact;
  taken once, the world is too soft to stand.
  Stillness is judged by how far a particle goes, not how fast.
- Matter hidden inside matter (the ground's blocks)
  is split only as near as it would show.
- **A slab one particle thick does not bend, it sags:**
  bonds keep only distances, and a sheet of particles
  carries a load only stretched, as a membrane.
  A house's floor and roof fell in;
  two thick, held across the slab by long bonds, they stand,
  sagging a few centimetres.
  The bridge's middle sagged ten: stiffness again.
  Stone broke as it settled, stretched past a hundredth;
  a stiffer stone sagged no less, as Jacobi's iterations carry what they carry.
  Moved by groups too, the house and the bridge settle by millimetres,
  and a post cut not quite through stands on what is left of it:
  rubber had torn it.
- **What holds together must be generated connected.**
  A leaf held by two bonds swings on them as on a hinge,
  and keeps its neighbours from sleeping;
  leaves in clumps, held across corners, sleep,
  though a clump at a crown's edge held by a corner hangs from it.
  Real leaves hang from branches.
- A house is some ten thousand particles, all woken when struck.
- A felled tree wakes the trees its crown strikes.
  Waking all that holds either way woke the ground at its roots,
  and from the ground the next tree's: a forest at a time.
  A deep block of ground woken whole, tens of metres,
  made every contact look that far.

## To do

- **Many particles slide three times as far as they should**
  (what was found, the block).
  A tree's foot slips for it, and it comes down short.
- **Nothing in play wakes coarse yet**:
  the walker's chops and pushes, and what moving matter strikes,
  wake to the finest.
  What is struck far off could wake no finer than the eye has it.
- **Boxes born overlapping**, coarse and turned: the rule is of them unturned.
- **Bonds give back all they take**, so a coarse tree bounces
  where a fine one's leaves give.
- **Long bonds may no longer be needed.**
  They kept a trunk straight and a slab from sagging
  while bonds kept only distances; bonds hold a pose now.
  Not tried without them.
  Gone, the chop's breaking of bonds through what it takes goes too.
- **Groups are made anew each step** (`src/sim/coarse.rs`),
  though while matter settles they hardly change;
  kept while no bond breaks and nothing moves far, a step would cost less.
- **The world goes 1/60 s a frame** (`DT` in `src/main.rs`),
  however long the frame took: on a slow GPU all of it slows down.

## Working on it

Before and after changing code:

```bash
cargo clippy --all-targets -- -D warnings && cargo fmt --check
cargo test --release
```

CI runs the same (`.github/workflows/ci.yml`).
For changes to drawing, look at the result,
in the window or headless (`--shot`, with Mesa's software Vulkan without a GPU).
Agents' rules are in [AGENTS.md](AGENTS.md).
