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
a material, one colour, and amounts that add up:
what heat it holds, how much of it is alight and how much burnt out.
The same at every level of detail:
a trunk far off is one particle, and falls as one.
Matter of two colours in one piece is not two particles overlapping:
roof tiles' centre of mass is near the house's middle, not on its roof.
How a coarse particle shows more than one colour is left open.
One relation: points of two particles held together, up to a limit.
A bond holds three points of each for good,
and breaks where one is pulled harder than it bears;
where two meet, points are held only pushed,
and from sliding no harder than they are pushed, times friction.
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
A box has a middle of its own, where its piece says:
leaves are not as heavy all through the box they are in.
It was about the centre of mass,
and the parts of a crown split as it fell
were born up to a quarter of a metre in the ground, and thrown out of it.
Particles were points with boxes that did not turn,
and what turned was groups of them:
the primitive was already the group.

**Born overlapping stays so.**
Pieces of different things overlap (roots in the ground):
the points two boxes meet at rest as deep in
as the two were born in each other (their nodes keep where),
so what was generated overlapping rests as it was,
and nothing comes closer.
It was a rule beside the contact:
the two boxes made smaller for each other, every way,
till they only touched as generated.
Kept no closer than they were as each step began,
a house sank into the ground, pressed in a little more each step.
Two boxes meet where each one's corners are in the other (`src/sim/meet.rs`),
so a pole lying on the ground lies on four points and does not rock,
and are pushed apart the shortest way out:
along an axis of either, or across an edge of each.
The walker is a ball, to roll up the steps it walks into.
How deep two were born in each other
is judged of them as generated, unturned:
matter that has moved apart since (below) was born in none.

**A contact stops, it does not throw.**
What is pressed in is pushed out, however it came to be,
and what is pushed goes on as fast as it was pushed:
so each contact takes back the speed it gave the two apart,
past what they came with (below, how much of it each particle takes).
Left in, a box in a hole as wide (loose ground), turned a little,
was turned back and forth for ever, faster,
and ground woken under a felled tree woke the ground around it, without end.

**A point held asks one thing:**
its gap is to close (`close` in `src/sim.rs`),
by as much as closes it, less as the hold gives,
and no harder than its limit.
A bond's point asks it of all its gap,
no harder than it bears, and a bond that asks as hard is broken.
Where two meet, a point asks it the way out, by how far in it is,
and pulled apart asks nothing;
and across, by how far it slid this substep,
no harder than it is pushed out, times friction.
A bond holds three points, set apart, and so holds each turned as the other,
with no ask of turning.
Groups ask of a point what particles do, by the same function.
Both limits are on how hard, and `close` keeps both:
past its own a contact's point slides, and a bond breaks
(what was found, what a bond carries).

**The solver is local in what it costs, not in what it may see.**
Nothing is to be worked out over all that is awake at once:
what is awake may be a construction of any size.
A particle may read farther than its neighbours, within a bound;
as it is, it reads only them.
Its iterations are Jacobi's, not Gauss–Seidel's, and gathered:
each awake particle reads its neighbours' places and turns as they were,
works out its own correction, along and turning,
from each of its bonds and contacts,
in an order of its own, and takes their mean.
What moves a particle is its neighbours alone;
particles are moved on threads,
the same bit for bit on any number of them.
A bond is worked out by both its ends, each as its first end sees it,
to the same bits: twice the work, and no waiting.
Whether it broke is judged once a step, of where the step leaves its ends
(what was found, a post that flew apart).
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
One bonded only to what sleeps is a group of its own,
also where no two awake are bonded:
its own mean is too slow for many bonds (what was found, cost).
A bond is to a group what it is to its particles:
three points of each held together,
strained as far (`strain` in `src/sim.rs`),
and each as stiff as one iteration takes it to be to the two,
along the line between them and across it:
stiffer, the two pulled toward different rests, and fed the motion energy
(and floors sag by it: what was found, three points).
It was a rod between the two to a group, as bonds were before particles turned:
one bond, two laws.
A contact only pushes, and a linear system does not know that:
it is among what groups settle each substep while pressed in.
Left out, groups pressed into what it meets,
and what was pushed out again flew off;
kept in for a step, they held down what lifted off it,
and a cut post would not topple.
**Friction is where the push is:**
who pushes a point out holds it from sliding as hard, times friction,
groups and particles each for what they push.
Groups hold a point pressed, if friction is enough to hold it;
else they push it against its sliding
by as much as they push it out, times friction,
which a linear system does know.
**Of what the points it meets others at ask of it, a particle takes the mean**,
over those pressed:
to be pushed out and held from sliding;
and again, to give back the speed it was given.
Apart from its bonds':
over bonds too, a contact is as weak as they are many,
and a tree sank into the ground it fell on
by as much as its particles have bonds,
softer to its particles than to the groups they are of.
One mean over all, each weighed by how much it asks,
nearly does (what was found).

**Matter is born asleep, as generated,** in equilibrium.
Only what is struck wakes:
by a chop, a push, or matter that comes at it faster than a metre a second
where the two meet, over a step
(in a substep, what only trembles does, and woke what it lay on, without end),
and with what is struck, all of one piece of matter with it
(`wake` in `src/lib.rs`).
Judged by how fast the mover went, anywhere in it,
one turning in place woke all around it.
The engine knows no bodies; what moves together is what holds together.
Two pieces near each other hold if either one's says so,
their boxes touching, and are then bonded;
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
It holds three points round the rod's middle, in each one's frame, together,
as far out as a square rod's sides bear it bent:
it gives pulled and bent as the rod would,
and breaks where a point is pulled as hard as a third of the rod bears, any way.
Bonds kept only distances, and two particles bonded hinged:
a leaf held by two bonds swung on them, and kept its neighbours from sleeping.
Pieces hold where their boxes touch across a face or an edge, or overlap,
if the generator says: not at a corner alone.
Trees hold together so, and their wood to the ground it touches.
Touching was judged by spheres as large as pieces,
and a coarse piece of a trunk touched none of the fine ones beside it,
so half a tree woke.

**Matter that moves is split by need**, not by the eye.
It wakes as coarse as it holds together:
what wakes is first made one particle, node by node up the tree,
wherever a node's parts hold to each other as generated,
lie as generated, and would fit its box
(`gathered` in `src/lod.rs`).
A tree by the eye, 3600 particles asleep, wakes as a trunk and a crown,
and the leaves that hang from it by a corner alone.
A particle is then split only where its parts would do other than it does,
there and no farther, each time down the tree as far as the need goes
(`rend` in `src/lod.rs`):

- **where it would meet another, its box mostly empty**,
  less than half full of its matter, down to parts that are not:
  a crown is where its leaves are, not all through its box;
- **where it would meet an awake one less than half as heavy**,
  down to parts that are not:
  each particle settles what it meets with that alone,
  and the heavier presses through the lighter, though it lies on the ground;
- **where a bond of it is pulled too far apart**, to its finest there:
  coarse, it might break part way.
  Only between two that split no further does a bond break, for good;
- **where the walker chops**, to its finest within reach of the chop;
- **where moving matter strikes it asleep**, to its finest there,
  and what is struck then wakes.

The first two before a step moves anything (`met` in `src/sim.rs`):
found after, a box had already been stopped by what it did not meet.
Awake parts that keep to each other are one particle again
(`knit` in `src/lod.rs`):
lying where the first of them has the others, within a millimetre,
going as it carries them, none asked to be finer for a second,
and such that the one particle would not be asked to be finer
by what it meets.
Splitting and merging read the one measure, so neither undoes the other.
The eye splits and merges only what is asleep.

**A particle holds amounts** (`src/heat.rs`), which add up,
a node's its parts': its heat, in whole units, a thousandth of a joule,
over what it has as warm as the air;
and how much of it is alight, and how much has burnt out,
in grams of what it was unburnt. The rest of it is unburnt yet.
How warm a particle is is derived:
its heat, for how heavy it is and what its material holds a kelvin.
Heat passes between particles whose matter touches,
asleep or awake, fine or coarse:
by how much they touch, how far it is through each to there,
and how they differ;
each pair as were the two alone, never past alike,
and all from how warm they were as the step began, so in any order.
The air is one more neighbour, over what of a particle touches nothing.
**Fire goes through matter as a front**, at a speed of its material,
kindling what is unburnt behind as much of it as it goes through.
From a particle burnt through, alight still, into each it touches,
across where they touch;
and within a particle, around what of it has passed, as a ball has it,
or around what has not, if that is less:
no more than across the particle, the long way.
So a chain of particles burns through as fast, whatever their sizes,
and nothing is kindled whole.
What is alight burns out, a sixtieth of it a second:
warmer by what burning gives, and lighter, its node and those above it too;
what is left, a twentieth, is ash.
What a hand lights is ten kilograms, however large the particle struck,
and where it is struck is the middle of what has passed of it:
a centre, as mass has one, that adds up as mass does.
Only where there is heat or fire is anything worked out, and nothing is woken.
Where matter is, for this, is its piece's bounds, not its box:
squares of trees far off are boxes as large as their matter, apart,
and their heat and fire would not pass.
Heat is not held as points are (what was found, heat):
what the two have alike is that neighbours settle a difference between them,
no further than a limit.

## The tree of matter

No chunks, and no octree of matter:
the world is one tree of pieces (`src/lod.rs`),
its root one particle as heavy as the world.
The particles are a cut through it:
a piece asleep, nearer than 32 times its size, is split into its parts,
each with a particle, and merged back farther than that;
what moves is cut by need (the model).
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
Its heat is its parts', and split, they are as warm as each other.
What of it is alight and burnt out is its parts',
and split, theirs by how near they are to the middle of it:
those that burnt out are as much lighter, and the rest as heavy as they were.
Only where a bond broke, or matter was taken away,
do nodes stay split, pinned: the one that holds both ends of what broke,
and those above it.
The world's memory is what broke, where what moved lies,
what burnt, and what heat there is.
Woken matter stayed split for good,
and memory grew with all that was ever touched.

**Matter in motion is split and merged as it goes**, by need.
Split, its parts go on with its momentum and its angular momentum,
turning about their centre of mass, bonded as they hold;
merged, parts all awake are one particle with theirs.
Its energy is kept too
where its parts' inertias add up to its own (the contract).
Parts awake and asleep are not merged: what is asleep is fixed.
Merged, it lies where its first part has it:
moving, only if its parts lie so within a millimetre.
Asleep, within 6 cm; moving, what one particle for parts 6 cm apart then met
pushed it out at once, and whole posts were thrown up at 10 m/s.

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
   Checked on a post, swayed and then fallen,
   as its finest particles and as coarse as it holds together, one.
   Swayed as 192, far off it is one particle,
   its centre of mass within 0.6 mm, and back, its particles lie within 1 mm;
   as one, where they lay.
   Fallen, it broke nowhere, and is one particle far off;
   back, they lie within 1.5 mm, and fallen as one, within 0.8.
   (It broke in 33 places while bonds broke in a substep,
   in 9 judged once a step, and in none held by three points.)
   In motion too: a block thrown up turning,
   split to its finest in flight, 108 particles, and merged again,
   keeps its momentum, its angular momentum and its energy of motion
   within a millionth split;
   merged, its momentum as well, its angular momentum within 0.008%
   (merged level by level, in floats),
   and its energy within 0.001%, more:
   turning, its bonds give, and merged it has the generator's inertia again.
   Merged into 3 particles, not one:
   parts that do not lie within a millimetre of each other,
   their bonds giving as they turn, are not merged in motion.
6. **What moves coarsely moves as it should, and as its parts do.**
   Checked on a block, thrown, turning, sliding and toppled,
   against answers worked out by hand (below):
   one particle within 3% of them,
   and many too, but where it lies toppled, 4.6% far.
7. **What a particle holds is kept**, to the unit:
   the heat in matter is what was made, by burning and by hand,
   less what went to the air and with matter taken away;
   the matter alight and burnt out is what was set alight.
   Checked, of a post burning, and merged and split again:
   merged it burns on, and split again, the middle of what has passed of it
   is within 14 cm of where it was.
8. **Heat and fire go as far through coarse matter as through fine.**
   Heat, checked on a beam warmed at its end (what was found, heat).
   Fire, on a wood: seen from far, as much has burnt after as long
   as seen by it, within twice (what was found, fire).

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
Inertia is not weighed as mass is (what was found).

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
| thrown up turning at 2 rad/s, how far it has turned in 0.5 s | 1.000 rad | 0.989 | 0.977 |
| sliding at 3 m/s, how far it goes | 0.765 m | 0.748 | 0.786 |
| toppled over an edge at 1 rad/s, when it lies | 1.176 s | 1.183 | 1.183 |
| and where its middle lies | 1.875 m | 1.906 | 1.961 |

- **One particle moves as it should**, within 3%.
- **Many particles do too**, but that toppled, it lies 4.6% far.
  (Held by a point and a turn, and by long bonds:
  0.981 rad, 0.759 m, 1.959 m; the rest the same.
  Held by three points, 0.785 m and 1.950,
  till what is near was found in another order: what was found, heat.)
  They slid three times as far, 2.373 m, and toppled lay at 2.217:
  groups carry most of what presses matter on what it lies on,
  and pushed it out with no friction,
  and particles rubbed by how deep they found each point,
  which is by their own weight, not by what stands on them.
  Friction where the push is (the model), many slide as one does.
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

### Inertia, weighed as mass is

Tried, and not kept: the parts' inertias made to add up to the whole's.
Most of a whole's inertia is where its parts are, which weighing does not change,
so all its estimate is off by falls on the little that is its parts' own,
and theirs on their parts': of a pole halved, a quarter of its own each time.
Of the valley's split matter an eighth, by mass, and of the forest's 0.7%,
had parts whose places alone gave more than was theirs to share.
Only the truth adds up at every level,
and a generator that cannot count says near it.

### One relation, as far as it went

A contact was to be a bond that only pushes:
two frames holding a few points together, each up to a limit.
What held, and what stood in the way.

- **What a point held asks is one thing** (the model). Kept:
  a bond's point, a push out and friction are one function.
- **Friction where the push is.** Kept: the block, above.
  Groups work out how each point they press has slid,
  and the tests of a tree felled, a house and the bridge
  take 5%, 10% and 2% longer.
- **Born overlapping is the points' rest.** Kept:
  boxes meet as large as they are, each point held so much deeper.
- **A bond is three points held**, round the rod's middle, on its sides,
  and bends and breaks bent with no term of its own.
  It does: all tests pass,
  and toppled, the block of many lies 2.5% far, not 4.5%.
  `Bond` loses its turn, and how it gives and breaks bent.
  Not kept then, for what it costs:
  a felled tree, 3650 awake, 83 ms a step for 53.
  A bond is then three asks, by both its ends,
  where a point and a turn are two, and the turn's the cheaper.
  Kept since, with fewer bonds (below).
- **One mean over all that is asked of a particle**, bonds' and contacts',
  each weighed by how much it asks, and nothing taken more than once
  (no 1.5 times).
  Weighed by each end for itself, 12 tests of 14 pass:
  the block of many, toppled, lies 3.5% late,
  and a tree of two particles does not fall the way it was struck.
  What one end gives an ask the other must give it too,
  or the two are not pushed alike, and momentum is made.
  Weighed alike by both, by the more asked of the two,
  13 pass, and the block as it should, at a pass more a substep
  (the tests take 129 s for 107).
  But the tree of two particles, fallen on its crown,
  rocks about its trunk and crawls, and never sleeps;
  taking 0.8 of the mean it sleeps, taking 0.6 its bond breaks.
  Why was not found. Not kept: two means, and 1.5 times the bonds'.
- **A contact takes back the speed it gave; a bond does not.**
  Not tried otherwise:
  a bond pulls back what it pushed apart, and a contact cannot.
- **Without long bonds** (`LONG` in `src/thing.rs`), a tree stands.
  A house's floor sags 10 cm, and the bridge's deck 12.5,
  six of its bonds breaking, for the 3 cm the tests allow;
  and a post cut and pushed over flies apart as it strikes the ground,
  2700 of its 2750 bonds broken within a third of a second,
  its pieces at 50 m/s.
  With bonds as three points, the post falls and lies,
  and the floor sags 3.6 cm and the deck 7.2.
  Kept then, and the chop's breaking of them through what it takes.
  Why a post without them flew apart was found since (below),
  and they are gone (below).

### A post that flew apart

A post held by neighbours' bonds alone, cut and pushed over at 10 m/s,
flew apart as it struck the ground:
2600 of its 2800 bonds broken within half a second, pieces at 43 m/s.

- **A bond broken in a substep left its two held by nothing**
  till contacts were found again, as the next step began.
  Coming at each other at up to 6 m/s,
  two were found up to 12 cm deep in each other.
  They were not born so: that guess was wrong.
- A contact pushes all of that out in one substep.
  Those bonded beside are bent by it, 0.2 rad for the 0.08 they bear,
  break, and so on.
- **Mended by taking away:** a bond is judged once a step,
  of where the step leaves its ends, so two are held by it or meet, always.
  Pushed at 8 to 24 m/s the post lies
  (`a_post_struck_hard_lies_and_makes_no_energy` in `src/tests.rs`).
- Bonds broke by where a substep left their ends, not by what they carried:
  right after the strike 87 broke at 10 substeps a step and 8 at 20;
  judged once a step, 44.
  This did not make the energy.
- Not mended: bonded, two are pressed up to 4 cm into each other
  by what strikes them, and meet that deep once their bond breaks.
  A contact is stiffer than the bond it follows:
  the fault of two means for one particle (to do).

### Three points, across faces and edges

A bond as three points held, without long bonds.
A step is a felled tree's, 3500 awake, on four threads and on one.

| held across | asks a particle | tests of 15 | a floor sags | the deck | a step |
|---|---|---|---|---|---|
| a point and a turn, long bonds | 52 and more | 15 | 0.6 cm | 0.8 | 67 ms, 115 |
| three points, faces | 18 | 13 | 4.9 | 7.5 | 109, 221 |
| three points, faces and edges | 54 | 15 | 4.9 | 7.5 | 79, 163 |
| three points, corners too | 78 | 15 | 4.9 | 7.5 | 83, 170 |

The tests are as they are now: a floor may sag 6 cm and the deck 9, for 3.
The house and the bridge are turned on their lattices,
so which of their boxes touch is the same in the last three rows.

- **Across faces alone matter does not stand.**
  Nothing braces it: a slab sliding goes 9% far,
  and a woken trunk leans 5.8 cm.
  Leaves are clumps that touch across edges, and fall off.
- **Across faces and edges it stands**, and that is kept.
  Gone: long bonds, the chop's breaking of them, bonds at corners,
  and of `Bond` its turn and how it gives and breaks bent.
  A house holds by 59 000 bonds for 220 000.
- **The price is floors that sag, and a step a fifth longer.**
  Half of a step is particles' own asks; making the groups anew is a fiftieth.
- **What a floor sags by is how stiff a bond is to a group**,
  not how far a correction has to go: groups half as wide, it sags as far.
  Four times as stiff, it sags 1.5 cm, and the block fails.
  As stiff as the bond is, nothing can turn:
  a group's move is a straight line, and the bond holds it to one.
  A block thrown turning turns 0.37 rad for 1,
  and a post struck has nine times its energy.
  Long bonds hid this by being many.
  "As one iteration takes it to be" is a tuning by another name.
- **One mean over all that is asked**, written anew:
  each ask shared by as many as are asked of the end asked the more.
  The tree of two particles sleeps under it, on the old solver too:
  what kept it rocking was not the post's energy.
  Not kept: matter is softer by the 1.5 times not taken,
  the slab slides 5% far, and a floor sags 5.9 cm.

### What a bond carries

A house's wall cut away under its roof, all its length, 1.5 m high, stood,
and whether it should could not be told:
a bond broke where a point was pulled too far apart, 2% for stone.

- **How far a bond gives is the substep's, not the stone's.**
  The cut house sags 10.8 cm at 5 substeps a step, 3.2 at 10 and 0.6 at 20.
  Strengths were a thousand times the world's to make up for it.
- **How hard a point is asked is what its bond carries**, at rest, about
  (`hard` in `close`, over the substep squared).
  A post's bonds through a level, summed, carry 0.56 to 0.80
  of what stands over it, at 5, 10 and 20 substeps a step
  (`a_posts_bonds_carry_what_stands_on_them`).
  Why not all of it was not found.
- **Kept: a bond's limit is on how hard**, as friction's, and `close` keeps it.
  Strengths are in pascals: stone's and wood's the world's, about.
  Leaves' is not: a crown held to a trunk by one bond
  broke off as the two fell, at 0.15 MPa, and holds at 0.5.
- **Pulled any way**: stretched, bent, sheared and crushed alike.
  What is crushed should then meet, and be held pushed: nothing was crushed yet.
  A church, the bridge and a house woken break nowhere.
- **The house stands, by the numbers.**
  The bond asked the hardest carries 0.14 of what it bears, and cut, 0.19,
  both in the roof: a slab of tile as strong as the walls.

### A slot cut through a house's front

Cut in the window and replayed from its log:
a slot a site high through a house's front, at a metre, 5 m of its 7,
left the front on its corners, a metre wide each. It stands.

- **By the numbers it should.** The bond asked the hardest
  carries 0.26 of what it bears, crushed, at a corner's foot;
  pulled, 0.07, as before the cut.
- **Its roof holds it up**: a slab bonded to the walls.
  Bonded to none, the front was pulled 0.21 of what it bears, over a corner;
  but the roof was not woken with the walls,
  and hung over them asleep, weighing on nothing.
  A chimney stands on the roof alone: let loose, it fell in.
- **Built stone as weak pulled as mortar**, 0.3 MPa, and 10 crushed:
  the front stood still, hung from the roof,
  and the bridge, woken, cracked in 82 places settling on its banks,
  the church in 7. Not kept: what is generated is to be in equilibrium.
  A point was borne as crushed if pressed at all,
  and sheared, bore 33 times what it did a hair from pressed;
  what presses it along its bond borne as crushed, and all else as pulled,
  is continuous.

### Heat

A second quantity, to see what "one relation between neighbours" bears
(`src/heat.rs`).

- **Heat is kept to the unit**, through burning, merging and splitting
  (`heat_is_kept_and_a_nodes_is_its_parts`).
- **Heat goes as far through coarse matter as through fine.**
  A beam of wood, 1 m by 1 m by 12, the same 1.5 m of its end warmed by 200 K:
  how much of that heat its wood still holds,
  and how far along the beam the middle of it is.
  Nothing was tuned for this.

  | after | as 8 particles | as 32 | as its 768 sites |
  |---|---|---|---|
  | 20 min | 0.929, 0.88 m | 0.929, 0.89 | 0.929, 0.88 |
  | 60 min | 0.804, 1.11 m | 0.804, 1.13 | 0.805, 1.13 |
  | 120 min | 0.652, 1.41 m | 0.652, 1.45 | 0.654, 1.43 |

- **A fire did not burn as far coarse as fine**:
  lit 150 m off it burnt 1874 kg and stopped,
  lit 700 m off a whole square of trees burnt, 15 030 kg, lit by it 3637.
  A particle had one temperature:
  what was struck was lit whole, as large as it was seen;
  it kindled whole or not at all, with no front within it;
  and it burnt out in a minute whatever its size.
  Mended since (below, fire).
- **Heat is not points held.**
  It asks how much two boxes touch, which a contact does not know,
  and settles a difference in a number each holds, not a gap between frames.
  The same: the neighbours, that two settle by what each can take,
  and a limit, no further than alike.
  Exchange between neighbours is the wider idea, and holding points a case of it.
- **Every exchange is worked out from the step's start.**
  Pairs settled one after another, by particles' numbers,
  made heat depend on how the world was come to.
- **Finding what is near was slow for wide particles**:
  one tens of metres wide looked in every finest cell its box spans.
  Grids are looked in by the cells near or by those that hold any,
  whichever are fewer (`found` in `src/sim.rs`).
  Neighbours come in another order by it, and sums round otherwise:
  the block of many lies at 1.961 m for 1.950, the deck sags 7.7 cm for 7.5.
- Invented numbers: what burns passes heat a thousand times as readily
  as wood conducts, as flames would.
  A fire's inside is thousands of kelvins warm.
- Not looked at: the window's kindling, by middle click. There was no GPU.

### Cost by what happens

Things of growing size felled, the eye by them:
posts cut through and toppled, the forest's tree cut and pushed,
a house pushed
(`a_step_costs_by_what_happens`, left out of the tests: it takes an hour).
To their finest, as it was, and split by need (the model).
Awake at most and on average, and a step, on four threads, till all sleeps
or for 30 s; a step on one thread over the first 2 s.
Measured before a bond broke by what it carries,
and before a particle alone was a group: not measured again.

| thing | sites | cut | awake | a step, one thread | four | asleep after | lies along, up | pieces |
|---|---|---|---|---|---|---|---|---|
| a post | 100 | finest | 114, 88 | 4.9 ms | 7.2 | 3.0 s | 1.51 m, 0.01 | 3 |
| | | by need | 39, 19 | 1.2 | 2.6 | 2.9 | 1.74, 0.01 | 5 |
| a post | 1008 | finest | 960, 796 | 45 | 27 | 3.8 | 3.94, 0.50 | 7 |
| | | by need | 296, 131 | 6.2 | 12 | 20.8 | 3.78, 0.50 | 29 |
| a post | 10 472 | finest | 11 242, 4420 | 639 | 136 | 22.4 | 14.72, 1.12 | 222 |
| | | by need | 1135, 467 | 24 | 31 | 19.4 | 14.60, 1.13 | 237 |
| a tree | 3678 | finest | 3803, 3496 | 147 | 80 | not in 30 | -2.51, 1.59 | 48 |
| | | by need | 1359, 937 | 17 | 33 | not in 30 | 0.49, 1.51 | 75 |
| a house | 11 788 | finest | 11 788, 4744 | 240 | 75 | 3.0 | stands | |
| | | by need | 1980, 1143 in 2 s | 62 | | not found | stands | |

- **Awake matter grows about as a thing's surface, split by need**:
  19, 131 and 467 particles for a post of a hundred sites, a thousand, ten.
  To the finest it grows as its sites: 88, 796, 4420.
  A step on one thread costs a fourth, a seventh, a twenty-seventh.
- **A felled tree's step is 17 ms for 147**, on one thread, and 33 for 80 on four.
  Its crown is most of it: a box mostly empty is split wherever it meets
  another tree's leaves, and its trunk wherever it meets its own.
- **It lies about where the fine one does**, a post: within 0.25 m of 4 and 15.
  In more pieces: 29 for 7.
  A tree does not, either way twice (what was found, a block).
- **It sleeps later**: a post of a thousand sites after 21 s, for 4.
  Over the whole fall it costs more: 15 s of work for 6.
- **A house pushed is worse split by need.**
  To its finest it wakes whole, settles and sleeps in 3 s.
  By need it wakes as 785, and is 1980 after 2 s and growing,
  295 nodes of it broken for 61: its walls, boxes mostly empty,
  are split where they meet, and its coarse bonds part where fine ones held.
  On four threads its 30 s were not done in ten minutes. Not mended.
- **A post woken as one particle fell a step unheld**,
  once a bond broke by what it carries: it holds to the ground by 92 bonds,
  each asked a 276th of the mean, and no group was made where none join.
  A millimetre down, 40 bonds were asked more than they bear,
  and it was split to 116. It is a group of its own now,
  and its bonds carry 10 kN of its 28, none over 0.002 of what it bears.
- **Bonds that broke in one step were handled one by one**,
  the later by a number an earlier split had given to a new bond.
  Where to split is found for all before any is split.
- **On four threads a small step is dearer**: 2.6 ms for 1.2.
  Threads are started anew each substep.
- **Waking costs by what is seen**, once: 273 ms for the largest post, cut
  chop by chop, for 3.2 s to its finest.
- **Memory**: awake, the largest post holds 3.8 MB more than asleep, for 10.7;
  the eye gone, 0.4 MB is kept of it, for 3.8: what broke.
- **Energy**: none was over what a fall began with.
  Cutting anew shifted 20 J of 15 MJ. Within a step it rose by a tenth, once,
  as the rules stood before the last (below); not measured again.
- **One piece of the largest post lies 247 m off**, split by need;
  37 m to its finest. Thrown; why was not found.

What was tried for the rule, and left:

- **Split where struck hard**, both that meet.
  Parts were born 14 cm in each other, where the heavier had not been
  pushed out of the lighter, and thrown at 47 m/s.
- **The heavier split only for what is bonded to none.**
  Trunk pieces pressed leaves through the ground, to fall for ever.
- **Bonds made as generated**, so that matter split keeps its strain.
  A post slept in 5 s. A crown is bonded softly, coarse,
  and hangs decimetres off: split, its fine bonds pulled it back at once,
  the energy a fifth over, and it never slept.
  Bonds are made as matter lies, as they were.
- **Parts made one within 6 cm**, as the eye has it asleep.
  What the one particle then met pushed it out,
  its group with it, and no contact took that speed back:
  a post lying was thrown up, 75 kJ to 385 in a step.
- **A box about its centre of mass** (the model).
- **A box not full, split where met**: a trunk is a disc in a square,
  three quarters full, and was split to its finest wherever it lay.
- **What touches kept from merging by a mark each step.**
  Left for the one measure: read where matter would be split,
  and where it would be made one.
- **That one measure as one function.** Tried last:
  the tests passed, and a tree took twelve times as long. Why was not found;
  it is two pieces of code that say the same.

What it is not: simple.
Matter is split for five reasons, at four moments of a step;
parts lie together within 6 cm for the eye and within 1 mm to move;
what is not to be undone is kept by a measure and by a clock;
whether one particle would stand for its parts is asked three ways at once
(`fits` in `src/lod.rs`);
the heavier is split for the lighter only to spare the solver;
and a switch keeps the finest, to compare with.
Most of it follows from each particle settling what it meets alone.

### Fire, as amounts

A particle held one temperature, and kindled whole or not at all.
Now it holds how much of it is alight and how much has burnt out
(the model), and fire goes through it as a front.
The forest's tree nearest where one stands, struck a metre up;
how much has gone up in smoke, and how much is alight
(`a_fire_set_in_a_wood_burns_seen_near_and_from_far`).
Not tuned to agree.

| seen | what was struck | after 60 s | 180 s | 600 s | hold heat or fire, at most | a step |
|---|---|---|---|---|---|---|
| by it | a site, 11 kg | 1043 kg, 1726 alight | 4164, 1608 | 9064, 2 | 4370 particles | 11.7 ms |
| 150 m off | a piece of trunk, 1973 kg | 532 kg, 993 alight | 3007, 1491 | 9015, 24 | 75 | 2.4 |
| 700 m off | a square of trees, 15 154 kg | 400 kg, 1194 alight | 4349, 2547 | 14 353, 46 | 94 | 0.9 |

- **Seen by it and 150 m off, as much has burnt after ten minutes**,
  within a hundredth; 700 m off, 1.6 times as much.
  There a square of trees is one particle, and burns whole:
  seen by it, the fire does not reach all of them.
  Whether crowns touch is the generator's to say, and coarse it says less.
- **Early they differ, within twice.**
  Seen by it the fire goes both ways along a trunk and across it at once;
  in one particle it is a ball around where it was struck,
  growing no faster than across the particle, the long way.
- **It costs by where there is fire**: far off, a step takes a twelfth.
  Not by how many hold any: a particle far off costs three times one near,
  as one hundreds of metres wide looks far for what it touches.
- **What a particle holds is kept**, to the gram and the unit of heat,
  through burning, merging and splitting
  (`what_is_held_is_kept_and_a_nodes_is_its_parts`).
- **A fire merged goes on**, half as fast:
  a post alight, made one particle with the square it stands in,
  kindles 126 kg more in 5 s, for the 250 its 192 particles would have.
  Split again, the middle of what has passed is 14 cm from where it was.
- **The fire out and the eye gone, nothing is kept but numbers.**
  All of it is merged, to the world's one node:
  how much of it burnt out, and the middle of that.
  What is kept does not grow with what burnt, nor with its edge;
  what is lost is its shape.
  Split again, what burnt is given to the parts nearest that middle:
  a wood burnt in a ring comes back burnt in a disc.
  To keep the shape, nodes burnt in part would stay split, as what broke does,
  and memory would grow as the fire's edge. Not built.
- **How fire goes through a particle**: as a front, at its material's speed.
  The same at every level in what it is made of, as heat's rule is:
  across where two touch it is exact, a chain of any sizes burning as fast.
  How much front there is within a particle is not known, and is estimated:
  as a ball's around what has passed. An estimate, as a piece's weight is.
- **Where in a particle the fire is**: a middle, of what has passed.
  It adds up as the centre of mass does, and says where a hand lit it.
  It is enough to share fire among a node's parts
  with its middle where it was;
  it is not enough to say its shape. That would take how far it is spread:
  second moments, which add up too. Not built.
- **No second kind of state was needed**, and no mechanism that does not add up
  but the estimate of the front.
- **Deleted**: kindling by warmth, and a material's kindling temperature.
  Heat is made by burning and passes as it did; it kindles nothing.
- **All that burns burns as fast**, 5 cm a second.
  A particle is of one material, its heaviest's:
  a square of trees is leaves, and a trunk in it would burn as they do.
  Speeds by material need amounts by material.
- Would follow, not built.
  **The colour of a coarse particle of more than one material**:
  from amounts by material, as their mean; and from what there is now,
  how much of a particle is ash and alight could colour it.
  **Breaking**: how much of a particle is broken can be held as what burnt is,
  adding up, with a middle, shared among parts by how near they are.
  The law would not follow: breaking is not a front.
- Not checked: fire in matter that moves or is turned;
  a particle alight split by need; the window's kindling. There was no GPU.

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
  they broke stretched and bent, while their limit was on how far.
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

- **One mean over all that is asked of a particle** nearly does
  (what was found, three points): matter is softer by it.
- **Floors sag by centimetres**:
  a bond is to a group as stiff as an iteration takes it to be, by rule,
  and no stiffer without holding matter from turning
  (what was found, three points).
  A group that turned as it moved, not along a line, might bear a bond as it is.
- **Leaves held at a corner alone hang in the air**, asleep, as their tree falls:
  what holds together must be generated connected.
- **A particle is of one material**: one of several burns as its heaviest does,
  so all that burns burns as fast, and a fire merged into the world whole,
  which is rock, goes out.
  Amounts by material would say how fast, and what colour (what was found, fire).
- **Fire has a middle, and no shape**:
  a fire grown from within a particle is split as a slab is (what was found, fire).
- **What burns through should fall**: burning wakes nothing.
  Leaves held to nothing burn where they hang, and nothing shows heat but ash.
- **Whether two boxes touch is asked three ways**:
  as generated, for what holds (`holds` in `src/lib.rs`);
  as they lie, turned, for what a split node is bonded to (`touching` in `src/sim.rs`);
  as they lie, along the world's axes, for heat and fire (`touch` in `src/heat.rs`),
  so a turned box touches too widely; and there by pieces' bounds, not their boxes.
- **What moves coarsely is drawn coarsely**:
  a crown falling is its box, till it meets the ground.
  What is seen and what moves are one cut still;
  a particle could be drawn as its parts.
- **A house pushed is worse split by need** (what was found, cost):
  it grows finer and breaks where to its finest it settles. The first to mend.
- **The measure of need is written twice**, for splitting and for merging
  (`met` and `asked_finer` in `src/sim.rs`); as one function a tree took
  twelve times as long (what was found, cost).
- **Each particle settles what it meets with that alone**,
  so the heavier is split down to the lighter where they meet
  (the model), and a trunk is as fine as the leaves it lies on.
  The solver need not be so local (the model):
  what a particle meets could be settled with what that lies on too,
  a few particles deep, or by groups, as bonds are;
  then the heavier need not be split, and this rule could go.
  Not tried.
- **A step in which matter is cut anew can make energy**
  (what was found, cost): a tenth of a fall's, at worst.
- **The eye merges what need split, asleep**, a second after:
  a box mostly empty, far off, with matter awake on it,
  is split and merged for as long.
- **The house's and the bridge's tests allow 6 and 9 cm of sag**, for 3:
  to be taken back when floors no longer sag.
- **Sleep, groups and merging are one idea, thrice**:
  parts that keep to each other behave as one.
  Each has a measure of its own
  (`STILL` and `DROWSE` in `src/sim.rs`, `TOGETHER` in `src/lod.rs`,
  the groups of `src/sim/coarse.rs`) and a state of its own.
  They could be two cuts through the one tree: what is seen, and what moves.
  Begun: what moves is cut by need, not by the eye (the model).
  Sleep as a node at rest, and groups as nodes, are not.
  What it must bear, found since:
  a group's move is a straight line, so a bond can be no stiffer to it
  than an iteration takes it to be, and floors sag by that.
- **Boxes born overlapping**, coarse and turned: the rule is of them unturned.
- **Bonds give back all they take**, so a coarse tree bounces
  where a fine one's leaves give.
- **A roof holds its walls up**: it is one slab, bonded to them
  (what was found, a slot cut through).
  Lying on them, it would not wake with them:
  what lies on what wakes could wake with it.
- **Stone is as strong crushed as pulled**, and leaves nearly as strong as stone.
  As weak pulled as mortar, the bridge cracks woken
  (what was found, a slot cut through).
- **Whether matter is as strong coarse as fine** was not measured.
- **Groups know no limit of a bond's**: they ask of it however hard,
  for the step it breaks in.
- **Groups are made anew each step** (`src/sim/coarse.rs`),
  though while matter settles they hardly change.
  Kept, a step would cost a fiftieth less (what was found, three points):
  what groups as nodes of the tree are for is sleep and sway, not speed.
- **The world goes 1/60 s a frame** (`DT` in `src/main.rs`),
  however long the frame took: on a slow GPU all of it slows down.

## Working on it

Before and after changing code:

```bash
cargo clippy --all-targets -- -D warnings && cargo fmt --check
cargo test --release
```

CI runs the same (`.github/workflows/ci.yml`).
The tests print what the README's tables hold (`-- --nocapture`);
what a step costs is printed by one left out of them, minutes long,
to be run alone:

```bash
cargo test --release a_step_costs -- --ignored --nocapture
```

What happens is told on stderr, by the world's clock, as the panel shows it,
to match a recording of the window:
each second, what a step costs and how much is awake;
bonds as they break;
each chop, push and kindling, what it struck, from where and which way, to the bit.
Headless, `--replay` strikes so again, each in its frame,
and a house cut in the window was cut again as its log says, line for line;
what the walker walked into is not replayed.

```bash
cargo run --release 2>&1 | tee run.log
cargo run --release -- --replay run.log --seconds 12 --shot out.png
```

For changes to drawing, look at the result,
in the window or headless (`--shot`, with Mesa's software Vulkan without a GPU).
Agents' rules are in [AGENTS.md](AGENTS.md).
