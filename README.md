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
One relation: points of two particles held together, up to a limit.
A bond holds three points of each for good,
and breaks where one is pulled too far apart;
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
A bond's point asks it of all its gap, however hard,
and the bond breaks where it is pulled too far apart.
Where two meet, a point asks it the way out, by how far in it is,
and pulled apart asks nothing;
and across, by how far it slid this substep,
no harder than it is pushed out, times friction.
A bond holds three points, set apart, and so holds each turned as the other,
with no ask of turning.
Groups ask of a point what particles do, by the same function.
A bond's limit is on how far its points are, a contact's on how hard one is pushed:
the one place the relation is two still (what was found, three points).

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
and breaks where a point is pulled apart as far as the rod would bear stretched.
It held one point, and each turned as the other, by an ask of turning,
with a limit of its own bent;
before that only a distance, and two particles bonded hinged:
a leaf held by two bonds swung on them, and kept its neighbours from sleeping.
Pieces hold where their boxes touch across a face or an edge, or overlap,
if the generator says: not at a corner alone.
Trees hold together so, and their wood to the ground it touches.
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
   its centre of mass within 0.6 mm, and back, its particles lie within 1 mm.
   Fallen, it broke nowhere, and is one particle far off;
   back, they lie within 0.2 mm.
   (It broke in 33 places while bonds broke in a substep,
   in 9 judged once a step, and in none held by three points.)
   In motion too: a block thrown up turning,
   split to its finest in flight, 108 particles, and merged again,
   keeps its momentum, its angular momentum and its energy of motion
   within a millionth split;
   merged, its momentum as well, its angular momentum within 0.008%
   (merged level by level, in floats),
   and its energy within 0.008%, more:
   turning, its bonds give, and merged it has the generator's inertia again.
6. **What moves coarsely moves as it should, and as its parts do.**
   Checked on a block, thrown, turning, sliding and toppled,
   against answers worked out by hand (below):
   one particle within 3% of them,
   and many too, but where it lies toppled, 4% far.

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
| sliding at 3 m/s, how far it goes | 0.765 m | 0.748 | 0.785 |
| toppled over an edge at 1 rad/s, when it lies | 1.176 s | 1.183 | 1.183 |
| and where its middle lies | 1.875 m | 1.906 | 1.950 |

- **One particle moves as it should**, within 3%.
- **Many particles do too**, but that toppled, it lies 4% far.
  (Held by a point and a turn, and by long bonds:
  0.981 rad, 0.759 m, 1.959 m; the rest the same.)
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

A post held together by neighbours' bonds alone, cut and pushed over,
flew apart as it struck the ground.
What was recorded at its first breaks, pushed at 10 m/s
(at 8, as its test pushes it, it lay):

- Where the post's corner struck, 17 bonds broke in one step;
  the twelve recorded broke bent, in its substeps 2 to 5 of 10.
  Eleven were not stretched but pressed, 1 to 4 cm of their 25:
  a bond holds its ends apart only as hard as one iteration takes it to,
  and what struck came at 14 m/s.
- **A bond broken in a substep left its two held by nothing**
  till contacts were found again, as the next step began:
  an edge is a bond or a contact, and which is said once a step.
  Coming at each other at up to 6 m/s, for 5 to 8 substeps,
  two were found up to 12 cm deep in each other.
- A contact pushes all of that out in one substep, 1/600 s:
  the two are still bonded to those beside them,
  and a bond turns what it is moved by into speed.
  In that step 83 bonds broke, the first in its second substep,
  bent from 0.005 rad to 0.1 and 0.2 in one, for the 0.08 they bear;
  in the step after, 156, and what moved had half again its energy.
  Within half a second 2600 of 2800 bonds were broken, and pieces went at 43 m/s.

So the guess held, but for where the depth came from:
not from how deep the two were born in each other, which was 0,
but from the substeps in which nothing held them.
**Mended by taking away:** a bond is judged once,
of where the step leaves its ends, so two are held by it or meet, always.
Each end no longer finds for itself what broke, nor do groups ask.
Pushed at 8, 10, 16 and 24 m/s the post now falls and lies,
30, 72, 310 and 437 of its 2800 bonds broken,
nothing half again as fast as it was pushed;
what the next step's contact finds is how far the bond was pressed,
4 cm at most, pushed at 10.
Checked: a post of neighbours' bonds alone, struck at 10 m/s, lies
(`a_post_struck_hard_lies_and_makes_no_energy` in `src/tests.rs`);
it went up 52 m, at 39 m/s.
The block's table is as it was, to the digit.
A step costs no more: a felled tree, 3600 awake, 67 ms on four threads for 81,
as its test says, run alone
(`a_tree_falls_the_same_on_one_thread_as_on_several`).

The second guess, that bonds break by where a substep leaves their ends
and not by how hard they are pulled, holds of the strike itself:
in the three steps after it 87 bonds broke at 10 substeps a step, and 8 at 20.
It is not what made the energy: at 20 substeps the post flew apart as well.
Judged once a step, 44 break.

Not mended: bonded, two are pressed centimetres into each other
by what strikes them, as a bond is only as stiff as an iteration takes it to be;
once it breaks they meet that deep, and are pushed out at once.
It no longer runs away, and is the same fault as two means for one particle (to do):
a contact is stiffer than the bond it follows.

### Three points, across faces and edges

A bond as three points held, tried again without long bonds,
across fewer neighbours. A felled tree's step, 3500 to 3700 awake,
on four threads and on one; with a point and a turn, and long bonds, 67 ms and 115.

| held across | asks a particle, at most | tests of 15 | a floor sags | the deck | a step |
|---|---|---|---|---|---|
| faces | 18 | 13 | 4.9 cm | 7.5 | 109 ms, 221 |
| faces and edges | 54 | 15 | 4.9 | 7.5 | 79, 163 |
| faces, edges and corners | 78 | 15 | 4.9 | 7.5 | 83, 170 |

The tests as they are now: a floor and the deck may sag 6 and 9 cm, for 3.

- **Across faces alone matter does not stand.**
  Nothing braces it: a slab sliding goes 9% far, sheared as it rubs,
  and a woken tree's trunk leans 5.8 cm, for the 5 its test allows.
  Its leaves are clumps that touch across edges: they fall off, 14 m,
  and falling they cost a step more than the bonds saved.
- **Across faces and edges it stands**, and that is kept:
  a tree woken moves 1.4 cm (0.8 with long bonds), a post cut falls and lies,
  the block is as near its answers (above).
  Long bonds are gone, and the chop's breaking of them,
  bonds at corners, and of `Bond` its turn and how it gives and breaks bent:
  a house of 11 800 particles holds by 59 000 bonds for 220 000,
  the bridge by 104 000 for 595 000.
- **A floor sags 4.9 cm and the bridge's deck 7.5**, for 0.6 and 0.8
  with long bonds.
  The house and the bridge are turned on their lattices,
  so which of their boxes touch is the same in all three rows.
- **A step costs more, not less**: 79 ms for 67, on one thread 163 for 115,
  though a particle has 54 asks at most and had 52, and the long bonds'.
  Where the time goes was not looked for.
- **What a floor sags by is how stiff a bond is to a group.**
  Not how far a correction has to go:
  groups half as wide, they sag as far, 5.2 and 6.2 cm.
  A third as stiff, a point each sharing what one had: 12.4 cm, and the deck 15.5.
  Four times as stiff: 1.5 and 1.6, and the block fails.
  As stiff as the bond is, with nothing of an iteration's:
  1.2 and 0.8, a tree stands to 0.4 mm, and nothing can turn:
  the block thrown turning turns 0.37 rad for 1,
  and a post struck has nine times its energy.
  A group's move is a straight line, and a bond stiff as it is holds it to one.
  Long bonds hid this by being many.
  "As one iteration takes it to be" is the rule kept, of each point:
  it is a tuning by another name, and floors sag by it.
- **A bond's limit, as how hard**: not tried, worked out.
  One limit is left on a bond, on how far a point is pulled apart.
  How hard a point is pulled (`hard` in `close`) is what closes its gap in a substep,
  by how heavy the two are: 1 mm between two sites of wood asks 2000 N,
  and wood that wide bears 25 MN.
  A limit on that would be on how fast the two were parted in a substep,
  not on what the bond carries: the same strain would break coarse matter
  and not fine, and more substeps would break less.
  A contact's limit caps what is asked, and the point slides;
  capped so, a bond would give without breaking.
  What a bond carries is known only where its iterations have settled,
  which one a substep does not do.
- **One mean over all that is asked**, tried again, written anew:
  each ask shared by as many as are asked of the end asked the more,
  so both ends give it the same.
  The tree of two particles falls, lies and sleeps under it,
  on the solver as it was before bonds were judged once a step too:
  what kept it rocking was not that energy,
  and not this mean, which is not the one tried before.
  On a point and a turn, 14 of 15: a block merged in flight has 0.03% more energy,
  softer by the 1.5 times not taken.
  On three points, 14 of 15: the slab slides 5% far, and a floor sags 5.9 cm.
  It costs a step about the same, 88 ms for 79.
  Not kept: softer, where floors sag already.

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

- **One mean over all that is asked of a particle** nearly does
  (what was found, three points): matter is softer by it.
- **Floors sag by centimetres**:
  a bond is to a group as stiff as an iteration takes it to be, by rule,
  and no stiffer without holding matter from turning
  (what was found, three points).
  A group that turned as it moved, not along a line, might bear a bond as it is.
- **Leaves held at a corner alone hang in the air**, asleep, as their tree falls:
  what holds together must be generated connected.
- **Sleep, groups and merging are one idea, thrice**:
  parts that keep to each other behave as one.
  Each has a measure of its own
  (`STILL` and `DROWSE` in `src/sim.rs`, `TOGETHER` in `src/lod.rs`,
  the groups of `src/sim/coarse.rs`) and a state of its own.
  They could be two cuts through the one tree: what is seen, and what moves.
  Not begun.
- **Nothing in play wakes coarse yet**:
  the walker's chops and pushes, and what moving matter strikes,
  wake to the finest.
  What is struck far off could wake no finer than the eye has it.
- **Boxes born overlapping**, coarse and turned: the rule is of them unturned.
- **Bonds give back all they take**, so a coarse tree bounces
  where a fine one's leaves give.
- **A bond's limit is on how far, a contact's on how hard**
  (what was found, three points).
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
