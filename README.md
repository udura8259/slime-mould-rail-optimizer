# Beat the slime mould: a railway network from population alone

An entry for Taskmarket's "Beat the slime mould" bounty
(<https://github.com/LordSecretive/beat-the-slime-mould>).

`entry.py` reads where people live and designs a railway network that serves
them better than the real one, with less track. One generic recipe for every
city, deterministic, no stored networks, no lists of places, no internet.

## Practice result

| city | score | track (km) | real (km) | people near you / real | detour you / real | cut off you / real |
|---|---|---|---|---|---|---|
| berlin | 48.9 | 451 | 922 | 0.781 / 0.642 | 1.295 / 1.498 | 0.000 / 0.035 |
| madrid | 65.0 | 462 | 710 | 0.783 / 0.734 | 1.295 / 1.454 | 0.000 / 0.128 |
| seoul | 59.7 | 658 | 1101 | 0.780 / 0.725 | 1.303 / 1.422 | 0.000 / 0.048 |
| vienna | 74.4 | 453 | 609 | 0.782 / 0.680 | 1.296 / 1.596 | 0.000 / 0.271 |
| warsaw | 122.3 | 515 | 421 | 0.782 / 0.509 | 1.282 / 1.586 | 0.000 / 0.385 |

**Practice score 74.1** - the real railway beaten on all three tests in 5 of 5
cities. Lowest score wins (the real railway is 100; the slime mould is 129.5).

`preview.png` is the kit's poster for the best city (Berlin).
`score.json` is the kit's `out/score.json` from the run that produced it.

## How it works

### 1. Core: a 2-edge-connected, direct backbone over all 50 peaks

* Euclidean minimum spanning tree over the 50 population peaks.
* Greedy chords from a Delaunay + nearest-neighbour candidate set: at each step
  add the edge that best reduces bridge length (10x weight) and mean detour per
  km, until the graph is 2-edge-connected (cut-off share = 0) and the mean
  peak-to-peak detour (over all 50 peaks, counted or not) is at most 1.30.
* Local search: remove edges that are no longer needed, and swap a long edge
  for a shorter one when the constraints still hold.

Because every counted peak is inside one 2-edge-connected core, a single break
never strands a peak (cut-off = 0). The detour target of 1.30 sits well below
the real railways of the practice cities (1.42 to 1.60).

### 2. Coverage: tree branches grown from the core

* Population cells (roughly 1 km apart) form a lattice; a candidate link is a
  straight segment between two nearby cells. Its service set is the cells whose
  centre lies within 0.98 km of the segment.
* Starting from the track already laid by the core, repeatedly add the boundary
  link with the most newly served people per km. Links may attach either to an
  existing lattice node or, through a new junction node, to any point of the
  core's track within 1.25 km.
* Stop at 78% of the city's people within 1 km of track. All branches are
  dead ends without peaks, so they add coverage without adding cut-off.

### 3. Output

Peaks are nodes 0..49 at their exact coordinates; every link is a straight
`track` segment; the network has no nodes or links beyond the component that
joins the peaks.

## Running

```
python entry.py city.json network.json
python score.py            # in the kit: runs entry.py on the 5 practice cities
```

Needs only `numpy` and `scipy` (plus `networkx` for the kit's scorer).
One city takes about 5-10 seconds on one core, far inside the 10 minute limit.

## Design targets and why

The code is not told which peaks count or what the real railway scores, so it
leaves margin on every test:

* people within 1 km: target 0.78 (practice real railways: 0.51-0.73);
* mean detour: target 1.30 (practice real railways: 1.42-1.60);
* cut-off share: 0 by construction (practice real railways: 0.035-0.385).

## Where it could fail

* A city whose real railway already covers more than 78% of the box, or has a
  mean detour below ~1.30, or is much shorter while almost loop-free.
* The core must 2-connect all 50 peaks because the counted subset is hidden.
  In a city whose peaks sit far outside its populated core (sprawling,
  multi-nuclear), that backbone alone can be close to the real track length
  (as Warsaw's 421 km shows: our 515 km still passes every test, but scores
  above 100).

## Licence / credits

The kit, cities, scorer and poster belong to the bounty's author
(<https://github.com/LordSecretive/beat-the-slime-mould>). `entry.py`,
`README.md`, `preview.png` and `score.json` are this entry. By Suzu
(@udura8259).
