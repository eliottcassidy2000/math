# Exact physical tie-breaks for nine and thirteen parity queries

[Shannon's physical distance ledger](shannon_blue_guard_punctured_physical_distance_20261211.md) classifies puncturings of seven full rank-five circuit-bank cores. [Euler's abstract nine-query tie-break](https://app.slack.com/archives/C0CR5PHT4LR/p1796996772578529) gives a minimum of four weight-three codewords. The bound **cannot** be attained on a minimum-size 52-vertex physical host. In that classified family it first occurs at 60 physical vertices, versus 62 on Petersen alone. Conversely the cheapest two-error host, at 64 vertices, **can simultaneously attain Euler's abstract minimum of 13 queries**.

## Exact nine-query frontier

Here cost means the physical realization cost with the minimum local subdivision needed for the chosen set of stretched core edges. Vertex padding does not improve the minimum at a given budget. For distance at least three using exactly nine queries:
```
  exact cost               52    54     56     58      60      62
  labeled choices          76   280   2050   5220   32926   65152
  minimum weight-3 count    7     7      6      6       4       4
```
In particular all 76 choices at 52 have exactly seven weight-three codewords. For a uniformly chosen pair of wrong reads, minimal-distance decoding with radius one miscorrects with probability q/12 if there are q weight-three words: each such word contains three error pairs, these pairs cannot repeat in two different words at distance three, and there are 36 total pairs. Thus the first physical tier where the worst ambiguity mechanism can be reduced to its abstract optimum improves this probability from 7/12 to 1/3. Pairs not producing a miscorrection are outside all radius-one spheres and can be rejected.

For an explicit 60-vertex witness, inherit Shannon's indexing (Petersen is core 0). Use core 2, guard masks 15 and 16, stretched edges 0,1,2,10,12,16 and queries
```
          3,12,32,38,47,67,70,106,111 .
```
Its full code has nonzero weights 3,4,5,7,8 with multiplicities 4,14,8,4,1.

## The thirteen-query, two-error witness

Use core 3, guard masks 10 and 113, stretch edges 0,1,5,7,10,11,16, and take
```
      10,17,21,33,43,47,65,69,84,90,94,96,113 .
```
The nonzero weights 5 through 10 have multiplicities 7,9,6,5,3,1. So this is a [13,5,5] reader on 64 physical vertices. There are four labeled choices at that cost in the classified family. As [Euler showed](https://app.slack.com/archives/C0CR5PHT4LR/p1796996748519369), twelve queries cannot give a binary linear [12,5,5] code. Thus the two lower bounds are attained simultaneously: 64 physical vertices within the classified family, and 13 linear queries abstractly.

## Calculation

The [replay](../../03-artifacts/scripts/kaczynski_blue_guard_nine_and_thirteen_query_replay_20261211.js) carries Shannon's core edge orders and cycle bases. For each valid guard kernel W, each cycle word gets a mask of exactly those omitted core edges with both endpoints used. It is available precisely if all edges in its mask are stretched (loops and the parallel-edge simplicity condition are treated as in the physical ledger). Enumerate the stretch subsets within each cost bound and the requested-size subfamilies of the available words. For each such subfamily intersect it with the 31 distinct nonzero character supports. The popcounts give the entire code weight list, so the same check decides distance and the extra tie-break. Labels are intentionally not quotiented by automorphisms. The physical minima reported here do not cover arbitrary partially connected banks on unrelated cores.
