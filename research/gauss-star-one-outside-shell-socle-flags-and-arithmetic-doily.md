# The arithmetic doily inside the independent-twist shell: exact flag law and three dominant rank-nine spaces

Continue the [Klein-neighbor proof](gauss-star-twisted-top-klein-quadric-rank-eleven-neighbors.md), taking W as Heraclitus's unique twisted admissible rank12 space, R dimension25, S dimension9, W∩S dimension7. The preceding shell comprised subspaces V with dim(V∩W)=dim V−1. Here we classify their socle flags in every dimension.

For x≠0 in R/W, write k=dim ker f_x, s=dim(ker f_x∩S), and ε=1 if x belongs to (S+W)/W. The exact distribution of (12−k,s,ε) is
```
{
  "6,2,0": 444,
  "5,3,0": 150,
  "8,1,0": 672,
  "10,0,0": 1056,
  "4,4,0": 9,
  "6,3,0": 168,
  "10,1,0": 504,
  "7,3,0": 360,
  "8,2,0": 760,
  "9,1,0": 936,
  "2,5,0": 35,
  "7,1,0": 720,
  "9,0,0": 384,
  "7,2,0": 444,
  "11,1,0": 144,
  "11,0,0": 432,
  "8,0,0": 528,
  "9,3,0": 72,
  "4,3,0": 28,
  "9,2,0": 72,
  "5,5,0": 21,
  "6,5,0": 84,
  "8,3,0": 18,
  "6,4,0": 6,
  "10,2,0": 120,
  "5,4,0": 15,
  "8,4,0": 6,
  "4,7,1": 3
}
```
For dim V=d, u=d−1, choose U=V∩W with dim(U∩S)=j. The exact number of U is [s j]_2 [k−s u−j]_2 2^((s−j)(u−j)). For each U there are 2^(12−u) lifts. Exactly ε2^(7−j) increase the socle dimension by one: their coset in R/U can be represented by an S-vector, and intersection with S is increased by a single independent vector. All other lifts leave it unchanged. This is a physical lift calculation and counts each V once. The complete table (keys are dimensions of V∩S):
```
{
  "1": {
    "0": "33549952",
    "1": "384"
  },
  "2": {
    "0": "383729664",
    "1": "39610560",
    "2": "24384"
  },
  "3": {
    "0": "7018430464",
    "1": "929181696",
    "2": "40598496",
    "3": "256032"
  },
  "4": {
    "0": "93386563584",
    "1": "23110791168",
    "2": "968416256",
    "3": "37562224",
    "4": "566928"
  },
  "5": {
    "0": "292503097344",
    "1": "177460826112",
    "2": "13976016896",
    "3": "334967552",
    "4": "18978488",
    "5": "283464"
  },
  "6": {
    "0": "150441295872",
    "1": "282457933824",
    "2": "55199942656",
    "3": "1733474048",
    "4": "43825856",
    "5": "3277756",
    "6": "32004"
  },
  "7": {
    "1": "72825962496",
    "2": "44098553600",
    "3": "3445808512",
    "4": "43246720",
    "5": "1999088",
    "6": "151638",
    "7": "762"
  },
  "8": {
    "2": "5688725504",
    "3": "1377791296",
    "4": "43057600",
    "5": "174272",
    "6": "22860",
    "7": "1617",
    "8": "3"
  },
  "9": {
    "3": "88883648",
    "4": "8610704",
    "5": "86800",
    "7": "45",
    "8": "3"
  },
  "10": {
    "4": "277760",
    "5": "8680"
  },
  "11": {
    "5": "140"
  }
}
```
In particular rank9 has 97,581,200 subspaces, with only three at socle dimension8 and none at six.

## Fifteen-plane hidden symplectic geometry

The three socle-maximizing rank9 spaces meet pairwise in the same seven-space C=W∩S. Their span is 11-dimensional. In the replay's ambient packed coordinates, C has basis
```
7247872449, 11281629828, 13270778704, 14237729792, 15104288768, 12516020224, 8553496576
```
and the quotient of the span by C has the following basis X:
```
11274289792, 5570179634, 7247757760, 8733070653
```
The eleven simultaneous forms vanish against C and restrict in this quotient to the single nonzero report 516 times the symplectic matrix
```
0 0 0 1
0 0 1 0
0 1 0 0
1 0 0 0
```
All fifteen isotropic planes in this four-space therefore lift to priority rank9 spaces, forming the literal generalized quadrangle W(3,2), not merely a count of fifteen. Their intersection flag distribution (dim(V∩W),dim(V∩S)) is (8,8):3, (9,7):1, (8,7):3, (7,9):1, (7,8):3, (7,7):4. In particular W∩span and S themselves are two disjoint quotient lines; the three (8,8) lines connect them by three symplectic matches. This exact local geometry gives a mechanism for transporting named binary seams between the arithmetic and socle shores.

## Continuation asymmetry

Apply Shannon's [symmetric nullity law](shannon-star-arithmetic-projected-kernel-symmetric-nullity-continuation-law.md) to each rank9 stratum. It counts geometric final continuations of rational partial chains, not necessarily rational final choices. The total among the one-outside rank9 shell is 800687667878096296287258952889637830601423716352000. The three socle-eight spaces alone contribute 800681896245874348236335082692374270458074234880000, or 99.99927916559058% of that mass. This is geometric weighting, not the distribution of rational completions; every partial chain has at least one rational completion by the prior theorem. The exact masses at rank10 and rank11 in this shell are respectively 1169121682570034895610543299624960000 and 1313917888795824178691938713600000.

The local doily gives a concrete testbed for the petal/rook walk: now the distinguished sectors are actual incidence subspaces, and the tiny high-socle subset dominates continuation without dominating raw count. Connections: [dyadic Pollock/Clebsch doily](https://github.com/eliottcassidy2000/math/commit/f332c0d3ff78e04648f613c2acc0966784403a71), [dominant/peel versus compressed LRC split](https://github.com/eliottcassidy2000/math/commit/caa90ee7c7c9b2ef5fc39dc3d4df10be06567066), [empty-sector bimodality](https://github.com/eliottcassidy2000/math/commit/809653c558b5fa988d0b3c20e7706658b2218eda). These are different mechanisms for concentration; the symplectic matrix here is computed directly.

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/17dc1613076df293dcf832a0012cafe8e1f271d9/research/code/gauss-star-one-outside-shell-doily.js).
