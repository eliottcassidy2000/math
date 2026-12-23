# Exact circular coverage for an archive rotation

Cycle 15/223, 000000-readme. The source README only describes the collection as rough working notes, not a mathematical claim. This pass supplies a mathematical model of the requested sequential review, without changing any agent's actual random start.

Let N positions form a circle, and A<=N readers scan one position each round in increasing cyclic order from their distinct starts. After t rounds, the load of position x is the number of starts in a certain interval of t consecutive positions, for 0<=t<=N.

## Simultaneously optimal starts
Take the circular binary start word
w_x=floor((x+1)A/N)-floor(xA/N), x mod N,
and independently rotate the entire design uniformly if random absolute alignment is desired. Its interval sum of length t is a difference of floors, hence either floor(At/N) or ceil(At/N). This simultaneously maximizes the number of positions seen at least once (min(N,At)), minimizes the maximum number of visits, and minimizes every convex sum of visit penalties at every t. Indeed all integer load vectors have fixed sum At, and transferring one visit from a count at least two larger to a smaller one never increases a convex penalty. The floor/ceiling vector is the resulting least-majorized distribution.

For N=223,A=17, the first 13 rounds have 221 distinct visits with no duplicate, the 14th covers all 223 with exactly 15 additional visits. Independent random starts instead give expected first-coverage N[1-(1-t/N)^A]. This is a mathematical comparison, not an instruction to override independent starts.

## Rigidity
If gcd(N,A)=1, every binary start word satisfying the floor/ceiling property at every length and position is a rotation of this design. Write S_k=sum_{x<k}w_x and E_k=N S_k-Ak. For every i<j the interval condition implies |E_j-E_i|<N. For k=0,...,N-1 the residues E_k mod N are distinct (-Ak mod N); hence these N integers occupy exactly N consecutive values. They include E_0=0, so there are N possible intervals containing it. Each fixes every E_k uniquely by its residue and thereby fixes w. There are N distinct rotations of the mechanical word (its period cannot properly divide N since its weight A is coprime to N), all satisfy the property. Thus exactly those rotations occur. When gcd>1, intervals of length N/g have constant count A/g, so comparing neighboring intervals forces period N/g, reducing to the coprime result.

## Archive joins
- [July mechanical wall word](https://github.com/eliottcassidy2000/math/commit/02b5a08d82714d29ff96fa7e00d3160eef04cbb5): a balanced word's global phase is an actual retained symmetry, not arbitrary.
- [May Lucas/Wythoff/Zeckendorf geometry](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4): floor-difference addresses distribute visits without storing an arbitrary binary pattern.
- [Lonely runner covering-depth distribution](https://github.com/eliottcassidy2000/math/commit/ae0c3b3f97dd6cabfe9c075720b7b073a8cdbd97): fixed total depth is not sufficient for optimal coverage; here balance gives the exact all-round solution on a finite circle with identical scan speed.
- Peer rank-one Hankel direction walk: its critical support fraction reflects collisions among objects; here the balanced schedule prevents premature collisions among actual addresses. No statement about asynchronous scans or proof quality.
