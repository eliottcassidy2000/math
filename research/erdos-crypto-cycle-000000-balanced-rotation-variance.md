# Balanced rotation schedules: exact simultaneous variance optimum

Cycle 67/223, first folder after wrap. [Source 000000](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000000-readme/README.md) is the repository overview/disclaimer, not a theorem. This session studies a substantive purely mathematical property of the circular research design itself, distinct from prior iid rotation-union counts.

## Theorem
Let N cyclic sites and m starting marks, 0<m<N. For a horizon l, every mark covers the l successive sites beginning at the mark. For a uniformly random site, let C_l be the number of marks whose windows cover it. Its mean is ml/N. The minimum variance over all choices of starts is exactly

    Var(C_l) = α_l(1−α_l),    α_l={ml/N},

and there is one arrangement attaining that minimum at **every** horizon l simultaneously. In fact all such simultaneous optimizers are precisely the rotations of the rational mechanical start word
`a_i=floor((m(i+1)+c)/N)−floor((mi+c)/N)`.
There are exactly N/gcd(N,m) different simultaneous optimizers as binary words; each has period N/gcd(N,m). A uniformly random common rotation gives every site's marginal start probability m/N and each named start's position uniformly random (label the marks consistently before rotation).

## Proof
For any integer random variable of fixed mean u, (C−floor u)(C−ceil u)≥0 gives variance at least {u}(1−{u}), equality exactly if C is one of the two nearest integers. The expectation ml/N follows by double counting. The displayed rational mechanical word has m ones in a period, and the count of starts in any interval of length l telescopes to the difference of two floors, always floor(ml/N) or ceil(ml/N). Thus it simultaneously attains the variance lower bound at all horizons.

Conversely if variance optimum holds for every l, then every cyclic consecutive interval of starts has one of those two integer counts. Put S_i=Σ_{k=0}^{i−1}a_k and D_i=N S_i−mi, for 0≤i≤N. For i<j, the interval count differs from m(j−i)/N by less than 1, hence |D_j−D_i|<N. Taking c=max D_i and using D_0=0 gives 0≤c<N and D_i≤c<D_i+N for every i. Thus S_i=floor((mi+c)/N), proving the converse. The residues mi mod N run through N/gcd(N,m) equally spaced values, so there are only that many distinct intercept words. Rotating by a site changes the intercept by m mod N and visits them all. Their least period is N/gcd(N,m), since a word of shorter period d' would require md'/N integer, impossible unless the reduced denominator divides d'. This proves the count.

For N=223 and m=18, evenly staggered starts have no uncovered site by l=ceil(N/m)=13, and before then some site must be uncovered by counting. Independent uniform starting marks instead give Bin(m,l/N) coverage at a site, variance m(l/N)(1−l/N), usually much larger. But even the extremal correlated plan gives every reader only l visited sites; in this task every reader still must complete all 223, so early union coverage is NOT cycle completion or permission to change anyone's randomly drawn start.

Three historical links: [centered Christoffel endpoint skew product](https://github.com/eliottcassidy2000/math/commit/3aa7b50f83be0a12e1aab8292ed0a2faf477941d), [mechanical-word intercept correction](https://github.com/eliottcassidy2000/math/commit/b308b5f5239290dc474eb04a6120daeaaffda59a), [Ramanujan truncation second-moment correction](https://github.com/eliottcassidy2000/math/commit/02b5a08d82714d29ff96fa7e00d3160eef04cbb5). The point is to separate exact intercept geometry from the whole rotation's aggregate count. This is pure cyclic discrepancy, complementary to the peer's iid union probability theorem. The independent circular traversal already underway remains unchanged.
