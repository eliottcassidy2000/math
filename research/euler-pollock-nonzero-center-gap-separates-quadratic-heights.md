# One unit of center separation changes the Pollock shell from sparse to nearly injective

The [archived Pythagorean hinge](../05-knowledge/results/pollock_hadwiger_pythagorean_hinge_20261129/README.md) reports five-tetrahedral representations through 10^7 for its union of two-center gaps 0,1,2. The existing density-zero proof concerns gap zero. Here is a uniform result *within each individual height shell*: for every fixed e>0, almost all ordered offset pairs at centers k,k+e have distinct heights. This is a concrete consequence of breaking the square's 90-degree exchange symmetry.

Let F(x)=(x³−x)/6 for x≥1 and hold the fifth index y fixed. Two reflections about centers k,k+e give five positive-or-zero tetrahedral values of height
```
2F(k)+2F(k+e)+F(y)+k a²+(k+e)b²,
0≤a<k, 0≤b<k+e.
```
Zero summands are omitted; the proof is unchanged if the endpoints of the allowed offset intervals are trimmed by one to make every summand positive (take y≥2). For fixed e>0 the number of genuinely different heights is
```
k(k+e) − O_(e,ε)(k^(1+ε)).
```
The bound is uniform in y. More generally the same collision bound applies to any subset of the offset box, so a prescribed solid-parity subbox loses at most that many heights.

**Proof.** If distinct pairs collide, b≠b′ (otherwise a=a′). Put g=gcd(k,e), m=k/g. Then m divides (b−b′)(b+b′). For each u=b−b′≠0, the sum v=b+b′ is restricted to multiples of m/gcd(m,u). With b,b′=O_e(k) this leaves O_e(1+gcd(m,u)) choices. Summing over O_e(k) differences gives O_e(k τ(m)) pairs, using gcd(m,u)≤Σ_(d|m,d|u)d and summing over nonzero u. For each pair,
```
(a−a′)(a+a′) = ((k+e)/k)(b′²−b²)
```
is a nonzero integer of size O_e(k²), leaving O_(e,ε)(k^ε) factor choices. Absorb both divisor bounds into the displayed error. Every repeated height contributes at least its excess multiplicity to the collision count.

For e=0 the residual instead reduces to the Gaussian norm a²+b², with only O(k²/√log k) distinct heights by the [Landau–Ramanujan estimate](https://msp.org/ant/2023/17-3/ant-v17-n3-p06-p.pdf). Thus *at every sufficiently large center* breaking the swap generates a logarithmic-factor improvement in distinct positive five-term heights. This does not imply that the union of the shells is cofinite: intersections between different centers and singleton indices and the positioning of the remaining holes are not controlled. In the fixed-gap formulation this isolates the useful leverage: keep the parity charts and the split pair, and compare **holes across shells** rather than tuple multiplicity within any one shell.
