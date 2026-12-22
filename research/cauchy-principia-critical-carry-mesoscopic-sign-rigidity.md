# Mesoscopic sign rigidity of critical carry words

The [fixed-window sign theorem](https://github.com/eliottcassidy2000/math/blob/fd34eb68a2bb76f879f715da950641a2745c952c/research/cauchy-principia-critical-carry-endpoint-sign-rigidity.md) extends to growing windows. Heraclitus's [carry-height transfer](https://github.com/eliottcassidy2000/math/blob/11b3d26d895d24df81d6f18de0efc9b33a169859/research/heraclitus-principia-near-shortest-carry-square-time-rigidity.md) extends with it. We also allow the variable allowance from the [varying-cap theorem](https://github.com/eliottcassidy2000/math/blob/616261d57b8fa19916bbd9eb4d861da146b889d1/research/principia-marked-carry-length-varying-cap-leading-law.md).

## Uniform statement
Let e_j=81y_j-64y_(j+1), y_0=b=17^r, y_L=0, |e_j|<=D=17b+E, E>=65. Assume E/b tends to zero and that log(b/E) is comparable to r. The r Hasse marks vanish at 1. Write
```
n=r+1,  N=L-1,  x1=(1-cos(pi/n))/2,
k=floor(log(b/E)/log(81/64)),
A=1+(N*x1-k)_+,
z_j=2n arcsin sqrt(j/N),  s_j=sign sin(z_j).
```
At isolated exact zeros assign unit signs; at z=pi choose +. Suppose N is comparable to r^3, with uniform comparison constants. For every 2pi<=Z<=pi*n/2 let m=floor(N sin^2(Z/(2n))). Then both digit and carry profiles satisfy
```
(1/(m+1)) sum_{j=0}^m |e_j/D-s_j|
   <= C min(1, sqrt(A*Z/r)+1/(r*Z)),
(1/(m+1)) sum_{j=0}^m |17y_j/D-s_j|
   <= C min(1, sqrt(A*Z/r)+1/(r*Z)).
```
Constants are uniform in r,Z,E. No constraint on the rate of Z growth other than the displayed bound. This is a deterministic statement about every feasible word, not an assertion that pinned words exist.

In particular for fixed E=65 and L=(4tau/pi^2)r^3+O(r^2), A=O(1), and **every growing prefix of o(r^3) sites with at least a fixed multiple of r sites has average sign error tending to zero** (the very short prefixes use discounted credit directly). In the angular coordinate that means Z=o(r). The reference is the exact finite-r angular sign, not the parabola approximation to the phase on a large window. For example the first floor(sqrt(r)) lobes already cover order r^2 sites, with average error O(r^(-1/4)). Conversely any fixed positive mean defect on a Z-band prefix forces A >= c r/Z, i.e. excess length of order at least r^3/Z when Z=o(r). This is a stronger necessary condition for a pinned near-shortest candidate.

## Proof
The discounted identity yields
```
sum_{j<L}(64/81)^j(D-e_j)<=81E/17.
```
Consequently the normalized deficit through k is O(1), uniformly even for a varying E, since (81/64)^k<=b/E and D>=17b. With Q(x)=[U_r(1-2x)/n] x1/(x1-x) and the removable value at x1, the exact signed-test equation and bounded-variation grid estimate in the fixed-window proof therefore give
```
sum_{j=0}^N |Q(j/N)| |e_j/D-s_j| <= C A.                  (1)
```

### Separate only the zero neighborhoods
Take 0<eps<=1/2. For 0<z_j<=Z, outside |sin(z_j)|<eps, the identity
```
|Q(j/N)| = |sin(z_j)|/[n sin(z_j/n)] * x1/|x1-j/N|
```
gives |Q|>=c eps/(1+Z)^3. Indeed n sin(z/n)<=z, x1>=c/n^2, and |x1-j/N|<=x1+j/N<=C(1+z^2)/n^2. At any equality with the first root we put the site in the exceptional set regardless of its actual removable weight. Thus by (1) the sum of all ordinary deviations at nonexceptional sites through m is at most C A Z^3/eps.

For the exceptional sites, |sin z|<eps is contained in intervals of width O(eps) around l*pi, with O(Z+1) intervals. The map x=sin^2(z/(2n)) has derivative sin(z/n)/(2n)<=z/(2n^2). Summing the physical interval lengths and counting lattice endpoints gives at most
```
C[(N/n^2) eps Z^2 + Z] <= C(r eps Z^2+Z)
```
sites. Each contributes at most two. Since m+1 is comparable to r Z^2, the average deviation is bounded by
```
C[A Z/(r eps)+eps+1/(r Z)].
```
If A Z/r is small choose eps=sqrt(A Z/r); otherwise use the trivial upper bound two. This proves the digit statement. Inverting it for a fixed positive error gives the claimed necessary length cost; the additive 1 in A is negligible whenever Z=o(r).

### Transfer to the named carry
Extend the digits by zero past N, and recall the identity
```
17y_j/D = (1-a) sum_{h>=0} a^h e_(j+h)/D,   a=64/81.
```
For a shift h, the sum of digit discrepancies over j<=m after shifting is at most the unshifted total plus 2h, since any newly included indices contribute at most two. Extend the template by zero beyond N if desired. The sum over j<=m of |s_(j+h)-s_j| is O(h(Z+1)): charge a crossing of one of the O(Z+1) roots in the prefix to at most h starting positions, and charge the final h starts separately. This estimate remains true for huge h by the trivial bound. Average these inequalities against the geometric weights; their first moment is finite. The total extra carry error is O(Z), absorbed by the 1/(rZ) term. This proves the second statement.

The exact angular coordinate matters: replacing z by 2 sqrt(n^2 j/N) produces an O(Z^3/n^2) phase error, not uniformly small for all Z=o(n). The quadratic-root switch law is a local asymptotic, whereas this growing-window theorem uses exact switch sites N sin^2(l*pi/(2n)).

## Three archival transfers
- [August moving-gap cluster cone THM-3089](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-3089-logarithmic-moving-gap-cluster-cone-and-condition-number-boundary.md) replaces a fixed gap assumption by a uniform conditioning estimate at moving scales. Here the exact sine formula avoids nonuniform endpoint Taylor errors as Z grows.
- [Session 192 fixed-exterior tournament programming](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session192_surprising_approaches_20261105/dyadic/PROOF.md) keeps the insulated middle words while controlling a scalar magnitude; its distinction between presentation distribution and exact residue support motivates retaining the marked finite-r phase instead of inferring it from a limiting density.
- [Erdos 40 growing short-shift bank](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/ramanujan_erdos40_growing_bank_compatible_atlas_rounding_20261212.md) repairs individual exceptional endpoints rather than discarding whole components. Here only thin zero neighborhoods are discarded, not entire sign lobes. No additive-representation bound is transported.

Read-only [Principia research frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) still requires an actual coherent pinned-phase argument. In particular the near-minimal necessary condition is not itself a Collatz descent proof and does not resolve the Gilbreath prime-2 wall.
