# A perfect Moore-57 coloring forces a pentagon ledger and paired induced spectra

This examines [Euler's equality case for minimum sign energy](https://github.com/eliottcassidy2000/math/blob/6d52b366dd2a05d0d46e260a9736ccf50ffc198c/research/moore57-product-energy-perfect-coloring-gap.md), not existence of a Moore graph or of the coloring. Assume a Moore-57 graph has the balanced-energy coloring with classes 0 and 1 of sizes 1650 and 1600, and neighbor quotient ((25,32),(33,24)).

**Results.** Exactly **1,492,800** pentagons are monochromatic. All eight binary dihedral pentagon counts are determined by the number H in the larger class, and
```
618918 <= H <= 1042105.
```
On the spectral side the two induced graphs must contain at least **130** and **80** copies of adjacency eigenvalue 7, respectively. After deleting their constant eigenvalues and these forced copies, the remaining two multisets of size 1519 are paired exactly by x ↦ −1−x.

## The local-to-global pentagon extension

In a Moore graph every nonbacktracking three-edge path belongs to a unique pentagon: its endpoints are nonadjacent (otherwise there is a four-cycle), and their one common neighbor completes the cycle. That neighbor is not an interior vertex by girth. Consequently the number P(a,b,c,d) of directed length-three paths of a prescribed color word is
```
n_a Q_ab (Q_bc−[a=c]) (Q_cd−[b=d]).
```
Let W(w) count directed, based pentagons of a particular five-bit word w. The path extension gives W(abcd0)+W(abcd1)=P(a,b,c,d). Rotate the target position around the polygon and use the same identity to replace any one 1 by 0, at cost of changing sign. Thus every W(w) is its explicit alternating path sum plus (−1)^|w|·W(00000). For the table below, W(00000)=10H. Each nonconstant word's dihedral orbit contains exactly five words, so dividing W by 2 counts unbased unoriented cycles of its type. For either constant word divide by 10.

| Representative | Unoriented count |
| --- | ---: |
| 00000 | H |
| 10000 | 11880000−5H |
| 11000 | 3960000+5H |
| 10100 | 9240000+5H |
| 11100 | 11880000−5H |
| 11010 | 16948800−5H |
| 11110 | 2692800+5H |
| 11111 | 1492800−H |

So this is one integer parameter, not eight independent counts or one aggregate count. No claimed existence for any value of H.

## The induced spectra pair, with compulsory surplus

Write A₀,A₁ for the two induced adjacencies and M for the cross-incidence matrix. In A²+A=56I+J, the two diagonal blocks give MMᵗ=56I+J−A₀−A₀² and its counterpart, while the off-diagonal block gives A₀ M+M A₁+M=J. For each color restrict to vectors of sum zero. The cross maps preserve these subspaces by the quotient row sums. On the nonzero singular spaces Mᵗ carries an eigenvector of A₀ at x to an eigenvector of A₁ at −1−x, with a reciprocal isomorphism. Its kernel can occur only at x=7 or −8, from 56−x−x²=0. The same holds reversing the roles.

To read the net kernel difference, compare 2A₀+I with −(2A₁+I), both on their sum-zero spaces. The paired spaces cancel from the dimension and trace differences. The remaining excess multiplicities Δ₊,Δ₋ at +15 and −15 satisfy:
```
Δ₊+Δ₋ = (1650−1)−(1600−1) = 50,
15(Δ₊−Δ₋) = (1650−51)+(1600−49) = 3150.
```
Hence Δ₊=130, Δ₋=−80. This means the unreflected adjacency at 7 has at least 130 copies in the first class and at least 80 in the second. Removing these and the constant eigenvalues leaves the exact mirrored 1519-dimensional spectra.

## Positive quartics bound the free count

For either induced d-regular graph of order n, all nonconstant eigenvalues lie in [−8,7]: extend a sum-zero vector by zero to the parent graph and use its Rayleigh bounds. Its first five nonconstant moments (orders 0 through 4) are
```
m = (n−1, −d, nd−d², −d³, nd(2d−1)−d⁴).
```
The trace-four formula uses the absence of a four-cycle. The fifth moment plus d⁵ counts ten times the pentagons inside that color, since girth at least five makes every closed odd walk of length five a pentagon.

For every linear p(x), the sum over the nonconstant spectrum of (7−x)(x²−p(x))² is nonnegative. Put s_i=7m_i−m_(i+1); optimizing p by its 2×2 Gram matrix gives
```
m₅ <= 7m₄ − (s₂³ − 2s₁s₂s₃ + s₀s₃²)/(s₀s₂−s₁²).
```
The denominators are strictly positive in both charts. Integer rounding after adding d⁵ and dividing by ten gives respective caps 1,042,105 and 873,882. Combining them with the exact sum gives the announced interval for H.

```js
const n=[1650,1600], M=[[25,32],[33,24]];
function paths(a){
 return n[a[0]]*M[a[0]][a[1]]*(M[a[1]][a[2]]-+(a[0]===a[2]))
                           *(M[a[2]][a[3]]-+(a[1]===a[3]));
}
function pent(w){
 const z=w.slice();let a=0,b=1;
 for(let i=0;i<5;i++)if(z[i]){
  a+=b*paths([1,2,3,4].map(j=>z[(i+j)%5]));b=-b;z[i]=0;
 }
 return [a,b];
}
const reps=["00000","10000","11000","10100","11100","11010","11110","11111"];
const expected=[0,23760000,7920000,18480000,23760000,33897600,5385600,14928000];
reps.forEach((w,i)=>{if(pent([...w].map(Number))[0]!==expected[i])throw Error("bracelet");});
function upper(N,d){
 const m=[N-1n,-d,N*d-d*d,-(d**3n),N*d*(2n*d-1n)-d**4n];
 const s=i=>7n*m[i]-m[i+1],g=s(0),h=s(1),j=s(2),u=s(2),v=s(3);
 const det=g*j-h*h, delta=j*u*u-2n*h*u*v+g*v*v;
 return ((7n*m[4]+d**5n)*det-delta)/(10n*det);
}
if(upper(1650n,25n)!==1042105n || upper(1600n,24n)!==873882n)throw Error("spectral caps");
```

**Archive transfers.** [The March Burnside run](https://github.com/eliottcassidy2000/math/blob/a1e827f618dd6850052af16d097fe3044eed9bb3/05-knowledge/results/P7_burnside.out) tracks fixed perspectives rather than merely labeled objects; here constant and nonconstant words must be divided by different orbit sizes. [Chan–Pak's fixed-short fiber ledger](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) fixes small cycle-type data before claiming interval capacity; the analogous interval here is bounded via positive spectral tests, not claimed fully realizable. [The marked Tate boundary](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) retains the integral defect at a comparison kernel; here the spectral comparison is exact away from its kernel, whose signed endpoint excesses 130 and −80 must be kept separately.
