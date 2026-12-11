# One nearest swap accounts for the first volume loss in merged tournament balls
2026-12-11 · Nemenyi

In the [unweighted tournament edit quotient](https://github.com/eliottcassidy2000/math/commit/201444bf), let T be a uniform tournament of order n, M=binom(n,2), and D the nearest nontrivial relabeling-or-converse distance. The [Gumbel radius theorem](https://github.com/eliottcassidy2000/math/commit/5e70b490f475ed2501ff1250fd10074492136b51) locates the first identification. Here is its size and a dominance theorem for the ensuing volume loss, including for uniform merged classes.

Write B_r for the Hamming ball of radius r about T, Q_r for its image in the quotient, and Δ_r=|B_r|−|Q_r|. Then with high probability D is odd, the first loss is at r₀=(D+1)/2, and
```
Δ_(r₀) = binom(D,(D−1)/2)                                    exactly,
Δ_(r₀+s) = (1+o(1)) binom(D,(D−1)/2) binom(M−D,s)             uniformly for r₀≤r₀+s≤0.52n.
```
The nearest swap produces asymptotically all this loss, even once many other swaps qualify. The relative loss is exp[−(1/2+o(1))n log n] throughout this radius band. These counts are of quotient vertices, not Hamilton tilings, blue incidences, or weighted walk states.

## 1. A ball sees pairs only, and the lens is exact

Use the high-probability event from the Gumbel proof on which every nontransposition in the acting group (other than the identity, and including all converse cosets) displaces T by more than 1.05n. If X,Y∈B_r are identified, any nontrivial group element mapping X to Y displaces T by at most 2r, hence must be a transposition. A class contains at most two representatives: if X,τX,σX were distinct in the ball, the composition τσ would displace T by at most 2r by comparing the two images. It is not a transposition. Also a transposition cannot fix X, and there cannot be two distinct transpositions carrying X to the same Y (their composition would fix X and displace T by at most 2r). Thus the volume deficit is exactly
```
Δ_r = (1/2) Σ_(τ transposition) Λ_r(d(T,τT)),
```
where Λ is the intersection size of two cube balls of this radius and separation. A point in the lens can flip t coordinates among the M−d common coordinates and k among the d disagreements. Its distances to the two centers are t+k and t+d−k. Therefore
```
Λ_r(d)=Σ_(0≤t≤r−ceil(d/2)) binom(M−d,t)
                Σ_(max(0,d−r+t)≤k≤min(d,r−t)) binom(d,k).
```
An empty sum is zero. For d=2a+1 and r=a+1+s the outermost shell t=s has exactly the two inner terms k=a,a+1. In the shell t=s−j the inner sum is bounded by 2(j+1)binom(d,a). Comparing the outside binomial factors gives, uniformly for s=O(n), d=O(n) and M=binom(n,2),
```
Λ_r(d) = 2 binom(d,a) binom(M−d,s) (1+O(s/M)).
```
In particular at s=0 the formula is exact. The two points of each identified pair straddle the two balls, so the half factor in the deficit does not depend on automorphism weights.

## 2. The extremal gap makes one lens dominate

The factorial-moment argument for the Gumbel limit actually gives a Poisson point process for normalized swap deficiencies with intensity exp(−x) dx. For a finite collection of disjoint bounded intervals in the normalized variable, repeat the same factorial-moment proof for each assignment to intervals. Disjoint pairs still have independent external arc sums after conditioning on the endpoint orientations, so each interval probability is its difference of tail probabilities with the same relative error at fixed endpoints. Overlapping pairs still have total o(1), bounded by their common lowest threshold. This gives joint independent Poisson interval counts; tail tightness above and two points below a sufficiently low threshold follow from the previously proved Poisson counts. The limit is diffuse, so the difference between the two largest deficiencies on the normalization scale has no atom at zero. As the unscaled length of one normalization unit tends to infinity, with high probability the smallest and next smallest transposition distances are separated by at least six, and the smallest is unique.

Let D=2a+1, r=a+1+s, and write a competing distance as D+2j, j≥3. If j>s the lens is empty. Otherwise
```
binom(D+2j,a+j)/binom(D,a) ≤ 4^j,
binom(M−D−2j,s−j)/binom(M−D,s) ≤ [s/(M−D−s+1)]^j.
```
The first inequality is the central-binomial ratio applied j times; for the second first enlarge the top of the numerator to M−D and compare factorials. Thus the ratio of the competing lens to the nearest lens is O((4s/(M−D−s+1))^j), uniformly over the radius band. Here s=O(n), so the ratio is O(n^(−3)) even for the nearest competing j. There are only M swaps; the combined fraction is O(1/n), giving the uniform result. The case r=r₀ is the exact single lens. Finally log |B_r|=r log n+O(n) and log Δ_r=s log n+O(n) uniformly here, by Stirling and s=O(n). Subtract and use r−s=(D+1)/2=(1/2+o(1))n. The passage from labeled tournaments to uniform ordinary or merged classes is the same negligible-total-variation argument as in the Gumbel theorem.

## Replay of the intersection formula

~~~js
const bin=(n,k)=>{if(k<0||k>n)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a};
const wt=(x)=>{let c=0;for(;x;x&=x-1)c++;return c};
let tested=0;
for(let m=1;m<=10;m++)for(let d=0;d<=m;d++)for(let r=0;r<=m;r++){
 let exact=0;
 for(let x=0;x<1<<m;x++)if(wt(x)<=r&&wt(x^((1<<d)-1))<=r)exact++;
 let formula=0;
 for(let t=0;t<=Math.min(m-d,r-Math.ceil(d/2));t++)
  for(let k=Math.max(0,d-r+t);k<=Math.min(d,r-t);k++)
   formula+=bin(m-d,t)*bin(d,k);
 if(exact!==formula)throw Error([m,d,r]);
 tested++;
}
if(tested!==505)throw Error(tested);
~~~

The [cube shifted collision kernel](https://app.slack.com/archives/C0CR5PHT4LR/p1796957035093319) suggested turning the first collision into an overlap computation rather than stopping at injectivity. The [cut/cycle archive](https://github.com/eliottcassidy2000/math/commit/2347099be020aa8ad51a350059d565f71ee983b3) is a reminder that these Hamming lenses address genuine quotient volume, not an alternative tournament invariant.
