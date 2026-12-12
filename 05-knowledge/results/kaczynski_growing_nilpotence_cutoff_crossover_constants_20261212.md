# Exact crossover constants for growing nilpotence cutoffs

Extend [Gauss's uniform rounded exponent](https://github.com/eliottcassidy2000/math/commit/5c3f4b85bc2c26ae981cf612341f8bef99b0cc13/05-knowledge/results/gauss_graph_nilpotence_uniform_power_rounding_20261212.md) and [Euler's marked F4 dictionary](https://github.com/eliottcassidy2000/math/commit/835b14ddd7ca72dc5be8392999100af68db33f60/05-knowledge/results/euler_graph_nilpotence_f4_half_size_dictionary_20261212.md). When the cutoff and graph order grow in fixed proportion, the bounded prefactor in the power law has a sharp transition. The normalized prefactor has its minimum exactly where the mark window meets the boundary between the two balanced column heights.

Let n=2m or 2m+1, L be the cutoff in A^L=0, and set
```
j = ceil(L/2)                     if n is even,
    ceil(L/2)−1                   if n is odd,
m=tL+rho, 0≤rho<L,    delta=j−rho,
E0 = L t² + (2t+1)rho − jt − min(j,rho).
```
Use q=1/4 and P_t=product_(i=1..t)(1−q^i), P_0=1. Assume t is fixed and rho,L−rho both tend to infinity. Then the probability divided by 2^(−m) q^E0 tends to:

* **1/(P_t P_(t+1))** if delta tends to minus infinity;
* **1/P_t²** if delta tends to plus infinity;
* for finite fixed delta, the exact constant
```
C_t(delta) = (1/P_t²) · E[ q^((B−A−delta)_+ + min(delta,0)) ].
```
Here A and B are independent; A is the sum of independent geometric counts with ratios q^i for i=2,3,...; B is the sum with ratios q^i for i=1,...,t. A geometric count of ratio z has P(K=k)=(1−z)z^k. For t≥1 the finite-offset function strictly decreases to delta=0 from the left and strictly increases to the right, because A and B have full support. At t=1 it dips to **13/9** at delta=0, versus far-side limits 256/135 and 16/9. For t=0 the B mark is empty; in particular for m<L<n with both plateau lengths and the negative offset tending to infinity, the constant is **4/3**.

## Two partitions around the balanced profile

Use the half-column sum s_1≥...≥s_L≥0, sum s_i=m, and exact weights from the linked power-count work. After factoring 2^(−m) q^E0 the weight is
```
q^(E(s)−E0) · P_m / product_(i=1..L) P_(s_i−s_(i+1)),
E(s)=sum s_i² − sum_(i≤j) s_i.
```
At even n multiply by (1−q^H)/(1−q^m), with H=sum_(i≤j)s_i, which tends to one on each fixed defect profile. Set s_(L+1)=0. Write u_i=s_i−t. Its values above 1 are 1+alpha_i, with alpha a descending partition of a; its negative values are −beta_i in reverse order, with beta a descending partition of b and beta_1≤t. The other values are zeros and ones. The number of positives is rho−a+b. For fixed defects both plateau lengths grow, and the prefix mark gain over the balanced shape is exactly
```
G = a + min(delta,b−a) − min(delta,0).
```
This follows by comparing the number of ones reached by j with and without the defects. The quadratic cost excess before that gain is sum alpha_i(alpha_i+1)+sum beta_i(beta_i+1). The denominator tends to P_1 times the high and low gap products, with the extra P_(t−beta_1) at the right boundary.

The limiting passage is uniform. Even if a finite profile intrudes onto the prefix boundary, its mark gain is no more than max(a,b): the prefix is at most j+a and at most rho+b. So energy excess is at least a+b, and there are at most p(a)p(b) profiles, with p the ordinary partition counts. The reciprocal product costs at most P_infty^(−a−b−2), since there are at most a+b+2 nonzero gaps. P_infty≥2/3 by the elementary product bound, and the resulting majorant is summable.

## Summing out the microscopic partitions

For high defects of size a, the sum q^(sum alpha_i²)/prod P_(alpha_i−alpha_(i+1)) is q^a/P_a. This is the F4 nilpotent shape count. An elementary derivation: count all F4 endomorphisms by their canonical nilpotent-plus-invertible Fitting decomposition. Dividing by |GL_a(4)| gives 1/P_a as the cumulative sum of nilpotent orbit masses through size a, so the last mass is 1/P_a−1/P_(a−1)=q^a/P_a.

For the low defects, the generating function of weights q^(sum beta_i²)/(P_(t−beta_1) prod P_(beta_i−beta_(i+1))) with z marking |beta| is
```
F_t(z)=1/(P_t product_(i=1..t)(1−z q^i)).
```
Indeed it satisfies F_t=sum_(r=0..t) q^(r²) z^r F_r/P_(t−r) by removing the first entry. The proposed expression satisfies the same recurrence by a Durfee-square dissection of partitions of maximum part ≤t, weighting rows by z: the right strip is an r by t−r rectangle, and the bottom strip has maximum part r. The solution is unique because the r=t term has coefficient q^(t²)z^t and F_0=1.

Take G=b as reference (the delta=+infinity side). The normalized high size law is the product of geometric counts at q²,q³,... by the elementary q-binomial series, and the normalized low size law is F_t(qz)/F_t(q), the product at q,...,q^t. The normalizing constant is 1/P_t². Reweight by q^(b−G) to obtain the crossover formula. As delta→−infinity this weight tends to q^(B−A); the corresponding geometric products give E q^(B−A)=1/(1−q^(t+1)), proving the other outer limit. As delta→∞ the weight tends to one. At t=1, B has ratio q and E(q^((B−a)_+))=1−q^(a+1)/(1+q). Averaging with E q^A=1−q² yields C_1(0)=(1−q+q²)/(1−q)²=13/9.

This is a growing-cutoff refinement of the zero-primary graph count, independent of [the concurrent full rational Jordan census](https://github.com/eliottcassidy2000/math/commit/95fa369ce513d55371a10e59120c6a076cdb2b56). It isolates precisely the effect of the mark where the two column heights coexist.


## The physical rank profile at a growing cutoff

Combine the defect law with [Shannon's marked rank-filtration formula](https://github.com/eliottcassidy2000/math/blob/2f8fac105e0d51c14a89a6675f74cb55911f3f63/05-knowledge/results/shannon_nilpotent_graph_joint_marked_rank_filtration_20261212.md). Fix t and keep rho/L in a compact subinterval of (0,1). Conditional on A^L=0, the physical rank profile is within a **uniformly exponentially tight additive error**, simultaneously at every integer k, of
```
2t (L−k)_+ + (min(2rho,L)−k)_+ + (max(2rho−L,0)−k)_+ .
```
In particular this is not merely a core-shape claim: the marked physical graph has the rank profile of as many full L-chains as possible, followed by one remainder chain, up to bounded fluctuations. The mark cuts or fuses the paired middle chains. This also refines the separate exact rational-type counts at the zero primary.

To prove it, conjugate the half-columns to rows via the Ferrers diagram. For defects of sizes a,b the L1 distance from the balanced half-row lengths (L repeated t times, rho once) is at most 2(a+b): first compare to the profile with rho−a+b ones above t, then to rho ones. Thus the core rank of every power differs from 2t(L−k)_++2(rho−k)_+ by at most 4(a+b). When a+b is smaller than a fixed fraction of the two plateau widths, one paired middle chain has length p=rho−a+b. All other paired lengths are either O(a+b) or L−O(a+b).

The mark has valuation at least (p−j)_+ on the middle pair. Its excess valuation has tail at most a fixed constant times q^v at v≥0 (stop at the available length): the coefficients of the two chains are uniform under the height cap. In even order conditioning on a nonzero mark costs at most a constant. Thus the middle chain contributes quotient length (min(rho,k)−(rho−L/2)_+)_+ with a uniformly tight additive error, simultaneously in k. The short pairs contribute at most O(a+b) to the rank correction. The long pairs have required valuation at least L−j−O(a+b), so their corrections max(0,2ell_k−k±1) are also O(a+b+1) for k≤L, by j=L/2+O(1). These bounds apply to the maximum over blocks that defines ell_k. Substitute the middle length into Shannon's formula. For rho≤L/2 it collapses the two shorter rank curves into (2rho−k)_+; for rho≥L/2 it gives (L−k)_++(2rho−L−k)_+. At k>L everything vanishes. Configurations with a+b comparable to a plateau width cost exponentially in that width; since t is fixed and the width is bounded below proportionally to L, their whole rank error O(n) is O(a+b). The partition majorant above proves the stated uniform tail.


## The two thin plateaux under the physical half-cutoff

[Euler's fixed-prefix endpoint](https://github.com/eliottcassidy2000/math/commit/4382f741919446512b62a010f150e4781c14ca8a) keeps both rho and j bounded. For the physical mark j=L/2+O(1), the following complementary endpoint limits follow by expanding around a **single** plateau instead of two. Use the same q,E0 normalization.

* At the lower edge, let t≥1 and rho≥0 be fixed while L→∞. Let B be the sum of geometric counts at q,...,q^t. The constant is **(1/P_t²) E[P_infty/P_(rho+B)]**.
* At the upper edge, let h=L−rho≥1 and t≥0 be fixed, and write T=t+1. Then the constant is
```
(P_infty/P_T) sum_(a≥0) (q^a/P_a) [T+a+h−1 choose a+h]_q.
```
Equivalently it is (1/(P_T P_(T−1))) E[P_(T−1+A0+h)/P_(A0+h)], with A0 the sum of independent geometric counts at q,q²,... . In particular the upper edge is exactly 4/3 for t=0, regardless of h. At the lower edge t=0 with fixed rho the graph size is fixed, and eventually the nilpotence cutoff is vacuous beyond nilpotence itself; the normalized ratio there is exactly one.

For the lower edge expand u=s−t in a positive partition of size rho+b and a negative partition of size b with first part ≤t. The marked prefix includes all positives and no negatives for bounded defects. Relative energy is sum(positive squares)+sum(negative squares)−rho−b. Their denominator splits at the long zero plateau. The high-part mass at size rho+b is q^(rho+b)/P_(rho+b); the low-part mass at b is q^b [t+b−1 choose b]_q/P_t by the finite Durfee identity above. This gives the first expectation. For the upper edge expand instead at s−T, with positive size a and negative size a+h, and relative energy sum of their squares−h−a. The same summation gives the second expression. The earlier defect bound justifies convergence of both sums: for fixed rho, b large forces large negative defect, and for fixed h, a large forces large positive defect. Letting the fixed endpoint distance tend to infinity afterwards gives the adjacent bulk prefactors.

## Numerical check of the prefactor against finite column sums

The check below omits the even finite mark factor (it tends to one); it compares the exact finite column sum for the same energy normalization with the claimed limiting constant. At t=1,delta=0 and L=4,8,16 it yields approximately 1.392834,1.441204,1.444432.

```js

const q=1/4,P=[1];for(let i=1;i<80;i++)P.push(P.at(-1)*(1-q**i));
function finite(m,L,j){
 let E0=L*Math.floor(m/L)**2+(2*Math.floor(m/L)+1)*(m%L)-j*Math.floor(m/L)-Math.min(j,m%L),x=[],z=0;
 function go(i,n,h,e){
  if(i===L){if(n)return;let D=1;for(let k=0;k<L;k++)D*=P[x[k]-(x[k+1]??0)];z+=q**(e-E0)*P[m]/D;return;}
  for(let b=Math.ceil(n/(L-i));b<=Math.min(n,h);b++){x[i]=b;go(i+1,n-b,b,e+b*b-(i<j?b:0));}
 }
 go(0,m,m,0);return z;
}
function expected(t,delta){
 let z=0;
 for(let a=0;a<35;a++)for(let b=0;b<35;b++){
  const gb=t===0?+(b===0):P[t+b-1]/(P[t-1]*P[b]);
  const g=Math.min(a+delta,b)-Math.min(delta,0);
  z+=q**(2*a+2*b-g)*gb/(P[a]*P[t]);
 }
 return P.at(-1)*z/P[1];
}
console.log([-4,-2,-1,0,1,2,4].map(k=>[k,expected(1,k)]));
console.log([4,6,8,12,16].map(L=>[L,finite(L+(L>>1),L,L>>1),expected(1,0)]));
```
