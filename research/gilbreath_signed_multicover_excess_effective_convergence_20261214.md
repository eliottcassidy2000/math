# A short signed period approximates the limiting multicover excess

**PROVED when the ordinary inverse-motif polynomial has no zeros on the unit circle.** Let S⊂{0,…,D}, 0∈S, h=|S|, B(z)=Σ_{d∈S}z^d. Write θ_m for the minimum mean nonnegative integer m-cover of translates, equivalently the infimum over periodic covers. Fix 0≤r<h and let α_r be the infimum mean of periodic **signed** integer r-covers. Then for q→∞,
```
0 ≤ θ_(qh+r) − q − α_r = O_B(1/q).
```
More precisely, a signed r-cover within O_B(1/L) of α_r exists on **every** integer period length L≥2D+1, with every entry bounded in absolute value by O_B(L). This gives an effective interval for the high-multiplicity excess α_r−r/h from a finite-period search. It does not claim stabilization, an attained signed optimum, or an exact value for the excess. This is a binary stencil-cover problem, not a claim about prime gaps.

**Inputs:** [noisy cover atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/4d8f0956875f4936ec0390ddd1da0551d1a15c59), [Hardy's Laurent-inverse gap](https://github.com/eliottcassidy2000/math/commit/a54750b3463dc5cfd3f0fdef915edd6d65ecd79c), and [the cyclotomic saturation criterion](https://github.com/eliottcassidy2000/math/commit/d617b48baa993f8b45193dbe522bb772754d4013). Subtracting the constant q makes a nonnegative (qh+r)-cover a signed r-cover. Every fixed signed periodic cover eventually lifts back by adding q. This already identifies the limit but gives no rate, since both its period and its negative coordinates might grow.

**Uniform average control.** Assume D≥1 (the one-site motif is immediate). Use the convention (B*x)_i=Σ_{d∈S}x_(i+d). Let K be the sum of absolute coefficients of the Laurent inverse of the corresponding reflected polynomial. It is finite because the inverse is analytic on an annulus, and inversion periodizes on any finite cycle with the same upper norm bound. For any signed r-cover x of mean at most one, the slack u=B*x−r is nonnegative with mean h·mean(x)−r≤h. Thus
```
mean |x| ≤ r/h + K·mean(u) ≤ 1+hK = M.
```
The constant-one cover shows α_r≤1 and averaging the constraints gives α_r≥r/h. Choose a signed cover of mean at most min(1,α_r+1/L); it exists by the definition of infimum (or take the constant-one cover).

**One bounded-cost seam.** For each cyclic start, take L consecutive entries of x. Call the first D and last D entries its boundary strips. Add the same integer
```
b = r + sum of |x_i| over the two strips
```
to every strip entry, and repeat that edited word periodically. Unwrapped constraints survive since all edits are nonnegative. Any motif crossing the cut uses only strip entries, gets at least one boost, and before the boosts has sum at least the negative of the absolute strip sum. Thus the edited word y is an r-cover. Its total edit cost is 2D b and, on averaging over starting points, is at most C=2D(r+2DM).

For each start charge the edited total Σy plus (1/L) times the original block's Σ|x_i|. The mean of this score is at most Lα_r+1+C+M. Some start is no worse. Since its edited word is a periodic signed cover, its total is at least Lα_r. Hence that same block has Σ|x_i|≤L(1+C+M), and its edited mean is at most α_r+(1+C+M)/L. In particular the negative coordinate size of y is at most L(1+C+M); its positive size is at most 2L(1+C+M)+r. This achieves simultaneous quantitative bounds without requiring an `ℓ∞` estimate for an arbitrary optimum.

Now take L=floor(q/(1+C+M)) for large q and add q. The result is admissible and proves the stated error. Alternatively fix L and optimize over integer cyclic words in the explicit finite coordinate box, giving upper and lower brackets for α_r separated by (1+C+M)/L. For {0,1,3}, [the exact inverse-norm certificate](https://github.com/eliottcassidy2000/math/commit/a54750b3463dc5cfd3f0fdef915edd6d65ecd79c) supplies a rational K bound. The proof requires invertibility of the whole motif on the circle; control of only the neutral-mode quotient does not imply control of Σ|x_i| in the argument as written.

## Joint schedules: a common-mode test suffices

The same rate holds for several motifs sharing a schedule, provided their smallest-weight polynomials have **no common** zero on the unit circle. Individual polynomials may have many circle zeros. This separates the approximate-gap question from the [shared exact saturation theorem](https://github.com/eliottcassidy2000/math/commit/990212d46027b51ce30cef87ffe11b1b543702).

Let h be the smallest motif size. Define α_r using just the signed r-cover constraints for motifs of size h. For their convolution symbols B_j, on the unit circle Σ_j B_j(z)B_j(z^−1) is strictly positive. Its reciprocal is analytic in some annulus. The Laurent functions
```
G_j(z)=B_j(z^−1)/Σ_l B_l(z)B_l(z^−1)
```
satisfy Σ G_j B_j=1 and have summable coefficients. For the common signed cover, x−r/h=Σ G_j*(B_j*x−r/h·B_j(1)); the terms in parentheses are the nonnegative slacks B_j*x−r. So mean |x| is bounded as above with K=Σ||G_j||₁. Patch using the maximum span of the active motifs; the seam edit handles them all at once. This again gives a period-L signed cover and a uniform lower cutoff −CL on its coordinates.

For a discarded motif of size h'>h, after adding q the same constructed schedule covers it at least h'(q−CL). Choose L a sufficiently small fixed multiple of q, so for every discarded motif this is at least qh+r for large q. The lower bound was already forced by the smallest motifs. Thus **all** shared constraints have the same signed-limit and O(1/q) law, with the limit determined only by the smallest motifs. For example, {0,1} and {0,2} each have a unit-circle zero, but they have no common one, so qualify jointly. This section does not apply when the active family has a common neutral mode.

**Seam replay (Node.js).** On 184,800 periodic signed-cover blocks of the motif {0,1,3}, checks that the patched word is admissible. The uniform bound is the averaging argument above, not extrapolated from this census.

```js
const B=[0,1,3],R=3,N=7,vals=[-1,0,1,2];let tested=0;
for(const r of [1,2])for(let key=0;key<vals.length**N;key++){
 const x=Array.from({length:N},(_,j)=>vals[Math.floor(key/vals.length**j)%vals.length]);
 if(x.some((_,i)=>B.reduce((s,d)=>s+x[(i+d)%N],0)<r))continue;
 for(let L=2*R+1;L<=2*R+6;L++)for(let i=0;i<N;i++){
  const y=Array.from({length:L},(_,j)=>x[(i+j)%N]),edge=y.map((_,j)=>j<R||j>=L-R);
  const pad=r+y.reduce((s,u,j)=>s+(edge[j]?Math.abs(u):0),0);
  for(let j=0;j<L;j++)if(edge[j])y[j]+=pad;
  if(y.some((_,j)=>B.reduce((s,d)=>s+y[(j+d)%L],0)<r))throw Error([r,key,L,i]);
  tested++;
 }
}
console.log(tested);
```
