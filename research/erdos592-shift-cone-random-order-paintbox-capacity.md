# Arbitrarily correlated random total orders do not beat 28/43 on shift cones

2026-12-12. [Fermat's 28/43 construction](https://github.com/eliottcassidy2000/math/blob/234e8264a2709091e7c0a2d72f70a2869ed48af5/05-knowledge/results/fermat_erdos592_shift_cone_ordered_tag_palette_28_over_43_20261212.md) is optimal for mixtures of i.i.d. oriented-tag palettes. This note removes the i.i.d. assumption entirely for **order-based** palettes. The bracket for unrestricted isolated cones remains [28/43,29/44](https://github.com/eliottcassidy2000/math/blob/86283a49dcfeb3e97bd2e9d1071470320ffe4798/research/erdos592-darby-hilbert-neutral-pivot-edge-bound.md).

## Model and result

Choose an arbitrary random strict total order ≺ of the shift labels 1,2,… . It can have nonstationary, arbitrarily dependent ranks and need not come from tags in any fixed alphabet. Omit spoke (i,j), i<j, exactly when i≺j. Keep every base edge that has at least one missing spoke, the maximal triangle-free choice for those spokes. No scheme of this kind has uniform edge retention greater than **28/43**. The same upper bound holds in the limit for growing finite shift cones, even when order laws are chosen separately for each size.

This is a different restriction from i.i.d. oriented tags: here orders may have arbitrary dependence, but their omission comparisons must be transitive in the total-order sense. The proof yields uniqueness of the optimal **spreadable** law up to the immaterial positions of its blocks. It makes no claim of a complete coloring of the actual Darby graph or a solution of [Erdős #592](https://www.erdosproblems.com/592).

## From any order to a spreadable order

Uniform coverage ε gives, for every i<j, Pr(i≺j)≤1−ε. For every i<j<k it gives Pr(i≺j or j≺k)≥ε. These are cylinder inequalities. For each k and each precision r, color the k-element index subsets by the order-pattern probability vector rounded to a mesh 1/r. It is a finite coloring. Successive infinite Ramsey thinnings, one for each (k,r), make each rounded vector constant along a sufficiently late tail of a diagonal subsequence. For any fixed k, pattern probabilities of all k-tuples far enough into this diagonal subsequence converge uniformly to the same vector. The vectors are consistent under deletion of any positions, since the underlying order restrictions are consistent. They therefore define a *spreadable* random order, meaning one whose finite laws are unchanged under every increasing index restriction. The coverage inequalities pass to its law. If only arbitrarily large finite cones were available, first take a diagonal limit of their finite restrictions to obtain an order on the natural labels with the same coverage inequalities.

Use [Gnedin–Olshanski, Proposition 42 and Lemma 43](https://arxiv.org/pdf/math/0508131), reporting the Jacka–Warren structure theorem: a spreadable random total order on the naturals is a mixture of oriented paintboxes. Conditionally on a paintbox, sample independent uniform positions in [0,1]. Relative order is the positional order except for positions in the same marked interval component, where the index order is either preserved (ascending component) or reversed (descending component). The unmarked residual is dust, with no ties.

## Ascending components cannot improve the supporting line

For one paintbox let p_j be the interval masses, S_a=Σ p_j^a, and A=Σ_(ascending j)p_j². Write m=Pr(1≺2), b=Pr(1≺2≺3). When all marked components are descending, two or three sampled positions must land in distinct components to be increasing. By exchangeability of sampled positions across distinct components, the base values are (1−S₂)/2 and (1−3S₂+2S₃)/6. Changing a component of size p to ascending adds p² to m. It adds p²(1−p) to b for exactly two component samples (the outside sample can lie below or above, fixing the permissible position), and p³ for three, again totaling p². Thus
```
m=(1−S₂)/2 + A,
b=(1−3S₂+2S₃)/6 + A.
```
The elementary moment inequality 1−7S₂+12S₃≥0 implies
```
b ≥ (11/18)m−1/6,
```
and ascending components only increase the excess by 7A/18.

For completeness the moment inequality follows by minimizing Σ_j f(p_j) for f(x)=12x³−7x²+x on a finite simplex and choosing a minimizer of least support. For a pair of entries with fixed sum s, its variable contribution is (14−36s)xy. If s≤7/18 merge the two entries without increasing the objective, contradicting minimal support; if s>7/18 the pair must be equal to minimize it. All positive entries of the chosen minimizer are therefore equal. At uniform size k the objective is (1−3/k)(1−4/k)≥0. Use finite approximation to extend to countable components and dust (split the unrepresented mass into tiny equal entries). Equality forces no dust: converting a positive amount w<7/12 of dust into a single component would strictly decrease the objective by changing 12S₃−7S₂ by w²(12w−7)<0. It forces finite support because two sufficiently small positive entries could otherwise be merged with strict improvement. Within finite support equality cannot have a pair summing to exactly 7/18: merging would produce a minimizing entry of that size; every other positive entry would have to equal it by the strict equalization step, which is impossible since 18/7 is not integral. Then the same pair optimization makes the positive entries equal. Thus only uniform sizes three and four have equality, and in the paintbox supporting line all components must also be descending.

Both expressions are linear in the paintbox law, so the supporting line survives mixing. Spokes and base edges survive with probabilities 1−m and 2m−b. Accordingly
```
ε ≤ min(1−m, (25/18)m + 1/6) ≤ 28/43.
```
Equality requires m=15/43 and the line bound attained almost surely. The only spreadable optimizer is therefore the mixture of descending three- and four-block uniform paintboxes, with probabilities 27/43 and 16/43, as in Fermat's construction. This also gives attainment in the arbitrary total-order model.

## Archive connections and exact replay

* [Tournament deletion coherence](https://github.com/eliottcassidy2000/math/blob/e09e3da2c0b770e00871a3d3cca868ca5ef9d54f/05-knowledge/results/nemenyi_tournament_thinning_exponential_coherent_auxiliary_cost_20261212.md) separates exact pointwise coordination from preserving finite laws. Here Ramsey thinning needs the latter and does not make the original order law exchangeable.
* [Semilinear coherent converse cuts](https://github.com/eliottcassidy2000/math/blob/e09e3da2c0b770e00871a3d3cca868ca5ef9d54f/research/semilinear-tournament-converse-dyadic-ratio-census.md) show that a global coherence choice can constrain all pair orientations. This time the coupling is a common total order, and the surviving obstruction is a moment inequality after passing to the order boundary.
* [Even carousel equality](https://github.com/eliottcassidy2000/math/blob/e09e3da2c0b770e00871a3d3cca868ca5ef9d54f/05-knowledge/results/hadamard_even_carousel_norm_equality_20261212.md) distinguishes the extremal invariant from its equality carriers. Here the supporting line exposes only the three- and four-block descending carriers, even though many more random orders have the same one-spoke marginal.

```js
let checked=0;
function part(n,max,v,cb){
 if(!n){cb(v);return;}
 for(let x=Math.min(n,max);x>=1;x--)part(n-x,x,[...v,x],cb);
}
for(let N=1;N<=12;N++)part(N,N,[],p=>{
 const S2=p.reduce((z,x)=>z+x*x,0),S3=p.reduce((z,x)=>z+x*x*x,0);
 const B=N**3-7*N*S2+12*S3;
 if(B<0||((B===0)!==(p.every(x=>x===p[0])&&[3,4].includes(p.length))))throw Error("equality");
 for(let mask=0;mask<2**p.length;mask++){
   const A=p.reduce((z,x,i)=>z+((mask>>i)&1)*x*x,0);
   const m2=N*N-S2+2*A, b6=N**3-3*N*S2+2*S3+6*N*A;
   if(6*b6-11*N*m2+6*N**3!==B+14*N*A)throw Error("moments");
   checked++;
 }
});
const a=27*(2/3)+16*(5/8), b=27*(17/27)+16*(11/16);
if(a!==28||b!==28)throw Error("mixture");
console.log({checked,a,b});
```
