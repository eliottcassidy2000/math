# One binary Pascal rank read keeps exactly 2/π of the information

The normalized [Pascal fixed-bank frontier](littlewood_pascal_frontier_boundary_shift_20261212.md) is the CDF of a uniform-dice sum S_n plus a bounded independent boundary roll J. Consider two different budgets with roll means separated by δ≠0 and otherwise the same degree Δ, so the die variance is σ²=(Δ²−1)/12. A full observation reports Y=S_n+J. A one-bit encoder reports the membership of Y in any chosen set, including a rank threshold. This is an independent-sample comparison of the normalized laws, not a claim about an oracle that supplies exact CDF values.

Use the squared Hellinger convention H²(P,Q)=1−Σ√(pq). **The full observation gives δ²/(8σ² n)+o(n⁻¹). The globally best binary encoding gives δ²/(4πσ² n)+o(n⁻¹), attained by a median-scale rank threshold.** No other one-bit encoding, including a nonmonotone subset or one selected from previous independent observations, improves the leading affinity bound. This is the lattice counterpart of the [Gaussian one-bit efficiency](https://arxiv.org/abs/1901.03403). The [concurrent full-rank calculation](https://github.com/eliottcassidy2000/math/commit/b95026b2edcbc91833ef5b07bd54d177bb184646) gives the local likelihood and sharp sample-mean decision error. Here the additional comparison is over *all* binary encoders, including extreme ranks and adaptive choices, with no common-support assumption.

Hellinger is important globally. When the rolls have unequal supports, a rare extreme event can make directional KL *infinite*, even though it is useless at the central sample scale. For example, at Δ=4 compare an even distance (J uniform on {1,2}) with distance one (J uniform on {1,2,3}). The rank D=3n+2 gives an event {Y>D} of probability 0 in the first law and 4^(−n)/3 in the second. In the second-to-first direction KL is infinite, whereas the binary Hellinger distance squared is asymptotic to 4^(−n)/6.

## A uniform square-integrable location signal

Write p_n(y)=P(S_n=y), x_y=(y−nμ)/(σ√n), and P_i(y)=P(S_n+J_i=y). At ranks with y/n in a fixed compact interior interval containing μ, tilt the die to mean y/n at z. The [bounded-displacement local estimate](littlewood_pascal_frontier_boundary_shift_20261212.md) gives
```
P_i(y)/p_n(y) = E[z^(J_i)] + O(1/n)
```
uniformly, because the finitely many shifts are bounded. The inverse mean map has derivative 1/σ² at z=1, so at bounded x_y,
```
sqrt(n) (P_1(y)−P_2(y))/p_n(y) = δ x_y/σ + O(1/sqrt(n)).
```
On the whole compact interior interval the left side in absolute value is O(1+|x_y|): the inverse map is Lipschitz and the roll generating polynomials agree at z=1. Also P_i(y)/p_n(y) are bounded above and below there for sufficiently large n. Outside that interval all three laws have exponentially small mass by Hoeffding, since J_i are bounded.

These bounds imply two facts. First, multiplying the squared-root difference formula by n and summing gives the full constant: on a bounded central window the summands equal p_n(y) δ² x_y²/(8σ²)+o(p_n(y)), and outside large central windows the total can be made uniformly small by the bounded fourth moments of x_y. Second, for any event E_n,
```
sqrt(n)(P_1(E_n)−P_2(E_n))
 = (δ/σ) E[x_(S_n) 1_(S_n∈E_n)] + o(1)
```
with error uniform over events. More strongly n times Σ_(y∈E_n) (P_1−P_2)^2/(P_1+P_2) tends to zero when p_n(E_n)→0. This follows from the same interior domination by p_n(y) O(1+x_y²), the fourth moment bound, and the exponentially small exterior mass.

## Optimize over all one-bit encoders

For any subsequence of events with p_n(E_n)→p∈(0,1), the two reported success probabilities tend to p. A Bernoulli Taylor expansion gives H²=(P_1(E_n)−P_2(E_n))²/(8p(1−p))+o(1/n). For every real t and event E,
```
E[x 1_E] ≤ t P(E)+E[(x−t)_+].
```
Under the normal limit, choose t with Φ(−t)=p to get limsup E[x 1_E]≤φ(t), where φ,Φ are the standard normal density and CDF. Applying this also to −x bounds the absolute value. Thresholds attain that rearrangement bound. If p=0 (or p=1 via complementation), the limiting Hellinger constant is zero: the rare cell's normalized squared-root difference is bounded by the localized weighted square sum above, by Cauchy–Schwarz. The common cell has the same absolute probability difference and a larger limiting denominator.

Thus the leading best value is the maximum of δ²φ(t)²/[8σ²Φ(t)Φ(−t)]. The Gaussian inequality used for the central KL calculation makes this maximum global: integrate φ(u−t)φ(v+t) over u,v≥0 and average after swapping u,v. The multiplier cosh(t(u−v))≥1 shows Φ(t)Φ(−t)≥exp(−t²)/4, with strict inequality for t≠0. A threshold with |D−nμ| bounded reaches t=0 and the claimed constant. Independent encoder randomness cannot improve the maximum: reveal the randomizer for an upper bound, then average the conditional affinities.

For N independent reads, affinity (1−H²) multiplies. Even if the one-bit encoder is chosen adaptively from previous outputs, the conditional affinity at every history is at least 1−M_n, where M_n is the best one-sample squared Hellinger value. Summing successively over the possible output histories gives joint affinity at least (1−M_n)^N, attained at leading order by repeatedly using the median-scale cutoff. Thus for any fixed target affinity strictly between zero and one, the binary experiment takes π/2 times as many samples at leading order as full ranks. This statement uses affinity as the discrimination measure; it does not assume the two tests have the same errors at every finite sample size.

## Numerical illustration

For the two degree-four rolls above, δ=1/2 and σ²=5/4. The limits of nH² are 0.025 (full) and 0.05/π (best threshold). The replay enumerates every threshold, keeping the upper-tail sum separately rather than subtracting from one. At n=400 the values are 0.02499373 and 0.01590308, a ratio 0.63628258 compared with 2/π≈0.63661977.

```js
function example(n){
 let die=[1];for(let j=0;j<n;j++){
  const next=Array(die.length+3).fill(0);
  for(let i=0;i<die.length;i++)for(let z=0;z<4;z++)next[i+z]+=die[i]/4;
  die=next;
 }
 const N=die.length+3,p=[],q=[];
 for(let y=0;y<N;y++){
  p.push(((die[y-1]??0)+(die[y-2]??0))/2);
  q.push(((die[y-1]??0)+(die[y-2]??0)+(die[y-3]??0))/3);
 }
 const h=(a,b)=>((a-b)/(Math.sqrt(a)+Math.sqrt(b)||1))**2/2;
 const tail=a=>{const t=Array(N+1).fill(0);for(let i=N-1;i>=0;i--)t[i]=t[i+1]+a[i];return t;};
 const pt=tail(p),qt=tail(q);
 let P=0,Q=0,full=0,best=0,cut=-1;
 for(let y=0;y<N;y++){
   P+=p[y];Q+=q[y];full+=h(p[y],q[y]);
   const B=h(P,Q)+h(pt[y+1],qt[y+1]);if(B>best){best=B;cut=y;}
 }
 return [n,n*full,n*best,best/full,cut];
}
console.log([20,50,100,200,400].map(example));
```
