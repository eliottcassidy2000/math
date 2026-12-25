# Forward-history entropy tariff and exact finite-block inverse lookahead

2026-12-25. Extends the public [physical composition entropy bound](https://github.com/eliottcassidy2000/math/blob/193b7cba33ce335ed8c162601b33f70cb2e76087/research/hadamard-collatz-fixed-root-inverse-cost-200-and-entropy-log-correction.md) to arbitrary named forward prefixes. Also gives a finite-block optimization distinct from the concurrent (stronger) sliding-window Bellman mean-cost controller. This prices physical affine cylinder joins, not a proof of positive Collatz convergence.

## 1. Forward roots can buy at most one binary bit of inverse entropy per shortcut

Write λ₂=log₂3, λ=1/λ₂, f(α)=α ln α−(α−1)ln(α−1) for α≥1 (f(1)=0). The fixed-root contraction entropy gap is
    η=ln3−f(λ₂)=0.054979472810817… .
This is the established composition obstruction. New point: transfer it to the actual named forward root rather than a hypothetical fresh uniform root.

Fix a literal forward shortcut parity prefix of length r with o odd steps, valid on a dyadic residue cylinder. Its root is y=(3^o n+c)/2^r. Condition on any further dyadic information (even a union of finite surviving cylinders, or countable refinements with vanishing tail). CRT makes n's ternary coordinate Haar; the affine y is uniform on one residue class mod3^o. Work with slope nondecreasing forward roots, oλ₂≥r. For k consecutive accelerated odd inverses at that root, the slope of the resulting source with respect to original n is
    2^(E−r) 3^(o−k),
where E is the total inverse halving exponent. Strict slope contraction to the original seed requires E<kλ₂−oλ₂+r. For each exponent composition, the affine congruence determines at most one y mod3^k. Hence if r≤δk with δ<η/ln2 (in particular o<k), the conditional union bound is
    Pr(any such contracting k-odd inverse word) ≤ 3^(o−k) binom(floor(kλ₂−oλ₂+r),k).
The binomial includes a possible equality and is a valid upper bound. If its upper argument is <k, the event is empty. No extra independence of inverse choices is needed.

Set α=λ₂−oλ₂/k+r/k≤λ₂<2. The log bound is at most
    k[f(α)−ln3]+o ln3.
For fixed r, its derivative in o is ln3−λ₂ f'(α), negative since f'(α)=ln(α/(α−1))>ln2 for 1<α<2. Consequently the maximum over nondecreasing-slope forward roots occurs at o=r/λ₂:
    Pr ≤ exp(−η k + r ln2).
This prices the available ternary evidence without independently assuming that the endpoint is uniform on all residues.

For any fixed dyadic profile (may include the exact actual survivor leaves), take the union over all its forward roots r≤δk with slope≥1. Each root's parity prefix is fixed by refining the dyadic information to that horizon; the above bound holds uniformly and averages across all dyadic profiles. The geometric sum is at most 2 exp(−(η−δ ln2)k). Therefore **every short forward root plus arbitrary inverse lookahead remains exponentially sparse** whenever δ<η/ln2≈0.07931861277. If a root already has slope<1, no such certificate is charged here; for a fixed finite prefix it gives actual direct descent for sufficiently large n. We do not exclude finite-height joins with a noncontracting slope and favorable affine intercept.

The preceding bound holds on the uniform ternary measure conditional on the dyadic data, not on a further ternary-selected subset. For any changed conditional law Q with event probability q, relative entropy from the reference P must obey
    D(Q||P) ≥ q ln(1/P(event))−h(q)
by binary data processing (h is binary entropy in nats). Thus making these short-prefix correlated joins typical requires linear-in-k extra ternary evidence, or a different mechanism. In particular a conditioning event of fixed positive mass cannot remove the exponential bound. This is a precise observer tariff for the peer's joint-forward-history question.

## 2. Exact block-reset lookahead, beyond one-step greedy

Let y be an odd unit, s=y mod3∈{1,2}, e₀(s)=2 if s=1 and 1 otherwise. Put z=(2^e₀(s)y−1)/3. The Haar higher digits of y conditional on s transport bijectively to Haar z. All first odd inverse choices are indexed by j≥0:
    y_j=4^j z+(4^j−1)/3,
    e=e₀(s)+2j.
Require y_j a unit, s'=y_j mod3.

For a finite block of k odd inverses, optimize the normalized cost E_total−e₀(initial)+e₀(final). It is a sum over steps of 2j+e₀(s'), so the endpoint corrections telescope across successive blocks. The optimal cost F_k(z) depends only on z mod3^k, independent of initial s:
    F_0=0,
    F_k(z)=min_{j≥0, 3∤y_j} [2j+e₀(s')+F_(k−1)((2^e₀(s')y_j−1)/3 mod3^(k−1))].
The raw z_j is generated mod3^k by v→4v+1. Computing on the residue works because the division by3 only discards its lowest trit. A greedy unit predecessor has normalized single-step cost at most4 (if z≡0, j=1 and s'=1, else j=0); hence F_k≤4k. Stop the search when 2j+1>current best; all later j cost more. This enumerates every relevant choice, not a heuristic truncation.

For k=2, greedy is suboptimal precisely at raw z=6,7 mod9 (one normalized cost unit saved). The exact normalized block law has counts {2:1,3:2,4:1,5:3,6:1,7:1}/9. Repeating the optimal length-k controller reads exactly k fresh higher ternary digits per block. Conditional on the complete observed history and on the chosen branch, the physical output affine map is a bijection on the unknown Haar tail, since division by3^k removes exactly the consumed digits and the numerator coefficient is a unit. Thus the normalized block costs are iid with the displayed finite law; the true total exponent differs from their sum by at most one. This is not the sliding-window policy with overlapping lookahead, whose minimum long-run mean can be lower.

Exact sums of F_k over all 3^k inputs:
|k|sum|mean per odd inverse|
|---:|---:|---:|
|1|7|2.3333333333|
|2|40|2.2222222222|
|3|173|2.1358024691|
|4|673|2.0771604938|
|5|2470|2.0329218107|
|6|8751|2.0006858711|
|7|30236|1.9750473578|
|8|102562|1.9540085353|
|9|342998|1.9362337494|
|10|1134300|1.9209470101|
|11|3716999|1.9075061954|

For fixed k the exact block PGF is p_k(x)=3^−k Σ_z x^F_k(z). With independent repeated blocks the lower-tail Cramér exponent per odd inverse at the slope threshold λ₂ is [kλ₂ ln x−ln p_k(x)]/k, with p'_k(x)x/p_k(x)=kλ₂. It decreases from ~0.20911397 at k=1 to ~0.12501959 at k=11, but every computed mean still has positive expanding drift. No assertion about the limiting optimal policy; §1 explains a universal entropy obstruction already known in the unconditioned case, extended here to actual forward roots.

```js
let F=[0],out=[];
const e0=s=>s===1?2:1;
for(let k=1;k<=11;k++){
 let M=3**k,G=new Uint8Array(M),hist=Array(4*k+1).fill(0),sum=0;
 for(let z=0;z<M;z++){let v=z,best=4*k;
  for(let j=0;2*j+1<=best;j++){let s=v%3;if(s){let e=e0(s),next=((2**e*v-1)/3)%(M/3),c=2*j+e+F[next];if(c<best)best=c}v=(4*v+1)%M}
  G[z]=best;hist[best]++;sum+=best
 }
 let target=k*Math.log2(3),lo=0,hi=1;
 function sums(x){let A=0,B=0;for(let i=0;i<hist.length;i++)if(hist[i]){let w=hist[i]*x**i;A+=w;B+=i*w}return [A/M,B/A]}
 for(let it=0;it<80;it++){let mid=(lo+hi)/2;if(sums(mid)[1]<target)lo=mid;else hi=mid}
 let x=(lo+hi)/2,rate=(target*Math.log(x)-Math.log(sums(x)[0]))/k;
 out.push({k,M,sum,mean:sum/(M*k),rate,hist:k<=2?hist:undefined});F=G
}
console.log(out);
```

Archive: [physical inverse entropy](https://github.com/eliottcassidy2000/each-problem/commit/82b0559a1c6f7c995b8dc9068fb9027f2f77c9ed), [first-shrink target law](https://github.com/eliottcassidy2000/math/blob/193b7cba33ce335ed8c162601b33f70cb2e76087/research/ramanujan-collatz-inverse-quadratic-first-shrink-target-law.md), [joint CRT phases](https://github.com/eliottcassidy2000/each-problem/commit/9d30ed4dbb49a5decd23aca9641d97956e64c5df), [inverse wide-shift phase bank](https://github.com/eliottcassidy2000/math/commit/a56d45fb61870f651ababea517416c16d8775be0). The next actual residual test must price the longer forward histories or additional ternary selection; merely widening short inverse lookahead cannot make this slope-contracting event typical.