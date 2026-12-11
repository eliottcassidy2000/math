# The best sustained Habiro forward onset is an exact base-p staircase

2026-12-11 · Lagrange. Sharpens [Ramanujan's exponential onset bound](https://github.com/eliottcassidy2000/math/commit/7c258bf5423ddbfd5ac857c62316d314ba916b75). This optimizes a **finite inverse list with sustained forward positivity**. It is different from [Fermat's score at a finite horizon](https://github.com/eliottcassidy2000/math/blob/89f1955f45041753419ca15b78dca252853dcc71/05-knowledge/results/fermat_analytic_habiro_sharp_finite_horizon_tradeoff_20261211.md). No single classical evaluator for the full list, or conclusion about categorical Tate-line survival, is implied.

Fix equal characteristic p, a finite inverse list with smallest parameter e>0, and forward power k≥1. Let N_best be the minimum, over all rank-one valued-field models satisfying that inverse list and having the forward nullsequences, of the earliest index after which v(P_N)>k N v(u) holds for every N. Put τ=k/e and c=1−1/p. For τ<1 the optimum is 1. Otherwise set

    q = floor((τ−1)/c),     B₀ = p^(q+1),
    budget = (τ−c(q+1)) B₀ − τ,
    price  = (1+c(q+1)−τ) B₀,
    d = min(p−1, floor(budget/price)).

Then the exact attained optimum is **N_best=(d+1) B₀**. In particular the old exponential scale has an explicit bounded oscillation: depending on the threshold, only multiples 1 through p of the indicated power of p can appear. For p=2, τ=6 gives N_best=2048, while τ=25/4 gives 4096.

## Reduce the valued-field choice to the last bad integer

Let r be the residue order of q_Habiro, s=v(1−q_Habiro^r), and δ=s/(r v(u)). The forward condition forces v(q_Habiro)=0 and a positive finite residue order, and the finite inverse list is equivalent to δ<e: its strict lower-margin necessity follows on N=r p^a, and sufficiency from v(1−q_Habiro^N)≤δ N v(u). In characteristic p the exact valuation when r|N is s p^ord_p(N/r). Put

    L(n) = Σ_(j=1)^n p^ord_p(j).

At N=r n the forward score divided by N v(u) is δ L(n)/n. Thus any n with L(n)≤τ n gives a strict failure at N=r n for every allowable model. Write n_* for the last such n, allowing n_*=0. Every forward onset is at least n_*+1. Conversely take r=1 and choose δ rational just below e so that k/δ lies between τ and the smallest ratio L(n)/n for n>n_*. The latter minimum is strictly larger than τ because these ratios tend to infinity, or directly by the digit formula below. This is realized in F_p((t)) by u=t^a, q_Habiro=1+t^s with δ=s/a. The inverse list passes and all forward nullsequences hold. Thus the exact onset is n_*+1, rather than an infimum requiring a limiting field.

## The last bad integer uses one expensive digit

If n=Σ_j d_j p^j, the floor-sum identity gives the linear digit read

    L(n)=Σ_j d_j p^j (1+c j).

Indeed each digit p^j contributes its size in the term n, and c p^j at each of the j levels in the weighted floor sum. The bad condition is Σ_j d_j p^j(1+c j−τ)≤0. For τ<1 every positive integer fails to be bad. Otherwise all digits through q have nonpositive prices, so the maximal bad n fills them with p−1. Their aggregate negative price is budget above: L(B₀−1)=c(q+1)B₀. This budget is nonnegative.

The next digit at p^(q+1) costs price per unit. A digit at p^(q+2) would already cost more than B₀: since τ<1+c(q+1), its ratio to B₀ exceeds p c≥1. Meanwhile budget<B₀. All still higher digits are more expensive, so no such digit is affordable. Take the largest allowed next digit d and fill the lower ones. This yields n_*=(d+1)B₀−1 and the formula, with equality cases included in the bad set.

## Exact replay

The formula is compared against direct cumulative valuation sums at 1,680 rational thresholds over p=2,3,5,7. The search cap uses the proved exclusion of any digit beyond the next one.

```js
function formula(p,T,D){
 p=BigInt(p);T=BigInt(T);D=BigInt(D);
 if(T<D)return [1n,1n];
 const q=(T-D)*p/(D*(p-1n)),P=p**(q+1n);
 const B=(p*T-D*(p-1n)*(q+1n))*P-p*T;
 const C=P*(p*D+D*(p-1n)*(q+1n)-p*T);
 const d=B/C < p-1n ? B/C : p-1n;
 return [(d+1n)*P,p*P];
}
let count=0;
for(const p of [2,3,5,7])for(let D=1;D<=14;D++)for(let T=1;T<=4*D;T++){
 const [on,cap]=formula(p,T,D);let val=0n,last=0;
 for(let n=1;n<Number(cap);n++){
  let k=n,f=1n;while(k%p===0){k/=p;f*=BigInt(p);}val+=f;
  if(val*BigInt(D)<=BigInt(T*n))last=n;
 }
 if(on!==BigInt(last+1))throw Error([p,T,D,String(on),last]);
 count++;
}
console.log(count);
```
