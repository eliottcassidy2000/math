# Fair short blocks do not erase the constant-run drift barrier

The [stationary forbidden-word bound](https://github.com/eliottcassidy2000/math/blob/c27d44a759fd1ef3f6f0e7d72142847445549f7c/research/gilbreath-local-drift-exact-forbidden-word-cost.md) measures bulk mean absolute conditional bit bias with no fairness constraints on shorter words. Impose the extra condition that **every word of length r has exactly fair frequency** in a stationary process, where 1≤r<b. If the frequency of 0^b is prescribed to be λ with 0≤λ≤2^(−b), the exact minimum bias is
```
2(1−2^b λ)/(2^b−2^r).
```
In particular suppressing 0^b entirely costs exactly 2/(2^b−2^r), even with fair marginals through length r. The result is about a stationary bit process, not an estimate for Granville or actual prime gaps.

## Lower bound: balance within the correct history class

Let k be the trailing zero run length, capped at b−1, and β=2 Pr(next bit is 0 | past)−1. Write Y for the indicator of a new completion of 0^b. The constant-prefix potential in the forbidden-word proof gives in stationarity
```
2^b E[Y] = 1 + E[β d_k],      d_k=2^(k+1)−1.
```
Fair r-words imply E[β | last r−1 bits]=0: each history of that length has two equally frequent extensions. On every context except 0^(r−1), the run length k is already determined, so that context contributes zero to the expectation. On the all-zero context, d_k lies between 2^r−1 and 2^b−1. Subtract their midpoint, which does not change the expectation because the conditional mean bias is zero. It follows that
```
1−2^b λ <= (2^b−2^r) E|β| / 2.
```
For r=1 this uses the single empty context and simply says the one-bit marginal stays exactly fair.

## Attainment and the full frequency tradeoff

Use the run-length chain: a 1 resets the state to 0, a 0 advances it up to the cap b−1. Use fair transitions except at k=r−1 and k=b−1. At the top force a 1. At the lower state set the probability of a 0 to
```
q = 1/(2−2^(−(b−r−1))).
```
If μ denotes the stationary state law, then μ_(b−1)=μ_(r−1) q 2^(−(b−r−1)). Therefore μ_(r−1)(2q−1)=μ_(b−1), so the biases balance in the all-zero context and vanish in the others. The induced length-(r−1) suffix law is stationary for the ordinary fair append-and-shift chain; its unique stationary law is uniform (after r−1 fair appends it forgets any starting word). Consequently every length-r word is exactly fair. The only nonzero biases are at the two extreme d_k values and have opposite signs, which attains the lower bound at λ=0.

For an intermediate frequency use a convex combination of the stationary **labelled transition flows** of this chain and the fair chain, then divide by the mixed state masses to define one stationary run-length Markov policy. The contexts and the 0^b frequency combine linearly. The absolute bias cost also does: at each state it is the absolute difference between its outgoing 0-flow and 1-flow, and the added fair flow has zero difference. This attains the entire affine bound, without assuming the chosen policy is independent of its observed history.

For example, if r=b−1 the process can keep all length-(b−1) frequencies exact while banning 0^b, at mean absolute bias 2^(2−b). If r is held fixed while b grows, the cost is still asymptotic to 2^(1−b). Thus calibrating all short-word frequencies does not by itself remove the exponential relative-error loss in a bulk-bias proof.

## Replay of the extremal stationary chain

```js
let checks=0;
for(let b=2;b<=16;b++)for(let r=1;r<b;r++){
 const q=1/(2-2**(-(b-r-1))), z=Array(b).fill(.5);
 z[r-1]=q; z[b-1]=0;
 const mu=[1];
 for(let k=1;k<b;k++)mu.push(mu[k-1]*z[k-1]);
 const s=mu.reduce((a,x)=>a+x,0); for(let k=0;k<b;k++)mu[k]/=s;
 let bias=0,cost=0;
 for(let k=0;k<b;k++){bias+=mu[k]*(2*z[k]-1);cost+=mu[k]*Math.abs(2*z[k]-1);}
 if(Math.abs(bias)>1e-12||Math.abs(cost-2/(2**b-2**r))>1e-12)
    throw Error([b,r,bias,cost]);
 checks++;
}
if(checks!==120)throw Error("census");
```
The exact lower bound and construction do not rely on the floating-point replay.
