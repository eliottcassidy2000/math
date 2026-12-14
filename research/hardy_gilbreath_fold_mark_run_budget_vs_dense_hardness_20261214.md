# Run bounds on genuine scalar-fold marks versus arbitrary dense scores

The [fixed-chart dense exact-margin hardness reduction](https://github.com/eliottcassidy2000/math/blob/205af1fe34d0b997e5c9493e7c1d9c49d1ef7eea/research/gilbreath_one_exact_dense_margin_strong_hardness_20261214.md) chooses arbitrary ±1 coefficients. Here is an exact diagnostic for when a sign word really can come from a single strictly signed scalar fold with capped positive drivers. It does not transfer that reduction to primes.

Let x_j=|x_(j−1)−d_j| for 1≤j≤m. The input x₀ and all drivers d_j are integers in [1,B]. Keep all branch inequalities strict, so each state is positive. Prescribe x_m=1, corresponding to a unit terminal wall if these are half-gap units and the final wall operation is |2x_m−1|. Let s_j=sign(x_(j−1)−d_j). The local linear coefficient of d_i in x_m is

    c_i = −∏_(j=i)^m s_j.

Thus c determines the sign word exactly: s_m=−c_m and s_i=c_i c_(i+1) for i<m. This is the coefficient of the **driver** in that fixed scalar branch, not a coefficient of the raw prime label tape.

## Sharp budget

Let L₀ be the length of the initial + run in s (possibly zero). For every minus step j let L_j be the number of consecutive + steps immediately following j. Then the minimum cap is

    B_min = max(1+L₀, max_(s_j=−1)(2+L_j)),

omitting an empty inner maximum. On a + step the state decreases by at least one, so L₀+1 is necessary at the start. Just after any − step the state is at least L_j+1, and its driver equals that state plus the previous positive state; this costs at least L_j+2. To attain these bounds construct backward from x_m=1. At a + step set the preceding state to x_j+1 and take driver 1. At a − step set the preceding state to 1 and take driver x_j+1. This achieves every word at exactly its stated cap. A specified initial state would add a constraint; it is free in this theorem.

Equal adjacent coefficients c_i=c_(i+1) are exactly + steps in s. In particular any constant block of coefficient signs of length L requires B≥L, and a run bounded on its left by a sign change can require one more. A connector part of the hardness gadget whose drivers are all assigned + can be grouped into an arbitrarily long constant run without changing its algebraic zero contributions; that literal grouped layout cannot simultaneously be the derivative row of a strict scalar fold on its constant-capped drivers. This does not rule out reordering, other gadget encodings, ties, or hardness for true fold-induced rows. Conversely with growing B no sign word is ruled out solely by being a word: the scalar construction is explicit.

There is an unconstrained positive input triangle realizing any prescribed positive right-edge driver vector: if E is the desired new edge, choose its predecessor edge D_k=E_k+E_(k+1), since |E_k−D_k|=E_(k+1). Iterate backward, keeping E₀ as the current top-row endpoint. This realizes the edge with an exponential worst-case top-entry cap rather than a prime or logarithmic gap bound. The compatibility of low-cap scalar marks with low-cap **consecutive prime** inputs is a separate question.

## Replay

```js
let checks=0;
for(let n=1;n<=10;n++)for(let m=0;m<(1<<n);m++){
 const e=Array.from({length:n},(_,j)=>m>>j&1?1:-1);
 let x=1,need=1;
 for(let j=n-1;j>=0;j--)if(e[j]===1){x++;need=Math.max(need,x);}
 else{need=Math.max(need,x+1);x=1;}
 for(let B=1;B<=n+2;B++){
  let A=new Set(Array.from({length:B},(_,i)=>i+1));
  for(const s of e){
   const F=new Set();
   for(const x of A)for(let d=1;d<=B;d++)if(Math.sign(x-d)===s)F.add(Math.abs(x-d));
   A=F;
  }
  if(A.has(1)!==(B>=need))throw Error([n,m,B]);
  checks++;
 }
}
if(checks!==22526)throw Error("count");
console.log(checks);
```

This is a realizability criterion for one local marked chain. It makes no claim about the global wheel feasibility, all-depth cooling, or the complexity of genuine prime-induced instances.
