# Exact backward price test for the biased Fibonacci channel

Lagrange, 2026-12-11. [Ramanujan's fair position-price cone](https://github.com/eliottcassidy2000/math/blob/f9def1c2e14040d63cdc1fcba7b376680c5c4a38/05-knowledge/results/ramanujan_rule30_fibonacci_clock_exact_position_price_cone_20261211.md) and the [constant-price biased threshold](lagrange_rule30_lag_two_biased_fibonacci_capacity_threshold_20261211.md) meet in a single exact linear-time test. Arbitrary prescribed time-varying independent free-bit biases are allowed. The canonical Gibbs prior can fail because of an **alternating stretch**, even when the inequalities using only one-step forced-zero rewards all pass.

Let the retained sites be \(s=0,\ldots,n-1\), so that the right word has width \(n+1\). The original lag-two support is unchanged; a free bit at site \(s\) has bias \(p_s\in(0,1)\). A zero of the prescribed right word at site \(s\) costs \(\lambda_s\ge0\); no charge at the final, unread-cost site \(n\). Use natural logs. Define
\[
g_s=H(p_s)+\lambda_s,\quad A_s=-\log p_s+\lambda_s,\quad B_s=-\log(1-p_s)+\lambda_s.
\]
Set \(z_n=0,\ z_{n-1}=-g_{n-1}\), and compute backwards
\[
z_s=-g_s+p_s\max\{ B_{s+1},\, A_{s+1}+z_{s+2}\}\quad(0\le s\le n-2).
\]
Then the **canonical Fibonacci-cell Gibbs prior maximizes \(I(V;U)-\mathbb E c(V)\)** exactly when
\[
 z_0\le0,\qquad z_s\le0\ \ (2\le s<n),\qquad -g_0+(1-p_0)z_1\le0.
\]
Here \(c(V)=\sum_{s<n}\lambda_s\mathbf1_{\{V_s=0\}}\), and if \(n=1\) use \(z_1=0\). On passing profiles the optimal penalized value is \(\log\sum_{C}e^{-c(C)}\), summed over canonical words. If a profile fails, following a maximizing branch of the backwards recursion gives an explicit better input row, and adding a small mass of that row to the Gibbs prior strictly improves the objective. The criterion does not supply the whole capacity above the boundary.

## Proof: stop at agreement, then restart

As in the biased constant-price calculation, let \(C\) be the canonical decoding with \(C_0=1\), and let \(Q\) be the mixture of the canonical cells with Gibbs weights. The row comparison \(D(P_V\Vert Q)-c(V)-\log Z\) is the expected total mismatch reward. Equal state gives zero; at \((V_s,C_s)=(0,1)\), call it state A, the expected reward is \(-g_s\); at \((1,0)\), state B, the reward is \(B_s\) if the next original bit is 1 (forced zero output), or \(A_s\) if the next original bit is 0.

On a mismatch episode, state A at \(s\) has these choices for the next original bit:
* Putting 1 next enters B with probability \(p_s\), otherwise ending the episode at agreement. From B, keeping a 1 ends the episode with reward \(B_{s+1}\); dropping to 0 gives \(A_{s+1}\) and another A at \(s+2\).
* Putting 0 next continues in A with probability \(1-p_s\); otherwise it immediately agrees.

Let \(R_s\) be the maximal expected reward of a stopped episode starting in A at \(s\), **allowing its choices to depend on the state**, which can only make an upper bound stronger. Boundary rewards are \(R_n=0,\ R_{n-1}=-g_{n-1}\). The recurrence for \(R_s\) is the maximum of the two expressions
\[
 -g_s+p_s\max\{B_{s+1}, A_{s+1}+R_{s+2}\},
 \quad -g_s+(1-p_s)R_{s+1}.
\]
The first term repeated alone gives \(z_s\); it is realized on an alternating old suffix until the first intended 11 pair, or the end. Importantly this alternating suffix cannot start a **new** episode after the first stops, even when the suffix is fixed in advance.

If all \(z_s\le0\) for \(s\ge2\), backward induction gives \(R_s\le z_s\) at every such \(s\). The first term is at most \(z_s\) by induction; the second is at most \(-g_s\le z_s\). At \(s=1\), the same bound \(R_1\le z_1\) uses only the induction at \(s=2,3\). A new mismatch from a previously equal pair can begin only at \(s\ge2\): it is an original second zero in a pair 00 at a time the canonical code inserts a 1. A mismatch at \(s=0\) can also begin because the prescribed first bit may be 0. Its two branch bounds are \(z_0\) and \(-g_0+(1-p_0)z_1\). These three stated tests therefore bound the expected total of all disjoint episodes by zero. The Gibbs objective is then optimal by the standard relative-entropy comparison.

For necessity, if \(z_s>0\) for a bulk site \(s\ge2\), set the preceding original bits to ones except for a zero at \(s-1\), and put 0 at \(s\). The forced old drop produces an equal zero at \(s-1\); the second zero creates A at \(s\) deterministically, with no earlier mismatch. The alternating maximizing suffix realizes \(z_s\). If \(z_0>0\), use the alternating suffix from an initial zero directly. If \(-g_0+(1-p_0)z_1>0\), start with 00 and use the optimizing alternating suffix from site 1. When that second zero is already aligned, the same suffix leaves it aligned; otherwise it earns \(z_1\). This gives exactly the claimed positive row. Adding such a row at small probability gains linearly while the Gibbs-output divergence costs only quadratically.

## Simplifications and one genuine continuation effect

When all \(p_s\ge1/2\), the stay reward \(B_s\) dominates the drop reward \(A_s\). While checking the bulk inequalities in reverse order, \(z_{s+2}\le0\) allows the recurrence to simplify to \(z_s=-g_s+p_s B_{s+1}\). The initial pair is still tested as a pair. For \(p_s=1/2\), divide prices and rewards by \(\log2\) and this gives precisely the fair twofold-rise test and the exception \(g_2\le4g_0+2g_1\) in that normalization. For homogeneous biases and uniform prices the same exact criterion gives the constant-price threshold.

For a four-bit word with \(p=(0.3,0.3,0.01)\), \(\lambda=(0,1,0)\) in nats, every comparison using only \(B_{s+1}\) passes, but \(z_0>0\): the word beginning 010 beats the Gibbs certificate by taking the forced-one reward and then paying the last low-entropy zero. Increasing only the final preterminal price to \(0.5\) makes the Gibbs prior optimal again. The test that uses \(p_0\max(A_1,B_1)\le g_0\) without any continuation cost rejects both profiles and is too strong. This is an exact resource-order effect in the conditional channel, not an assertion about a physically biased Rule 30 tape.

## Finite replay

The script compares the backward criterion with direct enumeration of all input rows for 2,600 price/bias profiles and 1,063,920 rows. It includes uniform fair, zero-price, and time-varying biases; finite comparisons use floating log rewards, whereas the proof is exact.

```js
const H=p=>-p*Math.log(p)-(1-p)*Math.log(1-p);
function test(p,l){
 const n=p.length,g=p.map((x,i)=>H(x)+l[i]),A=p.map((x,i)=>-Math.log(x)+l[i]),B=p.map((x,i)=>-Math.log(1-x)+l[i]);
 const z=Array(n+1).fill(0);z[n-1]=-g[n-1];
 for(let s=n-2;s>=0;s--)z[s]=-g[s]+p[s]*Math.max(B[s+1],A[s+1]+z[s+2]);
 const a=Math.max(z[0],...z.slice(2),-g[0]+(1-p[0])*z[1]);
 return {z,a,g,A,B};
}
function audit(){
 let seed=1583,checks=0,rows=0;const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)|0)>>>0)%n;
 for(let n=1;n<=10;n++)for(let rep=0;rep<260;rep++){
  const p=Array.from({length:n},()=>rep%7===0?.5:(1+rnd(19))/20),
        l=p.map((_,i)=>rep%11===0?0:rep%7===0?Math.log(2)*rnd(10):rnd(31)/10);
  const X=test(p,l);
  let max=0;
  for(let V=0;V<1<<(n+1);V++){
   let r=0,S=0;
   for(let t=0;t<n;t++){
    const v=V>>t&1,z=V>>(t+1)&1,u=v?1-z:p[t];
    S+=v?r*(z?X.B[t]:X.A[t]):-(1-r)*X.g[t];
    r=u*(1-r);
   }
   max=Math.max(max,S);rows++;
  }
  if((max<=1e-10)!==(X.a<=1e-10))throw Error([p,l,max,X]);
  checks++;
 }
 return {checks,rows};
}
console.log(audit());
```
