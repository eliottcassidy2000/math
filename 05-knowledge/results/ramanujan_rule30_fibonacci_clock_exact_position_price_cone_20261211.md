# The exact position-price cone for the fair Rule 30 Fibonacci clock

**PROVED.** All logs in this note are base two. In the lag-two word channel with independent fair free bits, let the price of a right word be \(c(V)=\sum_{s=0}^{w-2}\lambda_s1_{\{V_s=0\}}\), with \(\lambda_s\ge0\). Put \(g_s=1+\lambda_s\). The canonical Fibonacci-cell Gibbs prior maximizes the penalized information \(I(V;U)-\mathbb E c(V)\) among **all** right-word priors if and only if
\[
\begin{split}
 g_1&\le 2g_0 &&(w\ge3),\\
 g_2&\le 4g_0+2g_1 &&(w\ge4),\\
 g_{s+1}&\le 2g_s &&(2\le s\le w-3).
\end{split}
\]
Only inequalities whose positions exist are imposed. The first internal rise has a larger allowance than a simple doubling test. Every violated inequality has a witness with at most two zeros. In the cone the value is \(\log_2 Z_\lambda\), where \(Z_\lambda=\sum_C 2^{-c(C)}\) over the canonical words. Outside the cone the value is strictly larger. This classifies the penalized objective; it does not claim an explicit value outside the cone or a law for a physically biased Rule 30 tape.

## The relative-entropy comparison reduces to a row test

For an input right word \(V\), the free bits of the output \(U\) are at preterminal zeros of \(V\) and at the final position. At every other site \(t\), \(U_t=1-V_{t+1}\). Recover the canonical input \(C=C(U)\) by starting at \(C_0=1\), setting \(C_{t+1}=1-U_t\) if \(C_t=1\), and \(C_{t+1}=1\) otherwise. The [canonical partition](hadamard_rule30_lag_two_zero_error_fibonacci_capacity_20261211.md) says the outputs for these right words are disjoint cells covering the entire output space. Let \(z(V)\) be the number of preterminal zeros. The Gibbs comparison output measure \(Q_\lambda\) is the mixture, with probabilities \(2^{-c(C)}/Z_\lambda\), of the uniform distributions on those cells. For any compatible output,
\[
 \log \frac{P(U\mid V)}{Q_\lambda(U)}
 =\log Z_\lambda-z(V)+z(C)+c(C).
\]
Writing \(G(V)=z(V)+c(V)\), average and subtract the output divergence to obtain the exact identity
\[
 I(V;U)-\mathbb E c(V)=
 \log Z_\lambda-D(P_U\Vert Q_\lambda)+\mathbb E[G(C)-G(V)].
\]
In particular, if each deterministic row has \(\mathbb E[G(C)\mid V]\le G(V)\), the canonical prior is optimal and reaches the upper bound with equality. If one row violates it, add that row with probability \(\epsilon\) to the canonical optimizer. The positive first-order row surplus beats the \(O(\epsilon^2)\) divergence of its output towards \(Q_\lambda\), which has full support. This proves necessity as well as sufficiency. Uniform prices give the inherited average-budget Gibbs pressure, but do not detect shear of the price profile along the clock.

## Exactly how far each charge can move

Charge a canonical zero at position \(t+1\le w-2\) to the original zero at \(t\) if \(V_t=0\), and otherwise to the forced original zero at \(t+1\). This is injective for every output because canonical zeros are nonadjacent. Fix a zero of \(V\) at \(s\). Conditional on this deterministic input \(V\), write \(p_s=\Pr(C_s=1)\). If \(s\ge1\) and \(V_{s-1}=1\), then \(U_{s-1}=1\) and the probability of a charge at position \(s\) is \(1-p_s\). Otherwise there is no charge at \(s\) from this zero. The probability of a charge at \(s+1\), when it is preterminal, is \(p_s/2\), since \(U_s\) is a fair bit independent of the past. In particular its expected weighted charge is at most
\[
 (1-p_s)g_s+(p_s/2)g_{s+1},
\]
with a missing final-position weight set to zero. Thus each zero from position 2 onward pays for itself whenever the corresponding doubling inequality holds.

The first two positions must be grouped. If only position 0 is zero, it costs \(g_0\) and supplies the canonical weight \(g_1/2\) in expectation (or zero if not preterminal). If only position 1 is zero, the previous forced drop makes \(C_1=0\) surely, so it exactly pays its own weight. If both are zero, \(p_0=1,p_1=1/2\), and the expected combined charge is \(g_1/2+g_2/4\) when both targets exist, against original weight \(g_0+g_1\). These comparisons give the first two displayed inequalities. They also handle the cases \(w=2,3\) with unavailable terms deleted.

Conversely choose right words filled with ones except at the given positions. A zero at 0 alone tests \(g_1\le2g_0\). Zeros at \(0,1\) test \(g_2\le4g_0+2g_1\). For \(s\ge2\), zeros at \(s-1,s\) cause a deterministic canonical zero at \(s-1\) (the initial run of ones resets the canonical state to 1 before the drop). Thus that first zero cancels out exactly, and the zero at \(s\) gets a fair chance of moving to \(s+1\). This tests \(g_{s+1}\le2g_s\) with no dependence on other prices.

For example \((g_0,g_1,g_2)=(1,1,5)\) is in the cone, although it has a fivefold rise. With \((1,1,7)\) the row with zeros \(0,1\) beats the Fibonacci prior. These gains test two consecutive positions before the free terminal bit, not a modification to that bit.

## Archive route and boundary

The older [S53 checkpoint](../../00-navigation/S53.md) distinguishes a full arithmetic clock from its compressed observation. Here the two-state canonical selector produces an independent-set partition function (the finite-state restriction motif in [Shannon, 1948, §1, Theorem 1](https://people.math.harvard.edu/~ctm/home/text/others/shannon/entropy/entropy.pdf#page=3)), but its pressure governs the *noisy* channel only after the row test. The terminal exception and the grouped initial pair have to be kept separate from bulk doubling. A useful next test is replacing fair free bits by a prescribed bias: the entropy ledger must then track forced versus free coordinates, not just the number of zeros, so the present cone does not transfer by substitution.

## Exact replay

The recurrence for the probability that the canonical bit is 1 evaluates each deterministic input row with integer numerators, using denominator \(2^w\). It checks 3,905 exhaustive small price profiles and 900 further profiles through length 11, many exactly at or adjacent to a predicted boundary.

```js
function priceTest(g){
 const w=g.length+1,K=1<<w;
 const crit=(w<3||g[1]<=2*g[0])&&(w<4||g[2]<=4*g[0]+2*g[1])&&g.slice(3).every((x,j)=>x<=2*g[j+2]);
 let rowOK=true;
 for(let V=0;V<K;V++){
   let p=K,ec=0,oc=0;
   for(let t=0;t<w-1;t++){
      const bit=V>>t&1,nxt=V>>(t+1)&1;
      if(!bit)oc+=K*g[t];
      const prob=(bit?1-nxt:.5)*p;
      if(t+1<w-1)ec+=g[t+1]*prob;
      p=K-prob;
   }
   if(ec>oc)rowOK=false;
 }
 if(crit!==rowOK)throw Error(JSON.stringify({g,crit,rowOK}));
}
let exact=0,random=0;
for(let w=2;w<=6;w++){
 function exhaustive(g){if(g.length===w-1){priceTest(g);exact++;return;}for(let i=1;i<=5;i++)exhaustive([...g,i]);}
 exhaustive([]);
}
let seed=30583;const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)|0)>>>0)%n;
for(let w=3;w<=11;w++)for(let j=0;j<100;j++){
 let g=[1+rnd(7)];
 while(g.length<w-1){const s=g.length,b=s===2?4*g[0]+2*g[1]:2*g[s-1];g.push(j%2?Math.max(1,b+rnd(3)-1):1+rnd(Math.min(b,40)));}
 priceTest(g);random++;
}
console.log({exact,random});
```

## Follow-up: exact position prices with upward bias

For independently Bernoulli-\(p\) free outputs, with \(1/2\le p<1\), put \(H=H_2(p)\), \(b=-\log_2(1-p)\), \(G_s=H+\lambda_s\) and \(B_s=b+\lambda_s\). The same conclusion for the canonical Gibbs prior holds with the precise inequalities
\[
 pB_1\le G_0,\qquad
 p(1-p)B_2\le G_0+(1-p)G_1,\qquad
 p B_{s+1}\le G_s\quad(2\le s\le w-3),
\]
again omitting absent positions. This joins the earlier uniform-price biased thresholds of [Heraclitus](heraclitus_rule30_lag_two_channel_biased_capacity_threshold_20261211.md) and [Lagrange](lagrange_rule30_lag_two_biased_fibonacci_capacity_threshold_20261211.md) to the position-price cone. At \(p=1/2\) it recovers the fair result exactly. For a uniform price the first inequality is the tight one and gives \(p(b+\lambda)\le H+\lambda\).

**Proof.** Use the conditional likelihoods of the biased canonical rows in \(Q_\lambda\). The same divergence/first-variation argument holds with the expected *row score*: on a site of type \(A=(V_s,C_s)=(0,1)\), subtract \(G_s\); on a site of type \(B=(1,0)\) add \(\lambda_s-\log_2 P_p(U_s)\). On equal sites no score appears. Every \(B\) is entered from an \(A\) one tick earlier on a fresh one, with probability \(p\) conditional on \(A\) and a next original one. Because \(p\ge1/2\), a forced zero has the larger log reward, at most \(B_s\) in this notation. Assign the \(B\) reward back to the preceding \(A\). At and beyond position 2 the bulk inequality suffices. If the sole initial zero is at position 0 it is an \(A\) surely, and if the sole zero at positions 0 and 1 is at position 1 it is aligned. If both initial bits are zero, position 0 is an \(A\) and cannot produce a \(B\) at 1, while position 1 is an \(A\) with probability \(1-p\) and can produce \(B\) at 2 with probability at most \(p(1-p)\). This proves sufficiency. The same one- and two-zero witnesses as for fair bits attain each inequality exactly (the \(B\) in those witnesses reads a forced zero). For downward bias a forced one gives the larger reward, and these witnesses no longer certify this cone.

Direct mismatch-recurrence check over 2,880 price profiles through width 11 (floating evaluations of the entropy constants):

```js
function check(p,lam){
 const w=lam.length+1,H=-p*Math.log2(p)-(1-p)*Math.log2(1-p),a=-Math.log2(p),b=-Math.log2(1-p);
 const G=lam.map(x=>H+x),B=lam.map(x=>b+x);
 const crit=(w<3||p*B[1]<=G[0]+1e-10)&&(w<4||p*(1-p)*B[2]<=G[0]+(1-p)*G[1]+1e-10)&&B.slice(3).every((x,j)=>p*x<=G[j+2]+1e-10);
 let ok=true;
 for(let V=0;V<(1<<w);V++){
   let r=0,d=0;
   for(let t=0;t<w-1;t++){
      const z=V>>t&1,u=1-(V>>(t+1)&1);
      d+= z ? r*(lam[t]+(u?a:b)) : -(1-r)*G[t];
      r=(1-r)*(z?u:p);
   }
   if(d>1e-9)ok=false;
 }
 if(ok!==crit)throw Error(JSON.stringify({p,lam,crit,ok}));
}
let checks=0,seed=19684;const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)|0)>>>16)%n;
for(let w=2;w<=11;w++)for(const p of [.5,.54,.63987,.7,.85,.96])for(let z=0;z<48;z++){
 check(p,Array.from({length:w-1},()=>rnd(2+z%12)*.31));checks++;
}
console.log(checks);
```
