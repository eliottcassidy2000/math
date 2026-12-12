# The sharp laminar-packet majorant is a geometric law in convex order

This extends [the Erdős #25 laminar packet estimate](https://github.com/eliottcassidy2000/math/commit/a97f4778e9782940bf06e4f33c768b0bded8906e) and [Weil's sharp second-moment slack correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797050521268029). In fact the geometrically retained tree is extremal for **every convex test**, not just the second moment. The packet result is separate from the uncontrolled residual energy in unrestricted #25.

Let \(A\) run over a laminar forest of measurable carriers in a probability space, with equal carriers merged, nonnegative masses \(z(A)\), and \(\mu(A)>0\). Write
\[
 x_A=z(A)/\mu(A),\qquad s_A=\sum_{B\subsetneq A}z(B)/\mu(A).
\]
Assume \(x_A+s_A\le1\), \(s_A\le1-\eta\) for a common \(0\le\eta\le1\). Put \(Z=\sum_A z(A)\) and \(H=\sum_A x_A 1_A\). Then \(Z\le1\), and \(H\) is dominated in convex order by \(0\) with probability \(1-Z\) and \(Y_\eta\) with probability \(Z\), where
\[
 Y_\eta=\eta\,\operatorname{Geom}_{\{1,2,\ldots\}}(\eta),\qquad
 Y_0=\operatorname{Exp}(1).
\]
Both sides have mean \(Z\). Equivalently, for every \(u\ge0\),
\[
 \mathbb E(H-u)_+\le Z\,T_\eta(u),\qquad
 T_\eta(u)=(1-\eta)^{\lfloor u/\eta\rfloor}
                 (1-u+\eta\lfloor u/\eta\rfloor)\quad(0<\eta<1).
\]
At \(\eta=0\) the call function \(T_0(u)=e^{-u}\); at \(\eta=1\), \(T_1(u)=(1-u)_+\). These bounds are sharp even on a single arbitrarily small root cylinder. In particular the sharp positive exponential bound, in its finite range, is
\[
 \mathbb E(e^{tH}-1)\le Z\,
       \frac{e^{\eta t}-1}{1-(1-\eta)e^{\eta t}},
\]
with limit \(Zt/(1-t)\) when \(\eta=0\). Thus the sharp finite range is \(0\le t<-\log(1-\eta)/\eta\), interpreted as \(t<1\) at zero and all finite \(t\) at one. The higher moments are bounded sharply by \(Z\mathbb EY_\eta^j\); for \(j=2\) this recovers \(Z(2-\eta)\).

## The local inequality

For clarity take a convex stop-loss test \(F(w)=(w-u)_+\); these suffice because the means agree. Let \(Y=Y_\eta\), \(r=1-\eta\), and for all real \(b\) set \(D(b)=\mathbb EF(b+Y)-F(b)\). The needed inequality for one node is
\[
 F(b+x)-F(b)+sD(b+x)\ \le\ (x+s)D(b)
 \quad (0\le s\le\min(r,1-x)).
\]
The difference left minus right is nondecreasing in \(s\) because \(D\) is nondecreasing by convexity. For \(x\le\eta\) use \(s=r\). Then \(F(b+x)-F(b)+r[D(b+x)-D(b)]\) is convex in \(x\): it is a mixture of \(F(b+x)\) and \(\mathbb EF(b+x+Y)\) minus a constant. It vanishes at zero and equals \(\eta D(b)\) at \(x=\eta\), by the renewal identity \(Y\stackrel{d}{=}\eta+\operatorname{Bernoulli}(r)Y'\), with independent \(Y'\) of the same law. By the chord bound it is at most \(xD(b)\).

For \(x\ge\eta\) use \(s=1-x\). The inequality then says \(X=x+\operatorname{Bernoulli}(1-x)Y'\) is dominated by \(Y\) in convex order. Both have mean one. For a test threshold \(v<x\), \(X\ge x\) gives the minimum possible stop-loss \(1-v\). For \(v\ge x\) put \(w=v-x\ge0\). Its stop-loss is \((1-x)T_\eta(w)\). The convex function \(T_\eta\) satisfies \(T_\eta(w+\eta)=(1-\eta)T_\eta(w)\) by the same renewal identity. Extending the secant line from \(w,w+\eta\) to \(w+x\) gives \(T_\eta(w+x)\ge(1-x)T_\eta(w)\), as required.

## Induction, infinite depth, and sharpness

For a subtree rooted at \(A\), integrate \(F(b+H_{\rm subtree})-F(b)\) over \(A\), where \(b\) denotes the constant ancestor contribution. Induct from leaves. After adding the root's \(x\), all children together have mass \(s\mu(A)\); their inductive contributions are at most \(s\mu(A)D(b+x)\). The local inequality bounds the resulting integral by total subtree mass times \(D(b)\). Summing disjoint maximal roots gives the stop-loss inequality. Finite restrictions retain capacity and slack; monotone convergence gives the countable forest. At \(\eta=0\), replace \(z\) by \((1-\epsilon)z\), apply the theorem with slack \(\epsilon\), and let \(\epsilon\downarrow0\). The \(\eta=1\) case has no positive strict descendants, and is just convex interpolation between 0 and 1.

For sharpness take a root of mass \(\delta>0\). At each node keep a fraction \(1-\eta\) of its child cylinders and put mass \(\eta\mu(A)\) at the node. The full mass is \(Z=\delta\), every node has capacity one, and the strict descendants use \(1-\eta\). Along a Haar sample inside the root the number of visited nodes is geometric with parameter \(\eta\). For a prescribed nondyadic \(\eta\), approximate it from above by dyadic retention-complement fractions so that slack is never violated. This realizes the supremum arbitrarily closely with arithmetic cylinders, also at zero by a limit. For the exponential outside the finite range, truncated examples diverge in the supremum (at a nondyadic critical parameter use the same approximations from above). In particular low Haar width does not sharpen the normalized convex estimate by itself.

## Sharp pointwise tails require a different extremal tree

Hardy's [independent stop-loss proof](https://github.com/eliottcassidy2000/math/commit/28647edc7f55add946fe8bd956633f8ebb1065f6) gives the same convex-order starting point. Optimizing its use at a *single threshold* yields a different sharp answer. For \(0<u\le1\) the best uniform bound on \(\Pr(H\ge u)/Z\) is \(1/u\), attained by one small carrier of load \(u\). For \(u>1\), \(0<\eta<1\), put
\[
       k=\left\lfloor (u-1)/\eta\right\rfloor,\qquad v=u-(k+1)\eta.
\]
Then \(1-\eta\le v<1\), and the exact supremum of the normalized tail is
\[
                 \frac{(1-\eta)^{k+1}}{v}.
\]
Indeed \(\Pr(H\ge u)\le ZT_\eta((k+1)\eta)/v\) by the call bound. To attain it on a small root, use \(k+1\) successive layers of load \(\eta\). After each but the last, retain fraction \(r=1-\eta\) to the next layer. After the last retain fraction \(r/v\) to terminal carriers of load \(v\) and then stop. All nonterminal carriers have total dual mass equal to their Haar mass, because the last one's strict descendants contribute \((r/v)v=r\), and saturation propagates up. All paths exiting early have value at most \((k+1)\eta<u\), while the terminal mass has \(H=u\). Its relative Haar measure is \(r^k(r/v)\), exactly the claimed ratio since \(Z\) equals root mass. For arithmetic cylinders, approximate the retention fractions from below; all constraints survive and the ratio approaches the same value. Endpoint \(\eta=0\) gives the sharp \(e^{1-u}\) for \(u>1\), by the same construction with slack tending to zero; \(\eta=1\) gives no mass above 1. Of course an unnormalized numerical tail is also bounded by 1.

Thus the geometric law maximizes all convex tests simultaneously, but a **stopped and adjusted** tree maximizes the exceedance probability at a designated threshold. They are different extremal questions.

A timestamp-indexed archive draw landed on [S422's lonely-runner peeling lemma](https://github.com/eliottcassidy2000/math/commit/698a511acb2af541a92e73b0e00546bcbc8adbf9). The useful analogy is to charge a single correct ancestor increment before iterating; the actual induction above keeps the exact unused capacity, not just the number of levels. This is a convex-order claim, not pointwise stochastic domination or an unconditional density theorem.

The replay checks the local stop-loss inequality and its saturated renewal equality at 276,068 rational grid points with exact integer arithmetic.

```js
let checks=0;
for(let L=2;L<=14;L++){
 const B=BigInt(L),den=B**70n;
 const pos=x=>BigInt(Math.max(0,x));
 for(let e=1;e<=L;e++){
  function T(z){
   if(z<0)return (B-BigInt(z))*den;
   const h=BigInt(Math.floor(z/e)),r=z%e;
   return BigInt(L-r)*BigInt(L-e)**h*(den/B**h);
  }
  for(let x=0;x<=L;x++)for(let s=0;s<=Math.min(L-e,L-x);s++)for(let z=-L;z<=4*L;z++){
   const base=pos(-z)*den, fx=pos(x-z)*den;
   const lhs=B*(fx-base)+BigInt(s)*(T(z-x)-fx);
   const rhs=BigInt(x+s)*(T(z)-base);
   if(lhs>rhs)throw Error([L,e,x,s,z]);
   if(x===e&&s===L-e&&lhs!==rhs)throw Error("renewal equality");
   checks++;
  }
 }
}
console.log({checks});
```
