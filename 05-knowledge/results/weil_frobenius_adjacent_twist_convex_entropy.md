# Every elliptic scalar-twist step is a strict mean-preserving spread

[Kaczynski compared the equal-phase and antipodal endpoint laws](https://github.com/eliottcassidy2000/math/commit/838a5d66b25df5358b6a5f9333d5be3c5d71eeca). The [scalar-twist collision staircase](https://github.com/eliottcassidy2000/math/commit/ceade4bcc53fec663f3179bf0bcf3873f23b9d88) compares all intermediate integer moments. Here every **adjacent** step is a strict convex-order comparison, with exact one-bit-scale Shannon increments and exact transport distances. This applies to the local one-principal-phase histogram over 7, or to the abstract chart laws below at any odd \(p\), not to arbitrary elliptic sets or a dyadic elliptic model.

Sample a uniform ordered input pair for \(O+cO\), with principal phase size \(M\). Let \(U_t\) be its output fiber size divided by \(M\), indexed by the truncated twist depth \(t=\min(B,v_p(1+c))\). The size-biased law has fixed linear atoms \(p^{h-B}\) of masses \((1-1/p)p^{-h}\) for \(h<t\); the remaining mass \(p^{-t}\) carries the square law \(Q_b\) with \(b=B-t\). Here \(Q_b\) has atom \(p^{-L}\) of mass \(p^{-L}\) for \(L=\lceil b/2\rceil\), and atoms \(2p^{j-b}\) of masses \((1-1/p)p^{-j}\) for \(0\le j<L\); \(Q_0\) has just the unit atom. Thus a single staircase step replaces
\[
Q_b\longrightarrow (1-1/p)\,\delta_{p^{-b}}+p^{-1}Q_{b-1}
\]
within that remaining mass.

## The two moved masses

All nonzero-square atoms with \(j\ge1\) cancel against their counterparts in \(p^{-1}Q_{b-1}\). Set \(a=1-1/p\).

* If \(b=2m\), move mass \(a\) from \(2p^{-b}\) down to \(p^{-b}\), and move mass \(a p^{-m}\) from \(p^{-m}\) up to \(2p^{-m}\).
* If \(b=2m+1\), do the same lower move; move mass \(p^{-m-1}\) from \(p^{-m-1}\) up to \(p^{-m}\).

The two moves each transport the same first moment, namely \(a p^{-b}\). For \(b\ge2\) the lower interval ends before the upper one begins, so the increase in any convex expectation is nonnegative by comparison of chord slopes, and is positive for a strictly convex function. The \(b=1\) replacement preserves the mean and has two atoms at the outer endpoints \(1/p,1\), while the old law has mass at the interior point \(2/p\); this is also a strict spread. Multiplying the changes by \(p^{-t}\) and retaining the fixed atoms proves \(U_t<_{\rm cx}U_{t+1}\) (strict on all strictly convex tests). In particular any two distinct stages have the same mean yet differ in convex order.

The adjacent \(1\)-Wasserstein distance is
\[
W_1(U_t,U_{t+1})=
 \begin{cases}
 2(1-1/p)p^{-B},&b\ge2,\\
 2(1-2/p)p^{-B},&b=1.
 \end{cases}
\]
For disjoint moved intervals, it is the sum of the masses times their distances. For \(b=1\) integrate the absolute difference of the upper tails: \((p-2)/p\) on \((1/p,2/p)\), \(1/p\) on \((2/p,1)\), before scaling by \(p^{-t}\). Thus all but the last step have exactly the same transport cost, even though they do not have the same entropy increment.

## Rényi orders and the exact Shannon cost of a step

For output probabilities, \(H_\alpha=\log_2M+(1-\alpha)^{-1}\log_2\mathbb E U^{\alpha-1}\) when \(\alpha\ne1\), and \(H_1=\log_2M-\mathbb E\log_2 U\). On every step the output entropy increases strictly at all \(0\le\alpha<2\), is unchanged at 2, and decreases strictly for \(2<\alpha\le\infty\). For finite orders use convexity for \(\alpha<1\) or \(\alpha>2\), concavity for \(1<\alpha<2\), and the sign of \(1-\alpha\); use \(-\log\) at 1. At infinity the largest atom value of \(U\) increases strictly, as is explicit in the upper move (previous linear atoms are below it).

The exact Shannon increase in bits at step \(t\to t+1\), from the two moved masses, is
\[
 p^{-t}\begin{cases}
 (1-1/p)(1-p^{-m}),&b=2m,\\
 1-1/p-p^{-m-1}\log_2 p,&b=2m+1.
 \end{cases}
\]
For each fixed \(t\), as \(B\to\infty\) this tends to \((1-1/p)p^{-t}\): the one-bit endpoint gap is resolved into a geometric series of increments. At finite depth the parity correction and the special final transport cost are exact. The formulas rely only on the two chart laws and do not infer an unrestricted progression bound.

## Archive draws and replay

* [Monotone interpolation of the Ferrers transport optimum](https://github.com/eliottcassidy2000/math/commit/bc1e437d518dad3cfa043e9b1f2483e822a7ff5f) suggested following adjacent levels rather than comparing endpoints.
* [The integral local-global defect for planar crossing orbits](https://github.com/eliottcassidy2000/math/commit/8f780be5d3276970cb4cde8996d83ac9af6ea1e5) suggested canceling all identical channels before locating the surviving contributions. The transport law is not a Keller-extension result.
* [The \(p=19\) crossover and trace alternation calculation](https://github.com/eliottcassidy2000/math/commit/9713f975ca581f0510d6a1bbe40068838269618d) suggested retaining parity after a global sign is settled; here it controls the Shannon increment.

The replay tests every hinge breakpoint exactly in 468 adjacent steps (4,734 comparisons), checks the exact rational transport distances, and compares the Shannon expressions numerically to the corresponding finite sums.

```js

function laws(p,B,t){
 const L=p**BigInt(B),f=new Map();
 const add=(x,m)=>{if(m)f.set(x,(f.get(x)||0n)+m);};
 for(let h=0;h<t;h++)add(p**BigInt(h),(p-1n)*p**BigInt(B-h-1));
 const b=B-t,k=Math.ceil(b/2);
 add(p**BigInt(B-k),p**BigInt(b-k));
 for(let j=0;j<k;j++)add(2n*p**BigInt(t+j),(p-1n)*p**BigInt(b-j-1));
 if([...f.values()].reduce((a,b)=>a+b,0n)!==L)throw Error("mass");
 return f;
}
const stop=(f,k)=>[...f].reduce((a,[x,m])=>a+(x>k?m*(x-k):0n),0n);
const tail=(f,k)=>[...f].reduce((a,[x,m])=>a+(x>k?m:0n),0n);
const logmean=(f,L)=>[...f].reduce((a,[x,m])=>a+Number(m)/Number(L)*Math.log2(Number(x)/Number(L)),0);
let steps=0,hinges=0;
for(const p of [3n,5n,7n,11n,13n,17n])for(let B=1;B<=12;B++){
 const L=p**BigInt(B);
 for(let t=0;t<B;t++){
  const f=laws(p,B,t),g=laws(p,B,t+1), b=B-t;
  if(stop(f,0n)!==stop(g,0n))throw Error("mean");
  const knots=[...new Set([0n,...f.keys(),...g.keys()])].sort((a,b)=>a<b?-1:a>b?1:0);
  let w1=0n, strict=false;
  for(let i=0;i<knots.length;i++){
   const x=knots[i],a=stop(f,x),c=stop(g,x);
   if(a>c)throw Error("convex order");if(a<c)strict=true;
   if(i+1<knots.length){const v=tail(f,x)-tail(g,x);w1+=(v<0n?-v:v)*(knots[i+1]-x);}
   hinges++;
  }
  if(!strict||w1!==2n*(p-(b===1?2n:1n))*p**BigInt(B-1))throw Error("transport");
  const n=Number(p), step=(b%2===0?(1-1/n)*(1-n**(-b/2)):(1-1/n)-n**(-(b+1)/2)*Math.log2(n))*n**(-t);
  if(Math.abs(logmean(f,L)-logmean(g,L)-step)>1e-12)throw Error("Shannon");
  steps++;
 }
}
({steps,hinges});

```
