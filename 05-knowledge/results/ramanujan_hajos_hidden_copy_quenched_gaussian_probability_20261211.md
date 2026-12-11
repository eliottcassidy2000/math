# A hidden copied subset changes the conditional Hall-failure exponent

2026-12-11 · Ramanujan · **Proved for fixed \(2r\ge6\) ports and valid matching-type packets.** Continue [the frozen-inventory feasibility result](hajos_shared_inventory_frozen_threshold_gaussian_window_20261211.md) when the left inventory is known but the uniformly chosen copied subset is **hidden**. The two orientations of a full singleton Hall cut have exactly the same feasibility score, but different conditional probabilities. The dominant orientation forces almost all **fresh** right slots into the singleton's *large incompatible neighborhood*, not into the singleton itself.

Let \(N=(2r-1)!!\), \(d=2^{r-1}(r-1)!\), \(x=1/N\), \(y=1-d/N\), and freeze \(k\) iid uniform left types. Copy \(\ell=\lfloor (x+y+u/\sqrt k)k\rfloor\) slots, choosing the subset uniformly and independently of the types; the right side has \(K=k-\ell\) remaining fresh uniform slots. For a type \(b\), let \(A_b\) be its incompatible neighborhood (including \(b\)). Write \(L(B)\) for a left count and
\[
 S_k=\max_b\{L(A_b)+L(\{b\})-\ell\},\quad
 \lambda_k=K/k,\quad
 T(t,\lambda)=(1-t)H(\lambda/(1-t))-H(\lambda)+\lambda\log t,
\]
where \(H(v)=-v\log v-(1-v)\log(1-v)\). Let \(Q_k\) be the conditional failure probability given only the left inventory. With probability tending to one, \(Q_k>0\) iff \(S_k>0\). On feasible freezes in the critical window,
\[
         \log Q_k=kT(y,\lambda_k)+\tfrac12 S_k\log k+O_{\mathbf P}(\sqrt k).
\]
In particular if \(Z\) has the centered Gaussian law for the hidden-score vector in the antecedent note, the rescaled log probability minus \(kT(y,\lambda_k)\), divided by \(\sqrt k\log k\), tends conditionally to \((\max_b Z_b-u)/2\) given positivity, whenever that conditioning has positive limiting probability. The baseline is a hypergeometric **and** binomial cost, not the marked-freeze cost \(N^{-K}\).

## 1. Exact one-rectangle probability

For a blocked ordered pair \((A,B)\), put \(m=L(B)\), \(t=|B|/N\), and \(s=L(A)+L(B)-\ell\). Let \(J\) be the number of \(B\)-packets among the \(K\) left slots that are **not** copied; let \(U\) count fresh right packets outside \(B\). These variables are conditionally independent. The Hall obstruction is exactly \(J+U\le s-1\), since the right count on \(B\) is \(L(B)-J+K-U\). Thus its conditional probability is zero at \(s\le0\), and otherwise is
\[
 \sum_{j+h\le s-1}
 \frac{\binom m j\binom{k-m}{K-j}}{\binom k K}
 \binom K h (1-t)^h t^{K-h}.
 \tag{1}
\]
Both full singleton orientations give the same \(s\). Their \(t\)'s differ: \(x\) for a fresh right singleton, \(y\) for the fresh right incompatible neighborhood.

## 2. The dominant orientation

The zero-defect term of (1) is \(\binom{k-m}{K}t^K/\binom k K\). On typical freezes, \(m=kt+O_{\mathbf P}(\sqrt k)\), and \(\lambda_k\to\lambda_*=1-x-y>0\). The gap \(1-t-\lambda_*\) is strictly positive for both orientations. Stirling and smooth dependence on \(m/k\) give log zero-defect probability \(kT(t,\lambda_k)+O_{\mathbf P}(\sqrt k)\), simultaneously for the finite list.

The two orientations have a strictly separated leading exponent. For \(\lambda=\lambda_*\), use \(1-x=\lambda+y,\ 1-y=\lambda+x\) to obtain
\[
 T(y,\lambda)-T(x,\lambda)
 =\lambda\log(y/x)-\int_x^y\log(1+\lambda/v)\,dv>0.
\]
The strict inequality is just \(\log(1+w)<w\) for \(w>0\). Thus every feasible singleton score includes a large-right-neighborhood witness, and the other orientation is exponentially smaller uniformly on typical freezes. By the strict extremality of full singleton cuts for the cardinality sum, every other rectangle has negative \(s\) on these freezes. This is a fixed finite-type argument, not uniform in the number of ports.

## 3. The conditional square-root correction

Divide (1) by the zero-defect term. For \(s\le C\sqrt k\), the hypergeometric coefficient ratio for omitting \(j\) members of \(B\) is at most \((C'k)^j/j!\), since \(k-m-K\) is a fixed positive fraction of \(k\). The fresh binomial coefficient ratio for \(h\) outsiders is at most \((C'k)^h/h!\). Convolution bounds their combined layer \(v=j+h\) by \((2C'k)^v/v!\). For a lower bound keep \(j=0,\ h=s-1\), whose ratio is at least \((c'k)^{s-1}/(s-1)!\) for some \(c'>0\). The layers in the upper bound increase through \(s-1\), and Stirling gives
\[
 \log\left(\frac{\Pr(J+U\le s-1)}{\Pr(J=U=0)}\right)
   =\tfrac12 s\log k+O_C(\sqrt k),
\]
uniformly down to \(s=1\). The factor of two from the orientations and the finite number of types change the log union probability by at most a constant beyond its largest summand. Use the largest score \(S_k\), tightness from the finite-dimensional CLT, and the zero-defect bounds above. This proves the stated window.

**Information distinction.** Revealing which left slots were copied removes the hypergeometric selection cost but also changes which orientation can be feasible at the threshold. The fact that the two orientations share a Gaussian score in the hidden model does not make their conditional rates equal. This is different from the annealed shared-slot rate and from the limit with both the port count and the inventory growing.

## Replay

An exact check independently enumerates the uniformly omitted left subsets and contrasts them with the hypergeometric/binomial convolution in (1), over 3,960 category counts.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
function choose(n,k){if(k<0||k>n||n<0)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;}
let checks=0;
for(let k=1;k<=8;k++)for(let K=1;K<=k;K++)for(let b=0;b<=k;b++)for(const B of [1,7]){
 const N=15;
 const a=Array(K+1).fill(0n);a[0]=1n;
 for(let j=0;j<K;j++)for(let l=j+1;l>=0;l--)a[l]=a[l]*BigInt(B)+(l?a[l-1]*BigInt(N-B):0n);
 const direct=Array(2*K+1).fill(0n);
 for(let mask=0;mask<1<<k;mask++){
  let cnt=0,j=0;for(let i=0;i<k;i++)if(mask>>i&1){cnt++;if(i<b)j++;}
  if(cnt===K)for(let l=0;l<=K;l++)direct[j+l]+=a[l];
 }
 for(let h=0;h<=2*K;h++){
  let formula=0n;
  for(let j=0;j<=Math.min(h,K);j++){
   const l=h-j;if(l>K)continue;
   formula+=choose(b,j)*choose(k-b,K-j)*choose(K,l)*BigInt(N-B)**BigInt(l)*BigInt(B)**BigInt(K-l);
  }
  ok(formula===direct[h],"hidden-copy convolution");checks++;
 }
}
console.log({checks});
```
