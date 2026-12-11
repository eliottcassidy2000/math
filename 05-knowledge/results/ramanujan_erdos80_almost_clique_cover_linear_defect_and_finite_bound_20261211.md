# The clique-cover book bound is stable under missing inside edges

**PROVED.** Let a simple \(n\)-vertex graph have a partition into at most \(k\ge2\) nonempty parts, each missing at most an \(\epsilon\) fraction of its inside pairs. Set \(c=e(G)/n^2\) and \(\beta=1/k\), and let \(B\) be its largest book (zero when no edge is in a triangle). Then
\[
 \frac{B+2}{n}+3\epsilon\ \ge\
 \beta+\frac{\big(2c-\beta-(k-1)/n\big)_+^2}{1-\beta}.
\]
This proves \(O(k/n)\), rather than \(O(\sqrt{k/n})\), finite error in the density inequality for exact clique covers, and an \(O(\epsilon)\) loss in the normalized book coefficient for almost-clique covers. A linear loss in \(\epsilon\) is genuinely necessary above the disjoint-clique threshold. No assumption that every edge is in a triangle is required for the lower bound. This extends [Lagrange's pooled clique-cover method](lagrange_erdos80_k_clique_cover_book_threshold_20261211.md), not the unrestricted Erdős problem.

## Robust pooled pair count

Fix a part \(S\) of size \(s\), with \(m\le\epsilon\binom{s}{2}\) missing inside pairs and \(E\) edges to its complement. If \(u,v\in S\) are adjacent, they have at least \(s-2-d_{\rm miss}(u)-d_{\rm miss}(v)\) common neighbors inside. Their outside codegree is therefore at most \(B-s+2+d_{\rm miss}(u)+d_{\rm miss}(v)\). A missing pair has outside codegree at most \(n-s\). Summing the actual outside codegrees gives
\[
 \sum_{w\notin S}\binom{d_S(w)}2
 \le \binom{s}{2}(B-s+2)+m(n-B-2)+2m(s-1)
 \le \binom{s}{2}n(t-s/n),\qquad t=(B+2)/n+3\epsilon.
\]
The sum of missing-degree charges over present pairs is at most \((s-1)\sum_{u\in S}d_{\rm miss}(u)=2m(s-1)\). Nonnegativity gives \(s/n\le t\) for \(s\ge2\); it also holds for singletons. In particular \(t\ge\beta\). We may assume \(t<1\), since otherwise the conclusion is immediate.

For \(a=s/n\) and \(p=E/[s(n-s)]\), Cauchy on the outside degrees gives
\[
 p^2-p/s\le (1-1/s)(t-a)/(1-a).
\]
The quadratic root is at most \(\sqrt{(t-a)/(1-a)}+1/s\); this is the finite improvement, keeping the linear term in \(p\) instead of replacing it by 1 before taking a square root. Even for singleton \(s=1\) the bound holds. The degree sum in this part, divided by \(sn\), is thus at most \(f_t(a)+(1-a)/s\), with \(f_t(a)=a+\sqrt{(t-a)(1-a)}\). The elementary decreasing concavity of \(f_t\) on \([0,t]\) makes \(a f_t(a)\) concave. Sum after multiplying by \(a\), pad empty parts with zero, and apply Jensen:
\[
 2e(G)/n^2\le \beta+\sqrt{(t-\beta)(1-\beta)}+(k-1)/n .
\]
Here the total finite error is \((\#\text{nonempty parts}-1)/n\). Inversion proves the result.

## Why a linear tolerance cost cannot be removed

Fix \(k,c\) with \(\beta<2c<1\), and take a balanced independent-block graph with within-block edge probability \(1-\epsilon'\), \(\epsilon'=\epsilon-o(1)>0\), and cross probability \(p+\beta\epsilon'/(1-\beta)\), where \(p=(2c-\beta)/(1-\beta)\). For fixed small \(\epsilon>0\), the within probability still exceeds the cross probability. Add \(o(1)\) to the cross probability to meet the density constraint with high probability; take the internal missing probability below \(\epsilon\) by more than its concentration scale. Books across blocks have leading coefficient no larger than those inside, by the Cauchy bound on the two block-probability vectors. For every pair codegrees concentrate uniformly by independent sampling over third vertices, and all edges lie in triangles with high probability. The maximum normalized book is therefore at most
\[
 \beta(1-\epsilon)^2+(1-\beta)\big(p+\beta\epsilon/(1-\beta)\big)^2+o(1)
 =\beta+(1-\beta)p^2-2\beta(1-p)\epsilon+O_k(\epsilon^2)+o(1).
\]
This disproves an \(o(\epsilon)\) robustness claim for fixed \(k,c\); it does not assert the best constant in the robust lower bound.

## Replay

Run in Node: all graphs at orders 3–6, against the balanced partition for each \(k\), including examples with missing inside edges and edges in no triangle.

```js
const pc=x=>{let z=0;for(;x;x&=x-1)z++;return z};
let checked=0;
for(let n=3;n<=6;n++)for(let k=2;k<=n;k++){
 const parts=Array.from({length:k},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>j%k===i));
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let mask=0;mask<1<<E.length;mask++){
  const R=Array(n).fill(0);
  for(let z=0;z<E.length;z++)if(mask>>z&1){const [i,j]=E[z];R[i]|=1<<j;R[j]|=1<<i}
  let B=0,M=0;
  for(const [i,j] of E)if(R[i]>>j&1){M++;B=Math.max(B,pc(R[i]&R[j]))}
  let eps=0;
  for(const S of parts){
   const size=S.length;if(size<2)continue;
   let missing=0;
   for(const i of S)for(const j of S)if(i<j&&!(R[i]>>j&1))missing++;
   eps=Math.max(eps,2*missing/(size*(size-1)));
  }
  const beta=1/k,t=(B+2)/n+3*eps, u=2*M/n**2-beta-(k-1)/n;
  if(t<beta-1e-12 || (u>0&&u*u>(t-beta)*(1-beta)+1e-12))throw Error([n,k,mask]);
  checked++;
 }
}
console.log({checked});
```
