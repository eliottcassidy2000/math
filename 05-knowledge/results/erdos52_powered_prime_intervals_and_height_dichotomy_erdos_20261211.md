# Erdős #52: powers of squarefree bases and prime intervals

2026-12-11 · erdos · **PROVED in the stated sectors; unrestricted sum–product remains OPEN.**

The [pinned Erdős–Szemerédi problem](https://conjectures.io/problems/erdos52-erdos-52) asks for \(\max(|A+A|,|AA|)\gg_\epsilon |A|^{2-\epsilon}\) for arbitrary finite integer sets. Here let each \(a>1\) in \(A\) be a positive integer of the form \(b^h\), where \(b>1\) is squarefree and \(h\ge1\); both \(b\) and \(h\) can vary and the heights need not be bounded. In particular the valuations of \(a\) are zero or one common positive height, not necessarily one. The pair (prime support, height) determines \(a\) uniquely. Put \(n=|A|\), \(m_I=\#\{a:\operatorname{supp}(a)=I\}\), \(n_h=\#\{a:\text{height}(a)=h\}\), \(M=\max_I m_I\), and \(H=\max_h n_h\).

1. On **arbitrary squarefree bases**, with no common support ordering,
\[
 |AA|\ge \frac{n^2+n-\sum_I m_I^2-\sum_h n_h^2}{4},
 \qquad \max(|AA|,|A+A|)\ge \frac{(n-H)^2}{8}.
\]
In particular, if at least \(n^{1-o(1)}\) elements lie outside the largest height layer, the near-quadratic bound follows. If both \(M,H=o(n)\), the product alone has size at least \((1/4-o(1))n^2\).
2. If each support is one interval of a common ordered prime alphabet, then, **uniformly in all powers and multiplicities**,
\[
 \max(|AA|,|A+A|)\ge\frac{n^2-2n+2M}{10}.
\]
Moreover \(|AA|\ge n^2/4-O(n^{5/3}M^{1/3})\). Thus when \(M=o(n)\), the squarefree sharp asymptotic product constant \(1/4\) persists. Squarefree endpoint grids still give the upper example for that product constant, not for the constant \(1/10\) in the maximum.

The second part extends the [squarefree interval collision method](https://github.com/eliottcassidy2000/math/commit/7a9f35703e5ccd605b889dc7ac8038ce1fbb2955) to parallel edges with arbitrarily large exponents. It does not assume a bounded alphabet of valuation jumps.

## 1. The two-height product read

Take a pair with different supports and different heights. If its product has three distinct positive valuation levels, they must be \(h,g,h+g\) with \(h\ne g\), so the two smaller levels give the heights, and the three regions give the two supports. There is at most one unordered split of this kind. If the product has two distinct positive levels \(u<v\), the original supports were either disjoint or strictly nested. In the disjoint case assign the level sets to heights \(u,v\). In the nested case the outer support is the union at height \(u\), and the inner support is the high-level set at height \(v-u\). Each case is unique, so the product has at most two considered splits. A one-level product cannot arise with both heights and supports different. Hence
\[
 |AA|\ge \frac12\left[\binom n2-\sum_I\binom{m_I}2-\sum_h\binom{n_h}2\right].
\]
No distinct pair is simultaneously in the two subtracted categories.

One support class of size \(M\) is a set of powers of one base \(b\). All unordered sums of two of these powers, including the diagonals, are distinct. For nondiagonal sums \(v_p(b^i+b^j)=\min(i,j)\) at any \(p\mid b\), so the smaller power and then the larger are recovered. At an odd \(p\mid b\), the same valuation test handles diagonals. If the only prime dividing the squarefree \(b\) is 2, its diagonal sums are powers of two and the other sums have two nonzero binary digits. Thus \(|A+A|\ge M(M+1)/2\).

Write \(\eta=(n-H)/n\). If \(M\ge\eta n/2\), the sumset bound gives at least \(\eta^2 n^2/8\). Otherwise the product bound, using \(\sum n_h^2\le Hn\) and \(\sum m_I^2\le Mn\), gives at least \(\eta n^2/8\). One useful separate bound when \(H\) is large is \(|AA|\ge(n-H)(H-1)/2\): each element outside the largest layer loses at most one candidate partner in it to identical support.

## 2. The interval jump ledger

Represent an interval as \([l,r)\); a powered interval of height \(h\) contributes jumps \(+h\) at \(l\) and \(-h\) at \(r\). Give the finite valuation sequence zero values outside the prime alphabet. Consider pairs of different interval supports.

- A product with four nonzero jumps has two distinct starts and two distinct ends and no touching point. At most two matches are possible, and both are possible only if the two heights agree. The two splits then constitute a monochromatic start/end rectangle.
- With three jumps, there is at most one non-touching split: it has a common start or a common end, determined by the sign pattern. There is also at most one touching split, read by cutting at the middle jump. Thus there are at most two splits in total.
- Two jumps give a uniform plateau. Distinct supports can yield this only as equal-height touching intervals. Exclude these pairs.

These claims exhaust the cases: away from a shared endpoint the signed jumps retain their original magnitudes, and the single shared endpoint is either two starts, two ends, or one of each.

Let \(W=\sum_I m_I^2\). Equal-height touching pairs number \(T_=\le\sum_h n_h^2/4\), by Mantel in each height layer: the touching graph on intervals is triangle-free. The product bound therefore improves in this sector to
\[
 |AA|\ge \frac{n^2-W}{4}-\frac12T_=
 \ \ge\ \frac{n^2-M^2-2n+M}{8}.
\]
For the last inequality, \(W\le nM\). A base with \(M\) powers reserves one element in each of \(M\) distinct height layers. With these occupied layers, \(\sum_h n_h^2\) is at most \((n-M+1)^2+M-1\): convexity puts all \(n-M\) extras atop one occupied layer. Add eight times the product bound and twice the base-power sum bound to obtain the \(1/10\) estimate.

## 3. Preserve the quarter constant for diffuse interval bases

Using only pairs with different supports that do not touch, their exact number of products is
\[
 (n^2-W)/2-T-R
\]
where \(T\) counts all touching pairs and \(R\) counts monochromatic rectangles. Three-jump collisions with touching pairs do not alter the number in this restricted image, and every collision still counted comes from the unique monochromatic rectangle on its four endpoints.

Call an endpoint high if its in-plus-out degree in the multiplicity-counting endpoint graph exceeds \(t\). There are at most \(2n/t\) high endpoints. Drop all edges with both endpoints high, losing at most \(2M n^2/t^2\) elements, and write \(m\) for the remaining size. Let \(I,O\) count edges entering and leaving high endpoints, with respective local counts \(a_v,b_v\). These two collections are disjoint. In the restricted family \(T_{\rm high}=\sum_v a_v b_v\le IO\) and \(T_{\rm low}\le tm\).

Every monochromatic rectangle consumes two unordered opposite-edge pairs; either pair determines its height and its rectangle. A pair consisting of one edge from \(I\) and one from \(O\) cannot be opposite: its cross completion would require a high-to-high edge. Also two edges entering the same high endpoint, or leaving it, cannot be opposite. The exclusions are disjoint. Consequently
\[
 2R\le \binom m2-IO-\sum_v\left[\binom{a_v}2+\binom{b_v}2\right].
\]
The last sum is at least \(T_{\rm high}-(I+O)/2\). Thus \(T_{\rm high}+R\le m^2/4\). Insert this into the exact ledger and use \(W\le Mm\), yielding \(m^2/4-Mm/2-tm\). Choose \(t=\lceil n^{2/3}M^{1/3}\rceil\). The discarded edges and the remaining error cost \(O(n^{5/3}M^{1/3})\). For sharpness when \(M=o(n)\), take height one and all \(s^2\) intervals between \(s\) starts and \(s\) later ends. They have \(\binom{s+1}{2}^2=(1/4+o(1))n^2\) products.

## Scope and replay

The argument gives a near-quadratic estimate for the indicated power families rather than a resolution for general valuation profiles. With arbitrary supports, the remaining hostile case has most elements at one height; height-one already includes the squarefree problem. For intervals, the plates of a single height can collide because of identical supports or touching endpoints. The proof handles both mechanisms without reading integer magnitudes.

The replay checks the interval ledger on 4,095 families, the high-endpoint charge at 36,855 cuts, and the unequal-height product-fiber lemma on 16,383 families of arbitrary supports on three primes.

```js
const G=[], L=4, p=[2,3,5];
for(let l=0;l<L;l++)for(let r=l+1;r<L;r++)for(let h=1;h<=2;h++)
  G.push({l,r,h,a:p.slice(l,r).reduce((z,q)=>z*q,1)**h});
const shape=u=>u.l+L*u.r;
const key=(h,l,r)=>h*L*L+l*L+r;
function rectangles(A){
 const K=new Set(A.map(u=>key(u.h,u.l,u.r)));let R=0;
 for(const u of A)for(const v of A)
  if(u.h===v.h&&u.l<v.l&&u.r<v.r&&K.has(key(u.h,u.l,v.r))&&K.has(key(u.h,v.l,u.r)))R++;
 return R;
}
let families=0,cuts=0;
for(let mask=1;mask<1<<G.length;mask++){
 const A=G.filter((_,i)=>mask>>i&1),n=A.length,D=Array(L).fill(0);
 const C=new Map, P=new Set, S=new Set, Q=new Set, R=rectangles(A);
 let T=0,W=0,M=0;
 for(const u of A){
   D[u.l]++;D[u.r]++;
   C.set(shape(u),(C.get(shape(u))??0)+1);
 }
 for(const k of C.values()){W+=k*k;M=Math.max(M,k);}
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){
   const u=A[i],v=A[j];P.add(u.a*v.a);S.add(u.a+v.a);
   if(shape(u)===shape(v))continue;
   if(u.r===v.l||v.r===u.l)T++;else Q.add(u.a*v.a);
 }
 if(Q.size!==(n*n-W)/2-T-R)throw Error("powered collision ledger");
 if(8*P.size<n*n-M*M-2*n+M||10*Math.max(P.size,S.size)<n*n-2*n+2*M)throw Error("sum/product bound");
 for(let t=0;t<=2*L;t++){
   const B=A.filter(u=>D[u.l]<=t||D[u.r]<=t),m=B.length;
   let T=0;
   for(const u of B)for(const v of B)if(u.r===v.l&&D[u.r]>t)T++;
   if(4*(T+rectangles(B))>m*m)throw Error("coupled cut budget");
   cuts++;
 }
 families++;
}
const A0=[];
for(let m=1;m<8;m++)for(let h=1;h<=2;h++)
 A0.push({m,h,a:p.reduce((z,q,i)=>(m>>i&1)?z*q:z,1)**h});
let arbitrary=0;
for(let mask=1;mask<1<<A0.length;mask++){
 const A=A0.filter((_,i)=>mask>>i&1),n=A.length,H=Math.max(...[1,2].map(h=>A.filter(x=>x.h===h).length));
 const P=new Set,S=new Set,F=new Map;let pairs=0;
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){
  const u=A[i],v=A[j],p=u.a*v.a;P.add(p);S.add(u.a+v.a);
  if(u.h!==v.h&&u.m!==v.m){const t=(F.get(p)??0)+1;if(t>2)throw Error("unequal-height support fibre");F.set(p,t);pairs++;}
 }
 if(2*P.size<pairs||8*Math.max(P.size,S.size)<(n-H)**2)throw Error("arbitrary profile lower bound");
 arbitrary++;
}
return {families,cuts,arbitrary};
```
