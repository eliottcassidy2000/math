# Base change of an optimal one-parameter read with one long mark

Continue [Hadamard's cutoff bound](hadamard_optimal_one_parameter_visible_mixed_box_cutoff_20261212.md) and [Euler's exact monomial comparison](euler_three_mark_exact_monomial_cutoff_gap_20261212.md). An optimal nonlinear read constructed once at a small cutoff can be **lifted to every larger p-power cutoff on one distinguished mark**. Conversely, after a finite threshold such an optimal long read is possible only if the small read was already possible. This reduction preserves the field and keeps the same short jet data rather than searching again at each depth.

Let the short mark cutoffs be \(D_1,\ldots,D_r\), p-powers with maximum \(P\ge2\). Define \(k_i=P/D_i\) and the fixed address set
\[
 \mathcal S=\{a\in\mathbb Z_{\ge0}^r:\sum_i k_i a_i<P\},\qquad M=|\mathcal S|.
\]
Give one additional (long) mark \(y\) cutoff \(D\), any p-power with \(D\ge P\). Put \(\nu=D/P\). The visible quotient consists of \(y^b x^a\) with \(b+\nu\sum_i k_i a_i<D\). The top visible weighted degree \(D-1\) has exactly M words, one for every short address. Their tail bound forces target cutoff at least \(DM\). We ask exactly when this sharp lower bound is attained.

**Theorem.** The following are equivalent:
1. The small cutoff list \((P,D_1,\ldots,D_r)\) has a one-parameter read at its lower bound \(PM\).
2. There exist \(f_i\in K[u]/u^M\) such that \(\{\prod_i f_i^{a_i}:a\in\mathcal S\}\) is a basis.
3. Every p-power \(D\ge P\) in place of the distinguished P has a read at \(DM\).

Moreover, for **any one** p-power \(D\ge\max(P,M+1)\), attaining \(DM\) at that D already implies all three. No extension of K or generic parameter choice is required.

## Extract the jet coordinates at the top degree

At cutoff PM, each generator has initial order at least \(Mk_i\), with \(k_y=1\). The \(M\) top-degree words give a basis of the last M target coefficients, beginning at exponent \(M(P-1)\). At least one word has nonzero coefficient at that first exponent. Every variable occurring in it therefore has minimal permitted order. Since the top weight \(P-1\) is prime to p, at least one of these variables has weight one: all weights larger than one are multiples of p. Permute the equal-P variables so this one is the distinguished mark. This relabeling does not change the address problem (its remainder contains the same cutoff list). Write its substituted polynomial as \(u^M g(u)\) with \(g\) a unit, and the short substitutions as \(u^{Mk_i}g_i(u)\).

Divide the top-degree block by the common factor \(u^{M(P-1)}\), and by the unit \(g^{P-1}\) modulo \(u^M\). A boundary word with short address a becomes \(\prod_i (g_i g^{-k_i})^{a_i}\), because its y-exponent is \(P-1-\sum_i k_i a_i\). This extracts the asserted basis of short jets.

At any long cutoff \(DM\) with \(D-1\ge M\), the pure visible word \(y^{D-1}\) guarantees **this specific long mark** has initial order exactly M. Otherwise its image order is at least \((M+1)(D-1)\ge DM\) and it vanishes. The same top-degree extraction applies with weights \(\nu k_i\); dividing by the unit \(g^{D-1}\) yields the short basis with \(f_i=g_i g^{-\nu k_i}\). Thus one long optimal read above the threshold forces the original small jet construction.

## Lift once the short jets are known

For any D substitute
\[
 y\longmapsto u^M,\qquad x_i\longmapsto u^{M\nu k_i}f_i(u)
 \quad\bmod u^{DM}.
\]
The defining nilpotences hold by order, as do all invisible weighted words. A visible word of weight W begins at (or after) \(MW\). In any linear combination use the least weight with nonzero coefficients; all greater weights vanish in its first M-coefficient block. Within that block, the contributing short jet products are a subset of the short basis and are independent, so the combination does not vanish. This proves injectivity on the visible quotient and sharpness of the tail lower bound.

Examples over the original fields:
* Over \(\mathbb F_2\), any number r of square-zero short marks, plus **one** arbitrary long dyadic mark, have exact cutoff \(D(r+1)\). Take \(f_i=u^i\), since at most one short variable can occur.
* Over \(\mathbb F_2\), cutoffs \((4,4,D)\) have exact target \(10D\) for all dyadic \(D\ge4\), by Hadamard's \(u,\ u^2+u^3+u^4+u^9\) jets.
* The analogous \((4,4,4,D)\) target is \(20D\), lifting the known \(80\)-cutoff read.
* Over \(\mathbb F_3\), \((3,3,D)\) has target \(6D\) for all powers \(D\ge3\), using \(u,\ u^2+u^3\).

This is an exact finite read-compression result. It shifts the question of arbitrarily deep target cutoffs into one fixed finite jet basis, not into a claim that every such finite basis exists.

## Replay for the displayed explicit jets

The replay checks the rank of the first M-coefficient block at every visible weight in twelve mixed boxes, including dyadic \(D=128\). A later block need not be empty; minimal-weight separation is what makes the read faithful.

```js
function weightedAudit(p,D,P,f){
 const r=f.length,M=f[0].length,K=D/P;
 const zero=()=>Array(M).fill(0),one=zero();one[0]=1;
 const mul=(a,b)=>{const c=zero();for(let i=0;i<M;i++)if(a[i])for(let j=0;i+j<M;j++)if(b[j])c[i+j]=(c[i+j]+a[i]*b[j])%p;return c;};
 const powers=f.map(x=>{const a=[one];for(let j=1;j<P;j++)a.push(mul(a.at(-1),x));return a;});
 const rank=L=>{const A=L.map(x=>x.slice());let z=0;for(let i=0;i<M;i++){
  let j=z;while(j<A.length&&!A[j][i])j++;if(j===A.length)continue;[A[j],A[z]]=[A[z],A[j]];
  let iv=1;while(A[z][i]*iv%p!==1)iv++;
  for(let h=z+1;h<A.length;h++){const c=A[h][i]*iv%p;for(let k=i;k<M;k++)A[h][k]=(A[h][k]-c*A[z][k]+p*p)%p;}z++;
 }return z;};
 const X=[];
 const enumerate=(i,left,v,s)=>{if(i===r){X.push([s,v]);return;}for(let j=0;j<=left;j++)enumerate(i+1,left-j,mul(v,powers[i][j]),s+j);};
 enumerate(0,P-1,one,0);
 if(X.length!==M)throw Error("boundary size");
 let words=0;
 for(let w=0;w<D;w++){
  const L=X.filter(([s])=>K*s<=w).map(x=>x[1]);
  if(rank(L)!==L.length)throw Error("collision");
  words+=L.length;
 }
 return {p,P,D,M,target:D*M,words};
}
const F=(M,I)=>Array.from({length:M},(_,i)=>+I.includes(i));
for(const D of [4,8,16,64])console.log(weightedAudit(2,D,4,[F(10,[1]),F(10,[2,3,4,9])]));
for(const D of [3,9,27,81])console.log(weightedAudit(3,D,3,[F(6,[1]),F(6,[2,3])]));
for(const D of [2,4,32,128])console.log(weightedAudit(2,D,2,Array.from({length:13},(_,i)=>F(14,[i+1]))));

```
