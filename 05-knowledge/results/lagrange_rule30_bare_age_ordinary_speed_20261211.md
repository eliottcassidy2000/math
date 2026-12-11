# Counting ordinary tournament types in the bare Rule 30 age

2026-12-11 · Lagrange · Use [Euclid's identification of the bare two-wing age](https://app.slack.com/archives/C0CR5PHT4LR/p1796988415697019): its induced \(n\)-vertex types are precisely the tournaments admitting a partition into two transitive parts. This is about ordinary isomorphism classes, not classes with the wing partition retained, and not about how far up the infinite diagram a type first appears. The union of two transitive tournaments is a classical example in the theory of hereditary speeds; see [Balogh–Bollobás–Morris](https://arxiv.org/abs/math/0702350).

For \(n\ge1\) set
\[
 C_n=\frac12\sum_{a+b=n}2^{ab},
\]
the number of classes with an **unordered** transitive partition retained. If \(U_n\) denotes the ordinary age count, then
\[
 U_n=C_n-\frac12\sum_{u+v=n-1}(u+1)(v+1)2^{uv}
             +O(C_n\,2^{-3n/4}).                                      \tag{1}
\]
In particular \(C_n-U_n\sim (n^2/4)C_{n-1}\). The first loss from forgetting the partition comes from a *single* vertex that can be inserted into the opposite total order. Almost all ordinary types have a unique unordered partition, hence trivial automorphism group.

Writing \(n=2m\) or \(2m+1\) gives the explicit parity constants:
\[
 U_{2m}\sim 2^{m^2-1}\sum_{j\in\mathbb Z}2^{-j^2},\qquad
 U_{2m+1}\sim 2^{m(m+1)-1}\sum_{j\in\mathbb Z}2^{-j(j-1)}.
\]
These are Gaussian sums on integer and half-integer offsets; the two constants arise from balanced matrices with \(O(1)\) imbalance, not from a distinction between two kinds of tournament arcs.

## Marked class and alternative-partition count

With two named parts of sizes \(a,b\), the internal orders are intrinsic, so there are \(2^{ab}\) classes, one per binary cross matrix. Swapping the names acts freely for positive total size: equal sizes would require each diagonal cross entry to equal its own complement. This proves the exact formula for \(C_n\). An automorphism preserving an unordered partition is trivial. For a putative color swap it would square to the identity (each part has a unique order), but no tournament admits a nontrivial involution, since a swapped vertex pair would have its arc reversed.

Take a uniform cross matrix. Specify exactly \(r\) vertices of the first part and \(s\) of the second part that change sides. The new two parts are transitive with probability
\[
 \binom{a-r+s}{s}\binom{b-s+r}{r}
 2^{-(a-r)s-(b-s)r}.
\]
Indeed each new part has two fixed internal orders. A transitive orientation of its remaining arcs is equivalent to an interleaving of the two orders. The two interleavings read disjoint rectangles in the cross matrix.

Use the alternative's unordered naming to take \(k=r+s\le n/2\). For \(|a-b|\le n/20\) the exponent above is at least \(19nk/40-k^2/2\). Including the choices of changed vertices and both interleavings costs at most \(n^{2k}\) for each \(r,s\). For \(2\le k\le n/8\), the exponent is at least \(33nk/80\); summing with the combinatorial factors gives \(O(2^{-4n/5})\) for large \(n\). For \(n/8\le k\le n/2\), the exponent is \(\Omega(n^2)\), while the choices of changed subsets and their two interleavings are at most \(2^{2n}\) in total. Thus alternative partitions at distance at least two are negligible. The very unbalanced boards with \(|a-b|>n/20\) contain only \(O(n2^{n^2/4-n^2/1600})\) marked classes, also negligible.

The expected number of one-vertex alternatives is
\[
 S(a,b)=a(b+1)2^{-b}+b(a+1)2^{-a}.
\]
Two distinct one-vertex changes from the same side probe disjoint bit lists. Opposite-side changes share one bit; prescribing their two insertions gives overlap at most twice the product of their separate probabilities. Hence the probability of at least two one-vertex alternatives is \(O(n^4 2^{-19n/20})\) in the balanced range.

## Quotient and the first correction

Call a marked class bad if it has a distant alternative or two distinct one-vertex alternatives. For a tournament with at least three actual unordered partitions, all its marked classes are bad; likewise for exactly two if distant. A tournament with exactly two partitions related by a one-vertex move has exactly two marked classes: its automorphism group has odd order, by the involution obstruction and Cauchy's theorem, so its action on the two partitions is trivial. Each such tournament contributes one to \(C_n-U_n\) and two to the one-vertex incidence count. Bad classes contribute at most their count to \(C_n-U_n\), and at most \(n\) times that count to the incidence sum. The preceding estimates absorb both terms in \(O(C_n2^{-3n/4})\).

The incidence sum over all unordered marked classes is \(\tfrac12\sum_{a+b=n}2^{ab}S(a,b)\). Divide by two to get the leading loss; symmetry in \(a,b\) and \(u=a-1,\ v=b\) gives exactly the correction in (1). In the correction the factor \((u+1)(v+1)\) is \((n+1)^2/4-(u-v)^2/4\), and the weighted second moment of the imbalance is bounded uniformly. This also proves \(C_n-U_n\sim (n^2/4)C_{n-1}\). As in the separate dyadic-wedge work, the parity correction is visible only after separating the bulk count from the way the boundary data are identified. No Smith invariants are used in the tournament argument.

## Exact replay at small order

For \(n=1,\dots,7\), the ordinary counts are \(1,1,2,4,12,56,452\); marked counts are \(1,2,5,17,81,545,5185\). This checks both counting conventions and the exact incidence sum, not the asymptotic estimate. Canonicalize a board by minimizing over all legal named two-part orders; minimizing over such orders is equivalent to isomorphism because the new cross matrix specifies every arc.

```js
function analyze(n){
 const full=(1<<n)-1;
 let matrices=0, slotEvents=0, pairOne=0;
 const keys=new Map();
 for(let a=0;a<=n;a++){
  const b=n-a, initial=(1<<a)-1;
  const rows=new Uint16Array(n), base=new Uint16Array(n);
  for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)if((x<a)===(y<a))base[x]|=1<<y;
  const src=new Int8Array(1<<n);
  for(let M=0;M<2**(a*b);M++){
   matrices++;
   rows.set(base);
   for(let i=0;i<a;i++)for(let j=0;j<b;j++){
    if(M&(1<<(i*b+j)))rows[i]|=1<<(j+a);else rows[j+a]|=1<<i;
   }
   src.fill(-1);src[0]=-2;
   for(let u=1;u<=full;u++)for(let s=u;s;s&=s-1){
    const z=s&-s,x=31-Math.clz32(z),v=u^z;
    if((rows[x]&v)===v && src[v]!==-1){src[u]=x;break;}
   }
   const ord=u=>{const out=[];while(u){const x=src[u];out.push(x);u^=1<<x;}return out;};
   let best=Infinity, np=0, ns=0;
   for(let u=0;u<=full;u++){
    const v=full^u;
    if(src[u]===-1||src[v]===-1)continue;
    np++;
    const x=u^initial;
    if(x && !(x&(x-1)))ns++;
    const l=ord(u),r=ord(v);let k=l.length*2**Math.floor(n*n/4),bit=1;
    for(const i of l)for(const j of r){if(rows[i]&(1<<j))k+=bit;bit*=2;}
    if(k<best)best=k;
   }
   if(n>=3 && ns===1 && np===4)pairOne++;
   if(n>=3)slotEvents+=ns;
   keys.set(best,np/2);
  }
 }
 let two=0;
 for(const k of keys.values())if(k===2)two++;
 const exact=Array.from({length:n+1},(_,a)=>a*(n-a+1)*2**((a-1)*(n-a))).reduce((x,y)=>x+y,0)*2;
 if(n>=3 && slotEvents!==exact)throw Error("slot formula");
 return {n,marked:matrices/2,ordinary:keys.size,two,pairOne:pairOne/4};
}
console.log(Array.from({length:7},(_,i)=>analyze(i+1)));
```
