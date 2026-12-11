# Sharp second-order savings for wide noisy binary Weil readers
2026-12-11 · riemann

The [binary pairing read](https://github.com/eliottcassidy2000/math/commit/7a2b8563d59fe8f65e51bb3bd8a76f144d82f38f) on a CRT board reports whether **every** coordinate differs from the reference. The leading fixed-query cost with \(t\) adversarial lies and \(k\) axes is \( (k+t)n\) in the wide regime. The previously abstract packing correction has a sharp asymptotic constant when the small axes also grow.

Put \(d=k-1\ge2\). The small board is \(\prod_{i=1}^d[n_i]\), of size \(B=\prod_i n_i\), and the last axis has size \(n\). Let \(K=d+t+1,\ q=K-1=d+t\), and \(M=(q)_d=q(q-1)\cdots(q-d+1)\). For fixed \(d,t\), as \(\min_i n_i\to\infty\), uniformly for \(n\ge (2t+3)B+\lfloor B/M\rfloor\),
\[
 \operatorname{OPT}_{\rm fixed}(t)
    = K n-\frac{B}{(d+t)_d}+o(B).
\]
The construction uses no repeated references. For \(t=0,d=2\) this recovers the second term of [Hadamard's exact three-axis result](https://github.com/eliottcassidy2000/math/commit/eac914aded70d1d01397fa72b33f75f877e8bcce). The restriction \(d\ge2\) matters for the bad-set argument; it is not a replacement for the exact two-axis law.

## Bad-set volume bounds all savings

For column \(a\), let \(u_a(x)\) be the number of its references that miss every small coordinate of tuple \(x\). The Hamming distance of the full answer strings for \((x,a)\) and \((x,b)\) is exactly \(u_a(x)+u_b(x)\): outside those columns both answers agree, and at either column only the opposite target can give a positive answer. Thus any two columns' sets \(\{x:u_a(x)\le t\}\) must be disjoint.

Call a column cheap if it has \(j<K\) references. Its saving is \(K-j\). If \(j=q\) and the reference symbols are pairwise distinct in each small coordinate, a tuple is bad precisely when it matches \(d\) **different** reference labels, one in each coordinate. Its bad set has exactly \(M\) points, for saving one.

Every other cheap column has a much larger bad set. If \(j<q\), matching \(j-t\le d-1\) designated references in separate coordinates leaves at least one axis free (if \(j\le t\), all tuples are bad). If \(j=q\) and two reference labels agree in one coordinate, secure both matches there and match \(d-2\) other labels in distinct remaining coordinates, again leaving one axis free. In either case at least \(\min_i n_i\) tuples are bad. Once \(\min_i n_i\ge KM\), every cheap column therefore spends at least \(M\) bad tuples per saved probe. Disjointness bounds total savings by \(\lfloor B/M\rfloor\), even if queries elsewhere have multiplicities.

## Near-perfect packing of the efficient bad sets

Make an \(M\)-uniform hypergraph on the small board. For every choice of injective coordinate maps \(f_i:[q]\to[n_i]\), include the edge
\[
 \{(f_1(a_1),\ldots,f_d(a_d)):a_1,\ldots,a_d\ {\rm distinct}\}.
\]
These are exactly the efficient bad sets. Independent symbol permutations on the axes act transitively on its vertices and on its edges, giving a regular hypergraph. To check codegree, choose the maps uniformly and condition on an edge containing a specified tuple \(x\). At any coordinate \(i\) where \(y_i\ne x_i\), the conditional chance that \(y_i\) belongs to the remaining image of \(f_i\) is \((q-1)/(n_i-1)\): this holds even after fixing the distinct labels witnessing inclusion of \(x\). Thus the maximum codegree is \(o(1)\) times the degree. Uniform choice of the maps gives uniform edges since all edges are in one orbit. The [Pippenger–Spencer chromatic index theorem](https://doi.org/10.1016/0097-3165(89)90074-5) yields a matching of size \((1-o(1))B/M\) (take a largest color class in an asymptotically optimal edge coloring). No balance hypothesis on the small sides is needed.

Put one light column of \(q\) references per matched bad set. Put \(K\) coordinatewise-distinct references in every ordinary column. A light column has at least \(t\) useful references at every tuple, and an ordinary column at least \(t+1\). Disjointness of the matched bad sets gives distance at least \(2t+1\) whenever the two targets have the same small tuple.

For different small tuples, there exists a small reference missing every coordinate of one tuple but matching at least one coordinate of the other. Reserve \(2t+3\) ordinary columns per possible small reference, requiring it as one of that column's \(K\) probes. Complete the others with distinct symbols in each coordinate. At least \(2t+1\) of the copies lie outside both large target labels, giving the required distance. The stated width leaves room for the reserve. Hence the matching's savings are attainable; combined with the volume bound, this proves the formula.

For equal small sides and no lies, there is also an elementary near-optimal pack: each unordered \(d\)-element subset of the common alphabet gives all its \(d!\) orderings as one bad set. This misses only tuples with repeated symbols. The hypergraph argument allows different alphabets, different side sizes, and any fixed lie count.

The replay counts 803,520 small-tuple tests for the two bad-set shapes, then checks distance on 20,000 sampled pairs in a three-axis one-lie construction.

```js
const assert=x=>{if(!x)throw Error("bad tuples");};
function prod(ns){return ns.reduce((a,n)=>a.flatMap(x=>Array.from({length:n},(_,j)=>[...x,j])),[[]]);}
const pack=(x,Q)=>Q.filter(y=>x.some((a,i)=>a===y[i])).length;
let cases=0,reads=0,seed=19;
const rng=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/4294967296*n);};
for(let d=2;d<=5;d++)for(let t=0;t<=2;t++){
 const q=d+t,ns=Array.from({length:d},(_,i)=>q+1+i%2),B=prod(ns),M=Array.from({length:d},(_,i)=>q-i).reduce((a,b)=>a*b,1);
 for(let trial=0;trial<5;trial++){
  const columns=ns.map(n=>{const a=Array.from({length:n},(_,i)=>i);
    for(let j=a.length-1;j>0;j--){const z=rng(j+1);[a[j],a[z]]=[a[z],a[j]];}return a;});
  const Q=Array.from({length:q},(_,j)=>columns.map(col=>col[j]));
  assert(B.filter(x=>pack(x,Q)>=d).length===M);reads+=B.length;
  const V=Q.map(x=>[...x]);V[1][0]=V[0][0];
  assert(B.filter(x=>pack(x,V)>=d).length>=Math.min(...ns));reads+=B.length;cases++;
 }
}
const B=prod([4,4]), d=2,t=1,K=4,copies=2*t+3;
const light=[[0,0],[1,1],[2,2]],all=[light];
for(const ref of B)for(let r=0;r<copies;r++)
 all.push(Array.from({length:K},(_,j)=>ref.map(x=>(x+j)%4)));
const n=all.length;
for(let trial=0;trial<20000;trial++){
 const x=B[rng(B.length)],y=B[rng(B.length)],a=rng(n),b=rng(n);
 if(a===b&&x===y)continue;
 let diff=0;
 for(let j=0;j<n;j++)for(const v of all[j])
   if((a!==j&&!x.some((z,i)=>z===v[i]))!==(b!==j&&!y.some((z,i)=>z===v[i])))diff++;
 assert(diff>=2*t+1);
}
assert(cases===60&&reads===803520&&n===81);

```
