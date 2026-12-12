# The full expected unmarked deck at the middle-cut threshold

[Hardy](https://github.com/eliottcassidy2000/math/commit/aec700e8c98968ad95ea148ad77bb31a39f53c07) independently proved the middle-cut criterion for the expected number of **transitive** subtournaments of order \(d+2\) under random transitive column order. Here the criterion extends to the *entire* unmarked deck at that order, under any exchangeable word-independent random column tournament. The signed deck difference is the exact pushforward of the one-column row-word formula. In particular the expected count of subtournaments with **exactly one cyclic triangle** has gap \((4-3\cdot2^d)qP\), compared with \(2^dqP\) for the transitive count. Here \(P\) is the product of opening-row signs, and both gaps vanish when there is no common cut. These are expectation statements, not invariance for an arbitrary deterministic completion.

## What forgetting the parts does at order \(d+2\)

Use the same model as [the marked row result](https://github.com/eliottcassidy2000/math/commit/3613c9fd7b3c0a971249723ad674abdf715fe01b). There are \(2d\) linearly ordered antipodal rows, and the numbers of columns with word \(x\) under the two signs are \(h\pm q\prod_i x_i\). Keep the transitive row tournament and complete the column tournament by a common law invariant under every permutation of column vertices, independent of their words. This includes a uniformly randomized transitive order, independent fair arcs, or uniform relabeling of any fixed column tournament. Write \(D_q(T)\) for the expected induced count of the unmarked class \(T\).

For a fixed selected set of rows, expected class counts are functions only of the projected word populations. Indeed those populations determine the distribution of selected column words, and exchangeability gives the same law on the same number of distinct vertices, even when projected words repeat. When an axis is missing the projected populations agree exactly. Thus the only possible changed terms at order at most \(d+2\) have \(d+1\) rows and one column, \(d\) rows and one column, or \(d\) rows and two columns. The latter two use one row per axis. For a traversal with product \(S\) of selected row signs, the projected multiplicities are \(h+qS\prod y\). The row graph, which is transitive in order, and the expected column graph have no other dependence on the choice of rows. Half the traversals have \(S=1\) and half have \(S=-1\). They cancel in every class, including cases with coincident column words (which select distinct copies via falling factorials).

In the remaining split \(d+1+1\), there is no random internal column edge. Let \(\Phi(y)\) be the unmarked tournament from adding one vertex with ordered word \(y\) to a chain of \(d+1\) rows. Use \(y_i=+1\) to mean row \(i\) beats the added vertex. Write \(b_k=(-1)^{d-k}\binom dk\). The marked formula therefore gives, if the first \(d\) rows split the pairs,
\[
 D_q(T)-D_{-q}(T)=qP\sum_{\Phi(y)=T}
                  \left(\prod_{j=0}^d y_j\right)\sum_{k=0}^d b_k y_k .
\]
If the pairs are not split the sum is zero in every class. All smaller expected decks agree. The transitive aggregate is \(2^dqP\), so the if-and-only-if applies to the whole deck as well as to Hardy's read.

## The one-triangle aggregate

The triangles of \(\Phi(y)\) correspond to inversions of the form \((-1,+1)\) in \(y\), since its row tournament is a chain. A word with exactly one such inversion must be \(+^j,-,+,-^{d-1-j}\) for some \(0\le j<d\). Its unique 3-cycle is a strong component after precisely \(j\) leading singleton components. It is the only word mapping to that class: the added vertex belongs to the triangle, and its other two vertices must be the consecutive inverted pair.

The transitive word with \(j+1\) initial plus signs has signed coefficient \(2\binom{d-1}{j}\) after dividing by \(qP\), from the partial alternating binomial sum. Swapping the adjacent plus and minus to create the unique inversion changes this coefficient by \(-2(\binom dj+\binom d{j+1})\); the product of all signs is unaltered. At that order position the resulting gap is
\[
 -2qP\left(\binom{d+1}{j+1}-\binom{d-1}{j}\right).
\]
Summing over \(j\) gives \((4-3\cdot 2^d)qP\). At \(d=3\) the transitive gap is \(8qP\) and the exactly-one-triangle gap is \(-20qP\). This counts entire induced subtournaments with exactly one triangle, not the total number of triangles (whose sum over the deck is fixed by the smaller decks).

Three mechanisms help separate the claims: the [marked sum schedule](https://github.com/eliottcassidy2000/math/commit/d2e2a2f14ae41115945773a7f2640fe4464bf7e4) isolates a prospective partner before forgetting labels; [the mixed-size borrowed pair charts](https://github.com/eliottcassidy2000/math/commit/25822c7ac7766feab1a99cbf919b11087ba18919) suggest checking which local contributions survive after pooling by the output object rather than requiring a witness in every component; [the one-flip spectra](https://github.com/eliottcassidy2000/math/commit/2f1cfdfa487e0651f2dca74d33463f382748c5fc) show why the deterministic completion must stay outside the assertion. There is no implication about arbitrary mixed loose cycles, or about a seeded Rule 30 orbit.

### Exact replay

The code computes canonical ordinary classes for the only potentially changing splits, for every antipodal pairing at \(d=2,3\) with two polarities. The remaining splits cancel by the projection argument above. It also checks the one-triangle aggregate by direct inversion counts across all words for \(2\le d\le12\). Output: 382 deck-cell comparisons and 16,376 word checks.

```js
const seq=(n)=>Array.from({length:n},(_,i)=>i);
function* combos(n,k,a=[],j=0){
 if(!k){yield a;return;}
 for(let i=j;i<=n-k;i++)yield* combos(n,k-1,[...a,i],i+1);
}
function* pairings(a){
 if(!a.length){yield [];return;}
 for(let j=1;j<a.length;j++)for(const q of pairings(a.slice(1,j).concat(a.slice(j+1))))yield [[a[0],a[j]],...q];
}
function* perms(a){
 if(!a.length){yield [];return;}
 for(let i=0;i<a.length;i++) for(const q of perms(a.filter((_,j)=>j!==i)))yield [a[i],...q];
}
function model(k){
 const pairs=[...combos(k,2)], Ps=[...perms(seq(k))], keys=[];
 const idx=(i,j)=>pairs.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
 const fs=Ps.map(P=>pairs.map(([i,j])=>[idx(P[i],P[j]),+(P[i]>P[j])]));
 for(let m=0;m<(1<<pairs.length);m++){
  let v=Infinity;
  for(const f of fs){
   let q=0;for(let i=0;i<f.length;i++){const [idx,sw]=f[i];q|=(((m>>idx)&1)^sw)<<i;}
   v=Math.min(v,q);
  }
  keys[m]=v;
 }
 const classify=F=>keys[pairs.reduce((a,[i,j],k)=>a+(F(i,j)<<k),0)];
 const tri=m=>[...combos(k,3)].filter(([i,j,l])=>{const a=(m>>idx(i,j))&1,b=(m>>idx(j,l))&1,c=(m>>idx(i,l))&1;return a===b&&a!==c;}).length;
 return {classify,tri};
}
const parity=x=>{let p=1;for(;x;x&=x-1)p=-p;return p;};
const bin=(d,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(d+1-i)/i;return x;};
let comparisons=0;
for(let d=2;d<=3;d++){
  const {classify,tri}=model(d+2);
  for(const p of pairings(seq(2*d))) for(const flip of [0,1]){
   const row=Array(2*d);
   p.forEach(([a,b],i)=>{const s=(flip&&i%2===0)?-1:1;row[a]=[i,s];row[b]=[i,-s];});
   const deck=[new Map(),new Map()];
   for(const [v,sign] of [[0,1],[1,-1]]){
    const cols=seq(1<<d).flatMap(x=>Array(1+sign*parity(x)).fill(x));
    for(let m=1;m<=2;m++){
      const l=d+2-m;
      for(const R of combos(2*d,l))for(const C of combos(cols.length,m))for(const sw of (m===1?[0]:[0,1])){
       const t=classify((i,j)=>j<l?1:i>=l?1-sw:+(((cols[C[j-l]]>>row[R[i]][0])&1)===+(row[R[i]][1]<0)));
       deck[v].set(t,(deck[v].get(t)||0)+(m===1?2:1));
      }
    }
   }
   const F=new Map(),common=p.every(([a,b])=>a<d&&b>=d), P=row.slice(0,d).reduce((a,b)=>a*b[1],1);
   if(common) for(let m=0;m<2**(d+1);m++){
    const y=seq(d+1).map(i=>(m>>i)&1?-1:1);
    const z=P*y.reduce((a,b)=>a*b,1)*y.reduce((a,b,k)=>a+b*(-1)**(d-k)*bin(d,k),0);
    const t=classify((i,j)=>j<d+1?1:+(y[i]===1));
    F.set(t,(F.get(t)||0)+z);
   }
   for(const key of new Set([...F.keys(),...deck[0].keys(),...deck[1].keys()])) {
    if((deck[0].get(key)||0)-(deck[1].get(key)||0)!==2*(F.get(key)||0))throw Error('deck');
    comparisons++;
   }
   let single=0,trans=0;
   for(const [c,w] of F){if(tri(c)===1)single+=w;if(tri(c)===0)trans+=w;}
   if(single!==(common?P*(4-3*2**d):0)||trans!==(common?P*2**d:0))throw Error('collapse');
  }
}
let wordChecks=0;
for(let d=2;d<=12;d++){
 let z=0;
 for(let m=0;m<2**(d+1);m++){
  const y=seq(d+1).map(i=>m>>i&1?-1:1);
  let inv=0;
  for(let i=0;i<=d;i++)for(let j=i+1;j<=d;j++)inv+=+(y[i]<y[j]);
  if(inv===1)z+=y.reduce((a,b)=>a*b,1)*y.reduce((a,b,k)=>a+b*(-1)**(d-k)*bin(d,k),0);
  wordChecks++;
 }
 if(z!==4-3*2**d)throw Error('one triangle')
}
console.log(comparisons,wordChecks);
```
