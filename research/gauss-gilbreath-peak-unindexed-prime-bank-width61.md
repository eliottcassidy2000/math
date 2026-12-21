# Eleven unindexed prime witnesses reduce the Gilbreath peak to width 61

At P=2909, in the standard window [967754,968226], [Hadamard's one indexed mod-8 bit](https://github.com/eliottcassidy2000/math/blob/3b3f2f5fc40b201880cd3b6eaffc4b6265edbebc/research/hadamard-gilbreath-peak-width-one-indexed-anchor.js) reduces peak width from 2359 to 297 on the observed answer. [Euler replayed the opposite answer](https://github.com/eliottcassidy2000/math/blob/8c2d8b6e36394b41125b0450f5e1b5c0f7ca10aa/research/gilbreath-peak-bit-knowing-both-answers.md): it retains 2359. Conditioning on each value separately confirms that **the genuine prime 14957573 by itself reproduces the full 2359 width and coalesces at row 139** when assigned to rank 968185. The other 3 assignments give peak widths 577, 297, and 135. The expensive candidate cannot be disposed of by factoring or by picking a different digit of the same rank in a worst-answer analysis.

There is a different repair. Require inclusion of the following **eleven prime values, without marking any of their ranks**:

    14957633 14957653 14957681 14957729 14957737 14957809 14957821 14957849 14957893 14958029 14958037

The original indexed mod-4 tape and two outer anchors still apply. The new inputs are ordinary primality witnesses in the span; none requires knowing its rank or its relation to the next listed witness. Every hypothetical adjacency which jumps strictly over any named prime is impossible. Use this rule on raw candidate edges before folding, and trim states without a complete path. Exactly two values still fit at rank 968185 (14957633 and 14957653). Nevertheless the whole window now has **peak width 61** (at row 33) and all completions agree by **row 80**. The certificate does not recover one unique indexed anchor and does not assume the false candidate is composite. It trades a cheap-with-known-rank read for a somewhat larger unindexed bank while achieving a smaller window.

A single unindexed prime cannot force out that expensive rank assignment: the union of possible values over its rank menus contains every actual prime in this finite window. For the displayed bank, dropping any one prime restores at least one completion with the expensive rank assignment, as tested by the same raw graph (this is minimal *within this bank for excluding that assignment*, not a lower bound for width-61 certificates). The method does not lower the full-panel sieve cutoff and does not prove the infinite conjecture.

## Why the edge test is exact

A strictly increasing path from fixed outer endpoints contains every prescribed value in the open interval iff no consecutive edge crosses a prescribed value strictly. This is an ordered gluing constraint, not an indexed read. The structural analogy is [rank-free cap witness chains](gauss-gilbreath-rank-free-sharp-cap70-depth-six.md), where a prime inside an apparent gap kills it outright. [The five-port split](gauss-gilbreath-exact-multivertex-tensor-cut.md) compresses the same language; [the rigid peak](https://github.com/eliottcassidy2000/math/blob/4bc9675b5c32ab495f7751b7cc648e104a6cfba8/research/riemann-gilbreath-peak-exact-fresh-width-2289-leaf-reduction.md) shows why changing allowed inputs pays much more here.

## Replay

Use the definitions in the linked Hadamard replay. In make(), keep a raw edge from candidate index j to y only if it also satisfies:

```js
(z.witnesses || []).every(x => x <= C[j] || x >= C[y])
```

Then run the code below instead of the original benchmark. Ordinary primality of each witness can be checked by trial division on these small numbers.

```js
function trim(G) {
 const out=Array(G.length);let ids=G.at(-1).map(()=>0);out[G.length-1]=[[]];
 for(let i=G.length-2;i>=0;i--){let next=[],map=[];
  for(let j=0;j<G[i].length;j++){
   let e=G[i][j].filter(([,k])=>ids[k]>=0).map(([v,k])=>[v,ids[k]]);
   map[j]=e.length?next.length:-1;if(e.length)next.push(e);
  }
  ids=map;out[i]=next;
 }
 if(out[0].length!==1)throw Error("empty");
 return out;
}
const z=setup(2909,halfGaps()), l=967754,h=968226,r=968185;
const W=[14957633,14957653,14957681,14957729,14957737,14957809,14957821,14957849,14957893,14958029,14958037];
function prime(x){ if(x<2)return false;for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true; }
if(!W.every(x=>prime(x)&&z.pr[l]<x&&x<z.pr[h]))throw Error("witness");
let G=reduce(trim(make({...z,witnesses:W},l,h)),2),peak=0,at=0,d=0;
for(;;d++){
 let w=count(G).width;if(w>peak){peak=w;at=d;}
 if(singleton(G))break;
 G=reduce(foldNFA(G,60000),2);
}
if(String([peak,at,d])!=="61,33,80") throw Error("replay");
console.log({peak,at,d});

const menus=[];
for(let i=l;i<=h;i++){
 const V=[];
 for(let j=z.E[i];j<=z.L[i];j++)if(!((z.C[j]^z.pr[i])&2))V.push(z.C[j]);
 menus.push(V);
}
function fit(s,v,menus,r) {
let prev=[menus[0][0]];
 for(let i=1;i<menus.length;i++){let nex=[],j=0,k=0,lower=0;
  for(let y of (i===r?[v]:menus[i])){while(k<s.length&&s[k]<y)lower=s[k++];while(j<prev.length&&prev[j]<lower)j++;if(j<prev.length&&prev[j]<y)nex.push(y);}
  if(!nex.length)return false;prev=nex;
 }
 return prev.length>0;
}
const surviving=menus[r-l].filter(v=>fit(W,v,menus,r-l));
if(String(surviving)!=="14957633,14957653" ||
   W.some(x=>!fit(W.filter(y=>y!==x),14957573,menus,r-l)))
 throw Error("rank-free branch audit");
```
