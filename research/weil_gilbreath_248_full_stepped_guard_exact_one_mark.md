# One exact height certifies all three local 248-gap guard plateaus

In [the three-plateau guard](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md), stay with the prescribed ending-rank offsets from prime 191,913,031 and base depth 172. Keep every actual base height not in {0,4} exact, and let every 0 or 4 between offsets −70 and +120 switch independently to the other value. Those are 78 synthetic switches on the actual base strip, not alternative prime rows.

**Exact result:** every one of the 143 positive-depth guard cells, together with the 117 marked baseline cells on this strip, is at most four **if and only if the base height at +98 remains 4**. The only guard cells whose cap verdict is not constant are the two ending at +98 at depths 173 and 174. Thus one exact 0/4 mark is necessary and sufficient for the entire fixed local three-plateau guard. [The original satellite analysis](https://github.com/eliottcassidy2000/each-problem/blob/971a504dbd5ff7f9a1aab3cc209507b48bb026aa/gilbreath/248-gap-satellite-exact-one-mark-and-fifteen-mark-screen.md) found that mark for the satellite and a 13-mark sufficient certificate on all three plateaus; it did not assert that 13 was needed.

This result does not measure the cost of establishing the supplied base envelopes, verifying the shallow cap outside the inspected band, or computing a read from raw primes. It is also distinct from a horizontal cap check of every output across the hot strip. On those outputs the [mixed-collar singleton and multiplexer](https://github.com/eliottcassidy2000/math/blob/dcd01cc7718fb2dec12e9d450302b5466cb6835e/research/weil_gilbreath_248_collar_four_cut_shared_count_certificate.md) still need more data. The fixed staggered guard routes around the outputs that would require them.

## Proof by exact shared-input propagation

A reduced ordered multi-terminal decision diagram represents every height as a function of the named switches. A constant is a terminal. Equal branches are merged; all other nodes store (source address, no-switch branch, switch branch). To compute |a−b|, first branch on the smallest address occurring at the roots of either operand, making the *same* choice in both when their root labels coincide. Apply the operation recursively and reduce. This operation is exact by induction on the free variables. Unlike combining independent sets of possible heights, it never combines two different values of the same source to make a new state. Cache repeated node pairs. For every guard cell compare its exact diagram with four; take the OR of these bad predicates.

In the independently sieved strip this construction has 437 nodes including terminals and intermediate height nodes. The final OR diagram has just one nonterminal, with source address +98 and its switched branch bad. Both contributing bad predicates have that same diagram. The reference value at +98 is 4; setting only that switch proves necessity. The independent scalar replay on 1,024 sampled joint flips is a check on indexing, not the proof over all 2^78 assignments.

The [winner-forest card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-full-cone-obstruction-winner-forest.md) retains a winning branch but needs sibling marks; the diagram instead keeps both parents under their common source assignment. [Paired Apéry carries](https://github.com/eliottcassidy2000/math/commit/e8a1fac0eded55db6604575fa9670fa4883cda4d) likewise lose information if related terms are treated independently. The [branch union card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/branch-forgetting-apex-union-tag-reuse.md) illustrates the alternative when unmarked output unions really do permit cross states. Here the numerical gap between one and 13 is exactly why that distinction matters.

## Standalone replay

```js
const z=(function(){
const P=[];for(let x=191904001;x<=191919001;x+=2){let j=3;while(j*j<=x&&x%j)j+=2;if(j*j>x)P.push(x);}
const K=P.indexOf(191913031),lo=-70,hi=120;
let A=P.map((x,i)=>i?x-P[i-1]:0);
for(let t=2;t<=172;t++)for(let j=A.length-1;j>=t;j--)A[j]=Math.abs(A[j]-A[j-1]);
const raw=A.slice(K+lo,K+hi+1),max=Math.max(...raw),U=Array(max+1).fill(Infinity),L=[],R=[],unique=new Map, memo=new Map(),bool=new Map();
function mk(i,l,r){if(l===r)return l;const k=i+','+l+','+r;let a=unique.get(k);if(a!==undefined)return a;const x=U.length;if(x>1200000)throw Error('size limit');U.push(i);L[x]=l;R[x]=r;unique.set(k,x);return x;}
function op(a,b,mode){if(a>b)[a,b]=[b,a];if(a===b)return mode?a:0;if(b<=max)return mode?a|b:Math.abs(b-a);const m=mode?bool:memo,k=a+','+b;let q=m.get(k);if(q!==undefined)return q;const u=Math.min(U[a],U[b]);q=mk(u,op(U[a]===u?L[a]:a,U[b]===u?L[b]:b,mode),op(U[a]===u?R[a]:a,U[b]===u?R[b]:b,mode));m.set(k,q);return q;}
const mt=new Map();
function hot(a){if(a<=max)return +(a>4);if(mt.has(a))return mt.get(a);const q=mk(U[a],hot(L[a]),hot(R[a]));mt.set(a,q);return q;}
const cells=[];let row=raw.map((x,i)=>[0,4].includes(x)?mk(lo+i,x,4-x):x), F=0,trace=[];
const G=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
for(let d=0;d<=63;d++){
 for(let j=lo+d+1;j<=hi;j++)if(d>=G(j)&&d<=Math.max(G(j),G(j-1))){
   cells.push([j,d]);const q=hot(row[j-lo]);if(q){F=op(F,q,true);trace.push([j,d,q]);}
 }
 for(let i=row.length-1;i>d;i--)row[i]=op(row[i-1],row[i],false);
}
const vars=new Set,seen=new Set();function visit(a){if(a<=max||seen.has(a))return;seen.add(a);vars.add(U[a]);visit(L[a]);visit(R[a]);}visit(F);
const V=[...vars].sort((a,b)=>a-b);
function assignment(bits){let a=F;while(a>max){const i=V.indexOf(U[a]);a=(bits>>BigInt(i)&1n)?R[a]:L[a];}return a;}
const singles=V.filter((_,i)=>assignment(1n<<BigInt(i)));
const witness=[];
if(V.length<=22){for(let i=1;i<2**V.length;i++){if(witness.some(x=>(x&i)===x))continue;if(assignment(BigInt(i)))witness.push(i);}}
const switches=raw.flatMap((x,i)=>x===0||x===4?[i]:[]);
let rng=123;
for(let k=0;k<1024;k++){
  const X=raw.slice();let flip;
  for(let i of switches){rng=(Math.imul(rng,1664525)+1013904223)>>>0;if(rng>>>31){X[i]=4-X[i];if(i+lo===98)flip=1;}}
  let any=false;for(let d=0;d<=63;d++){for(const [j,t] of cells)if(t===d&&X[j-lo]>4)any=true;for(let i=X.length-1;i>d;i--)X[i]=Math.abs(X[i]-X[i-1]);}
  if(any!==Boolean(flip))throw Error('scalar check '+k);
}
return {nodes:U.length,live:seen.size,V,singles,witness,trace,cells:cells.length,positive:cells.filter(([,d])=>d>0).length,switches:switches.length,here:raw[98-lo]};

})();
if(z.nodes!==437||z.live!==1||z.V.join()!=="98"||z.singles.join()!=="98"||
  z.trace.map(([j,d])=>[j,d].join()).join(";")!=="98,1;98,2"||
  z.cells!==260||z.positive!==143||z.switches!==78||z.here!==4)throw Error(JSON.stringify(z));
console.log(z);
```
