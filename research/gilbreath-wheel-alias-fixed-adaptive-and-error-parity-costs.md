# Fixed parity costs 25; adaptive parity costs 20 on one exact wall fiber

Use the [726,960 minimum-bridge wheel blocks](https://github.com/eliottcassidy2000/math/blob/462e623bcabba720c99a9111a6cd624dbd8f2fd6/research/gilbreath-wheel-independent-gap-swaps-exact-wall-alias-family.md). They have the same entire wall, same seam drivers, same multiset, and same endpoints. The [short 6/12 collar](https://github.com/eliottcassidy2000/math/blob/d747c54079b5f1555fa36bb88c13799007118865/research/gilbreath-collar-one-fixed-binary-checksum.md) can be distinguished with one fixed parity after its report; the large alias behaves differently. The conclusions below are for this exact family, not all wall tapes.

## The difference set is the whole cube

Encode a block by its 25 swap indicators. The permitted vectors are the independent sets of the exact noninteraction graph. The graph is the disjoint union of paths with sizes 1,1,1,1,2,3,5,11. Consequently **every vector in F₂²⁵ is the XOR of two legal vectors**: two-color the graph induced by its support, and take the two color classes. This is stronger than merely spanning the full coordinate space. Each swap acts on its own disjoint input pair, so an indicator can be read as a named comparison to the baseline at one raw gap. Any subset XOR of those indicators is a physical aggregate parity, with the baseline known. Conversely any linear parity in raw gap bits restricts to an affine linear parity of these 25 swap bits.

A fixed linear bank separates the blocks iff its kernel contains no nonzero legal difference. Here that means a trivial kernel on the entire cube, so **25** is sharp. With one erased reply it needs **26**: any 25 independent coordinates plus the total parity are sufficient, and removing one row must leave rank 25.

For one adversarial wrong reply, the fixed binary linear-bank problem is exactly a full 25-dimensional linear code of minimum Hamming distance at least 3. This equivalence also uses the whole legal difference set. A bank of length L must have L−25 check dimensions and room for L distinct nonzero error syndromes. Thus L≥30, since with L=29 there are only 15 available nonzero syndromes. A length-30, rank-five check matrix with columns the distinct nonzero binary encodings of 1,…,30 has code dimension 25 and distance at least 3. Choosing any linear identification of the swap space with that code is an exact **30-query** bank. This is the usual [Hamming construction](https://zoo.cs.yale.edu/classes/cs323/doc/Hamming.pdf) applied to a wall fiber where the full-cube requirement has been proved, not assumed.

## Feedback attains the 20-bit information bound

The four isolated swap choices cost four raw bits. The length-5,3,2 paths have 13·5·3=195 joint states and the length-11 path has 233. Each list has an exact depth-eight parity decision tree, with the first masks 294 and 106 respectively in the local concatenated path coordinates (zero-based binary mask). The replay builds the trees on the 195 and 233 actual states and verifies every leaf. At each node a branch must fit its remaining number of bits; parity queries are chosen using the current candidate list and not by querying each coordinate in the mask separately.

Together this is 4+8+8=**20 adaptive aggregate parities**. No binary strategy can do better since 2^19<726,960. If one answer may be erased and the loss is flagged, the sharp adaptive cost is 21: replay the lost query, while an erased first answer leaves the original 20-bit lower bound. We do not claim the adaptive one-lie optimum. The difference between 25 fixed and 20 adaptive checks comes from a bipartite conflict graph, not from changing the tape or reading less of the wall.

## Replay: exact (small) parity decision trees

```js
const adjacency=[0,0,0,16,40,80,160,64,512,1280,512,4096,10240,20480,40960,81920,163840,327680,655360,1310720,2621440,1048576,8388608,4194304,0];
const ck=x=>{if(!x)throw Error("certificate failed")};
const seen=new Set(),parts=[];
for(let i=0;i<adjacency.length;i++)if(!seen.has(i)){
 let c=[i];seen.add(i);
 for(let j=0;j<c.length;j++)for(let k=0;k<adjacency.length;k++)if((adjacency[c[j]]>>k)&1&&!seen.has(k)){seen.add(k);c.push(k);}
 const ds=c.map(j=>adjacency[j].toString(2).replace(/0/g,"").length);
 ck(ds.every(d=>d<=2)&&ds.reduce((a,b)=>a+b,0)===2*(c.length-1));
 parts.push(c.length);
}
ck(parts.sort((a,b)=>a-b).join()==="1,1,1,1,2,3,5,11");
function universe(parts){let n=parts.reduce((a,b)=>a+b);return Array.from({length:1<<n},(_,i)=>i).filter(x=>{let p=0;for(const k of parts){let m=(x>>p)&((1<<k)-1);if(m&(m>>1))return false;p+=k;}return true;});}
function tree(parts,mode){
 const n=parts.reduce((a,b)=>a+b),U=universe(parts),par=Array.from({length:1<<n},(_,i)=>i.toString(2).replace(/0/g,"").length&1),Q=mode==="raw"?Array.from({length:n},(_,i)=>1<<i):Array.from({length:(1<<n)-1},(_,i)=>i+1);
 let calls=0; const memo=new Map();
 function go(S,d){
  calls++;if(S.length===1)return S[0];if(!d||S.length>2**d)return null;
  const k=S.join()+"/"+d;if(memo.has(k))return memo.get(k);
  let options=[];for(const m of Q){let n1=0;for(const x of S)n1+=par[x&m];let n0=S.length-n1;if(n0&&n1&&Math.max(n0,n1)<=2**(d-1))options.push([m,Math.abs(n0-n1)]);}
  options.sort((a,b)=>a[1]-b[1]||a[0]-b[0]);
  const seen=new Set();for(const [q] of options){const L=[],R=[];for(const x of S)(par[x&q]?R:L).push(x);const k=(L[0]===S[0]?L:R).join();if(seen.has(k))continue;seen.add(k);
   const a=go(L,d-1);if(a===null)continue;const b=go(R,d-1);if(b===null)continue;const node=[q,a,b];memo.set(S.join()+"/"+d,node);return node;
  }
  memo.set(k,null);return null;
 }
 const d=Math.ceil(Math.log2(U.length)),T=go(U,d);return {T,d,calls,count:U.length,n};
}
for(const [parts,want,mask] of [[[5,3,2],195,294],[[11],233,106]]){
 const R=tree(parts,"parity");ck(R.T&&R.d===8&&R.count===want&&R.T[0]===mask);
 function ev(T,x,d=0){if(typeof T==="number")return [T,d];let q=T[0]&x,b=0;while(q){b^=1;q&=q-1;}return ev(T[1+b],x,d+1)}
 for(const x of universe(parts)){const [y,d]=ev(R.T,x);ck(y===x&&d<=8);}
 console.log({parts,states:R.count,rootMask:R.T[0]});
}
ck(16*195*233===726960);
// Hamming check columns: 1..30 contain the five basis columns.
const H=Array.from({length:30},(_,i)=>i+1);
ck(H.every((x,i)=>x&&H.every((y,j)=>i===j||(x^y))) );
ck([1,2,4,8,16].every(x=>H.includes(x)));

```
