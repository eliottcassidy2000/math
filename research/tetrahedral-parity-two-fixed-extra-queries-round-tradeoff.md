# Tetrahedral parity: 13 reads need three batches, 14 need two

An unknown subset of the six edges of K4 is read through named XOR queries, with at most two wrong replies and no repeated query. Start with the four star XORs, the four face XORs, and the six edge singletons. Fix **any** two adjacent-edge XORs with independent restrictions to the invisible four-cycle space. These are the same 48 minimal feasible menus of [the fixed-bank result](https://github.com/eliottcassidy2000/math/blob/bdef1fd331ea1ea04d53f8e0d46b1a07d7c19f8e/research/tetrahedron-named-versus-parity-fault-budgets.md), not [the menu with all twelve adjacent-edge XORs](https://github.com/eliottcassidy2000/math/blob/154e0adaec4982c7911f5a9218b7a7ff22213039/research/tetrahedral-parity-full-adjacent-menu-thirteen-adaptive.md).

| Allowed batches | Sharp worst-case number of parity reads |
|---|---:|
| One fixed bank | 15 |
| Two batches, second chosen from the first replies | 14 |
| Three batches or unrestricted feedback | 13 |

**A single 10-query opening works for all three symmetry types.** Read all four stars, the face opposite vertex 0, and the five singletons other than edge 23. Then choose one fresh query; after hearing its reply, choose two more as a batch. In the edge order 01,02,03,12,13,23, the two added parities have representative masks (3,5), (3,9), and (3,20) under vertex permutations, with respectively 12, 12, and 24 menus. The same opening also works if the last two batch sizes are swapped. At 14, a two-batch design can open with six reads for every menu, but not fewer for this worst-case total.

## Proof and replay

For a fixed history (K,A), store which coordinates K have been asked and the subset A that answered one. A secret x survives if the Hamming distance of its replies from A on K is at most two. Its remaining error budget is r(x)=2 minus that distance. For any proposed final batch H, the balls of replies for x and y are disjoint exactly when their word distance on H is greater than r(x)+r(y). This tests the final batch without enumerating fault placements. Before the final batch, choose a subset of fresh queries and require success for both values of every reply in that batch. An early finish can be padded, so variable smaller last batches cannot improve the lower bound for two batches.

Linearity permits quotienting received words by adding any allowed secret's complete reply word restricted to K. This translates the secrets bijectively and preserves every remaining budget, including in future batches. The two-batch exhaustion iterates one received word per quotient class using nonpivot coordinates of the masked linear code. It checks all fixed first batches of each size; for each first reply class, it tests every fresh last batch with the allowed size. The staged upper bound uses the same pair test after the middle batch. This proves the batch tradeoff for each representative, hence all 48 variants under permutation of the vertices.

Unlimited feedback still cannot use twelve queries. After padding to depth twelve, each of 64 secrets has 1+12+66 distinct transcripts indexed by its set of wrong reply positions. A deterministic tree cannot share a transcript between secrets. The count 5056 exceeds the 4096 binary leaves. This is a parity-observer theorem, not a physical table realization.

```js
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
const star=Array.from({length:4},(_,i)=>E.reduce((s,e,j)=>s|(e.includes(i)?1<<j:0),0));
const all=[...star,...star.map(x=>63^x),...E.map((_,j)=>1<<j)];
const X=Array.from({length:63},(_,i)=>i+1);
const word=(q,x)=>q.reduce((w,m,i)=>w|((pop(m&x)&1)<<i),0);
const distance=(q,b)=>Math.min(...X.map(x=>pop(word(q,x)&b)));
if(pop(7967)!==10||distance(all,7967)!==3)throw Error('one error');
const extras=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)
  if(E[i].some(v=>E[j].includes(v)))extras.push((1<<i)|(1<<j));

const pairs=[];for(const a of extras)for(const b of extras)if(a<b&&distance([...all,a,b],65535)>=5)pairs.push([a,b]);
const perms=[];function pm(x){if(x.length===4){perms.push(x);return;}for(let i=0;i<4;i++)if(!x.includes(i))pm([...x,i]);}pm([]);
const image=(m,p)=>E.reduce((s,[a,b],i)=>(m>>i&1)?s|1<<E.findIndex(([c,d])=>Math.min(p[a],p[b])===c&&Math.max(p[a],p[b])===d):s,0);
const orb=new Map();
for(const [a,b] of pairs){const q=perms.map(p=>[image(a,p),image(b,p)].sort((x,y)=>x-y));q.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);const k=q[0].join();if(!orb.has(k))orb.set(k,[]);orb.get(k).push([a,b]);}
function staged(q,K,blocks){
 const C=Array.from({length:64},(_,x)=>word(q,x)),memo=new Map(),P=new Uint8Array(65536);for(let i=1;i<65536;i++)P[i]=P[i>>1]+(i&1);
 function F(K,A,j){
  let Z=A;for(const c of C)Z=Math.min(Z,A^(c&K));A=Z;
  const key=K*65536+A,hit=memo.get(key);if(hit!==undefined)return hit;
  const L=[];for(let x=0;x<64;x++){const r=2-P[(C[x]^A)&K];if(r>=0)L.push([x,r]);}
  if(L.length<=1)return true;if(j===blocks.length)return false;
  const U=65535^K,n=blocks[j],T=[];for(let H=U;;H=(H-1)&U){if(P[H]===n)T.push(H);if(!H)break;}
  for(const H of T){let ok=true;
   if(j===blocks.length-1){
    for(let i=0;i<L.length&&ok;i++)for(let z=0;z<i;z++)if(P[C[L[i][0]^L[z][0]]&H]<=L[i][1]+L[z][1]){ok=false;break;}
   }else for(let B=H;;B=(B-1)&H){if(!F(K|H,A|B,j+1)){ok=false;break;}if(!B)break;}
   if(ok){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 const seen=new Set();
 for(let A=K;;A=(A-1)&K){
  let z=A;for(const c of C)z=Math.min(z,A^(c&K));
  if(!seen.has(z)){seen.add(z);if(!F(K,z,0))return false;}
  if(!A)break;
 }
 return true;
}function twoPhase(q,depth){
 const C=Array.from({length:64},(_,x)=>word(q,x)),P=new Uint8Array(65536);for(let i=1;i<65536;i++)P[i]=P[i>>1]+(i&1);
 const by=Array.from({length:17},()=>[]);for(let H=0;H<65536;H++)by[P[H]].push(H);
 const out=[];for(let k=1;k<depth;k++){
  let yes=-1, tested=0;
  for(const K of by[k]){tested++;
   const U=65535^K,n=depth-k,B=new Int32Array(16);let piv=0;
   for(let i=0;i<6;i++){let x=C[1<<i]&K;while(x){const b=31-Math.clz32(x);if(!B[b]){B[b]=x;piv|=1<<b;break;}x^=B[b];}}
   const R=K^piv,opts=[];
   for(let H=U;;H=(H-1)&U){if(P[H]===n)opts.push(H);if(!H)break;}
   let win=true;
   for(let A=R;;A=(A-1)&R){
    const L=[],V=[],Z=[];for(let x=0;x<64;x++){const t=2-P[(A^C[x])&K];if(t>=0)L.push([x,t]);}
    if(L.length<=1){if(!A)break;continue;}
    let stop=false;
    for(let i=0;i<L.length&&!stop;i++)for(let j=0;j<i;j++){
     const w=C[L[i][0]^L[j][0]]&U,s=L[i][1]+L[j][1];
     if(Math.min(n,P[w])<=s){stop=true;break;}V.push(w);Z.push(s);}
    if(stop){win=false;break;}
    let ok=false;for(const H of opts){let i=0;for(;i<V.length;i++)if(P[V[i]&H]<=Z[i])break;if(i===V.length){ok=true;break;}}
    if(!ok){win=false;break;}if(!A)break;
   }
   if(win){yes=K;break;}
  }
  out.push([k,yes,tested]);
 }return out;
}
const expected=new Map([["3,5",[12,238]],["3,9",[12,63]],["3,20",[24,3969]]]);
if(pairs.length!==48||orb.size!==3||64*(1+12+66)<=4096)throw Error('orbits or sphere');
for(const [k,V] of orb){
 const [size,prefix]=expected.get(k),q=[...all,...k.split(",").map(Number)];
 if(V.length!==size||!staged(q,7967,[1,2]))throw Error('13 read three-batch strategy '+k);
 if(twoPhase(q,13).some(([,K])=>K>=0))throw Error('13 read two-batch bank '+k);
 const T=twoPhase(q,14),first=T.find(([,K])=>K>=0);
 if(!first||first[0]!==6||first[1]!==prefix)throw Error('14 read two-batch bank '+k);
}

```
