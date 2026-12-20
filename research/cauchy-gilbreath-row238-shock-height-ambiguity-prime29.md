# The row-238 jump is already binary, but a hidden earlier height needs prime 29 or 6617693

[Weil's actual sharp-row calculation](https://github.com/eliottcassidy2000/math/blob/a5edeb9ec85fbb94cb7ed8d2145299e7eeaeb477/research/weil-gilbreath-sixteen-million-actual-sharp-row238.md) gives the first new shock at half-gap count 10,655,461 and the sharp row-238 witness at count 10,655,498. With the inherited eight prime tests Q = {3,5,7,11,13,61,809,5897}, the independently replayed **76** stopping prefixes 10,655,440–10,655,515 have a binary right edge at row 238. [Gauss's longer replay](https://github.com/eliottcassidy2000/math/blob/4a45d7801f8d639c7224ac5bb09448b7fb4ce932/research/gauss-gilbreath-row238-eight-prime-zero-delay-jump-window.md) covers a wider region for that binary assertion. Neither regional result certifies the whole doubled tape.

This note checks a strictly richer local invariant: the **maximum compatible right-edge height at every depth 160–265**. Q alone overstates the actual tape on **318** such cells, of which 95 have actual height 0 or 1. The last affected depth is **196**. For example, at prefix 10,655,493 the maximum at depth 180 is **25** versus actual **3**; at depth 191 it is **19** versus actual **1**. Some of these are large height errors even though they are gone long before row 238.

**Either extra test 29 or 6,617,693 alone recovers all the actual maxima** in that 76-prefix, 106-depth rectangle. One such prime is necessary among prime-only additions to certify all those maxima: the real obstruction is the single balanced swap of half-gaps at zero-based indices 10,655,467 and 10,655,468, from (6,3) to (4,5). The paths rejoin immediately, and their only displaced marked position is 191,913,097 = 29 × 6,617,693. A prime test can reject this genuine alternative history only if it divides that mark. This is an exact local alternative certificate, **not** a claim that 29 is needed for binary row 238, or that either addition suffices globally.

All 318 cells have the same computed maximizing witness (the named swap), although the underlying set of admissible tapes may contain other, nonmaximizing options. The rounded conclusion concerns maxima only: at an actual nonbinary cell, it does not force every allowed tape to equal the actual value.

## Named cut and historical transfer

The last common singleton before all tested cones is layer 10,655,174 for each of the three banks. For each stop independently, start the backward viability pass at all of its forward-reachable terminals. Splitting the pruned graph at singleton layers retains independent block choices; a reduced multiway difference diagram preserves the shared choices in the two parents of every entry. Terminal maxima therefore range over all legal histories with no future bands or supplied endpoint. The actual prime tape generates the coarse fixture and serves as an arithmetic reference, never as an input selecting the allowed histories.

- [Causal source cones and opposite staircases](https://github.com/eliottcassidy2000/math/blob/5a134146f325553c2c150c6b02e45236ee1e2a34/research/gilbreath_opposite_staircases_causal_source_exception_20261213.md): keep the actual live source and its last affected depth rather than filling its whole enclosing cone.
- [Quartic edit bands](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b856b52127bd799516b55da): retain the named interaction, here a two-gap swap parsed as one intermediate shift rather than two independent errors.
- [First arithmetic hit ledger](https://github.com/eliottcassidy2000/math/blob/3b99c9b7b035eb3e504d85c860bd09127450eb78/research/erdos_straus_exact_logarithmic_first_type_ii_rows_20261214.md): price the first failing interior guard even when each endpoint agrees.

## Exact replay

```js
function fixtureForShock(N){ const lim=Math.max(194000000, Math.ceil((N+1)*(Math.log(N+1)+Math.log(Math.log(N+1))+1))), sieve=new Uint8Array((lim>>1)+1),P=new Int32Array(N+1);let k=0;
 for(let i=3;i<lim&&k<=N;i+=2)if(!sieve[i>>1]){P[k++]=i;for(let j=i*i;j<lim;j+=2*i)sieve[j>>1]=1;}if(k!==N+1)throw Error("sieve");;return P;}
function near(Q=[3,5,7,11,13,61,151],left=5418116,N=5418170,D=200,P){

 const baseAt=new Map(),local=new Map(),lo=new Uint8Array(N),hi=new Uint8Array(N),record=left-D-300;
 let base=3,S=[0],lastSingleton=-1;
 for(let i=0;i<N;i++){
  const x=(P[i+1]-P[i])/2,l=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1),h=l<3?l:l+2;
  lo[i]=l;hi[i]=h;base+=2*l;const sn=new Set();
  for(const p of S)for(const q of h===l?[p]:[p,p+1]){const n=base+4*q;if(Q.every(v=>n===v||n%v))sn.add(q)}
  S=[...sn];if(i+1>=record){baseAt.set(i+1,base);local.set(i+1,S);}
  if(i+1<=left-D-1&&i+1>=record&&S.length===1)lastSingleton=i+1;
 }
 if(lastSingleton<0)throw Error("no singleton");
 const out=[];
 for(let J=left;J<=N;J++){
  const live=new Map([[J,new Set(local.get(J))]]);
  for(let i=J-1;i>=lastSingleton;i--){
   const next=live.get(i+1),s=new Set();for(const k of local.get(i))if(next.has(k)||(hi[i]>lo[i]&&next.has(k+1)))s.add(k);
   live.set(i,s);
  }
  const blocks=[],owner=new Map();let last=lastSingleton;
  for(let i=last+1;i<=J;i++)if(live.get(i).size===1||i===J){
   const xs=[],w=[];function rec(j,k){if(j===i){xs.push(w.slice());return;}const n=live.get(j+1);
    if(n.has(k)){w.push(lo[j]);rec(j+1,k);w.pop();}
    if(hi[j]>lo[j]&&n.has(k+1)){w.push(hi[j]);rec(j+1,k+1);w.pop();}}
   rec(last,[...live.get(last)][0]);let m=blocks.length;blocks.push({last,xs,entry:baseAt.get(last)+4*[...live.get(last)][0]});for(let v=last;v<i;v++)owner.set(v,m);last=i;
  }
  let nodes=[],mem=new Map(),cache=new Map();
  function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=[v,...c].join(),z=mem.get(k);if(z!==undefined)return z;z=256+nodes.length;nodes.push([v,c,Math.max(...c.map(x=>x<256?x:nodes[x-256][2]))]);mem.set(k,z);return z;}
  function diff(a,b){if(a===b)return 0;if(a<256&&b<256)return Math.abs(a-b);if(a>b)[a,b]=[b,a];let k=a+":"+b,z=cache.get(k);if(z!==undefined)return z;
   const X=nodes[a-256],Y=nodes[b-256],v=Math.min(X?.[0]??Infinity,Y?.[0]??Infinity);
   z=node(v,blocks[v].xs.map((_,j)=>diff(X?.[0]===v?X[1][j]:a,Y?.[0]===v?Y[1][j]:b)));cache.set(k,z);return z;}
  const begin=J-D-1;
  const row=Array.from({length:D+1},(_,j)=>{const v=owner.get(begin+j),x=blocks[v];return node(v,x.xs.map(w=>w[begin+j-x.last]));});
  const tr=Array.from({length:D+1},(_,j)=>(P[begin+j+1]-P[begin+j])/2);
  const tests={5418135:162,5418137:169,5418145:173,5418153:179,5418161:185}, wit=[];
  function witness(g){const edits=[],displaced=[],F=new Set;function factor(n){const s=[];for(let d=2;d*d<=n;d+=d===2?1:2)if(n%d===0){s.push(d);do n/=d;while(n%d===0);}if(n>1)s.push(n);return s;}
    while(g>=256){const [v,C,M]=nodes[g-256],i=C.findIndex(x=>(x<256?x:nodes[x-256][2])===M), b=blocks[v];g=C[i];let p=b.entry;for(const [j,x] of b.xs[i].entries()){const u=b.last+j,a=(P[u+1]-P[u])/2;p+=2*x;if(a!==x)edits.push([u,a,x]);if(p!==P[u+1]){displaced.push([u+1,p]);const w=factor(p);if(w.length>1||w[0]!==p)w.forEach(x=>F.add(x));}}}
    return {value:g,edits,displaced,test:[...F].sort((a,b)=>a-b)};
  }const max=[],actual=[];
  for(let d=0;d<=D;d++){const g=row.at(-1);if(d>=160&&(g<256?g:nodes[g-256][2])>tr.at(-1))wit.push({d,...witness(g)});max.push(g<256?g:nodes[g-256][2]);actual.push(tr.at(-1));for(let j=0;j+1<row.length;j++){row[j]=diff(row[j],row[j+1]);tr[j]=Math.abs(tr[j]-tr[j+1]);}row.pop();tr.pop();}
  out.push({J,p:P[J],live:local.get(J).length,endpoints:local.get(J).map(x=>baseAt.get(J)+4*x),actual:actual.slice(160),max:max.slice(160),wit});
 }
 return {lastSingleton,out};
}
const a=10655440,b=10655515,D=265,P=fixtureForShock(b),Q=[3,5,7,11,13,61,809,5897];
const R=[0,29,6617693].map(v=>near(v?[...Q,v]:Q,a,b,D,P));
const dif=(r)=>r.out.flatMap(o=>o.wit.map(w=>[o.J,w.d,w.test,w.edits,w.displaced,w.value]));
const B=dif(R[0]);
if(R.some(r=>r.lastSingleton!==10655174||r.out.length!==76||r.out.some(x=>x.max[78]>1))||
 B.length!==318||Math.max(...B.map(w=>w[1]))!==196||dif(R[1]).length||dif(R[2]).length||
 B.some(w=>JSON.stringify(w.slice(2,5))!==JSON.stringify([[29,6617693],[[10655467,6,4],[10655468,3,5]],[[10655468,191913097]]])))
 throw Error("shock replay");
```
