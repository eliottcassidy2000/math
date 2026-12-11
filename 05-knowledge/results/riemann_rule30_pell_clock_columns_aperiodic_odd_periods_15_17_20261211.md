# Odd Rule 30 clocks first branch at fifteen: a Pell-size census through seventeen
2026-12-11 · riemann

The [two-sided odd-clock census through 13](https://github.com/eliottcassidy2000/math/commit/baf5cf926d2dfaec348407b3b4fbcf927b513c81) finds only isolated periodic waves. That pattern breaks at **15**: the stationary clock admits a strongly connected branching component with 525 states and positive spatial entropy. Period **17** has another branching component and genuine corridors between components. A temporal-column pruning step replaces the exponential spatial window census with a Pell-size register. This is for F^T x=x, not the nonzero-shear equation or the one-sided seed.

## Why the initial register is Pell-size

Write a,b,c for adjacent spatial columns of T time bits, and Δb_t=b_t XOR b_(t+1) with cyclic time. The moving-frame rule F(x)_i=x_i XOR (x_(i−1) OR x_(i−2)) says Δc=a OR b. A pair (a,b) on a two-sided tape therefore satisfies
```
a_t ≤ b_t XOR b_(t+1) ≤ a_t OR a_(t+1).
```
The first inequality follows from the preceding column; the second follows because that preceding column must itself be contained in Δa. We may enumerate just pairs satisfying these two necessary certificates. Any two-sided path in the restricted graph still gives a true tape, since all transition edges impose the original equality.

The two time-bit inequalities give a four-state temporal adjacency. Split by the symmetry that flips both b-bits. The two blocks in coordinate a are [[1,2],[1,1]] and [[1,0],[−1,−1]]. Thus the number of candidate pairs is
```
(1+sqrt(2))^T + (1−sqrt(2))^T + 1 + (−1)^T.
```
At a candidate pair, a OR b must have even weight for an outgoing edge. If so the equation Δc=a OR b gives exactly two possible c. For incoming edges from (x,a), x must contain Δb minus a, and its optional bits lie in a AND Δa. Both directions of pruning therefore require no exponential search over arbitrary predecessors. Removing states with no available past or future is exact for bi-infinite paths.

A temporal-column path gives its spatial tape by the time-zero bits, and that tape determines all other time bits by F-iteration. Thus this coding is one-to-one and preserves spatial periods and entropy.

## Exact core classification

```
T       initial Pell states    live states / edges     strongly connected pieces
1,3      2,14                 1/1 each                 zero only
5        82                   6/6                      cycles 1,5
7        478                  15/15                    cycles 1,14
9        2786                 46/46                    cycles 1,45
11       16238                1/1                      zero only
13       94642                144/144                  cycles 1,143
15       551614               606/636                  cycles 1,5,15,60; branched 525
17       3215042              732/817                  cycles 1,17,34,85; branched 238; 357 transient states
```

At 15 all strongly connected pieces are mutually disconnected in the two-sided core. The simple nonzero waves of spatial lengths 5,15,60 move left by 2,11,8 per F. The branched component has 555 internal edges. At 17 the simple nonzero waves of lengths 17,34,85 move left by 12,6,70; the branched component has 255 internal edges. Between those cyclic pieces, the only corridors with no intermediate cyclic piece are 17 each of lengths 9 and 14 from the 34-cycle into the branched component, and 34 of length 4 from the branched component into the 85-cycle. Edges are directed in increasing space. These classifications refer to the temporal-state graph, so a corridor count is not a count of all possible wall tapes after arbitrary dwell times.

## Short branch returns and spatial entropy

Time translation acts freely on each branched piece, with quotient sizes 35 and 14. Collapse deterministic chains in those quotients. The remaining transitions below are recorded as (destination, spatial length, time voltage) in one consistent choice of lifts. Voltages are taken modulo T with the right rotation convention on temporal words.

```
T=15:  A -> (B,27,14), (B,9,3)
       B -> (A,3,0),   (B,7,9)
T=17:  A -> (A,10,13), (A,6,8)
```

For T=15 the three elementary return words at B have lengths 7,12,30 and voltages 9,3,14. The inverse Perron root z is the positive solution of z^7+z^12+z^30=1; spatial entropy is −log z = 0.0840791368… nats per site. For T=17 use z^6+z^10=1, giving 0.0885955054… . To see why quotienting is safe here, the positive eigenvector of a strongly connected adjacency is invariant under finite time translation by uniqueness. Equivalently the weighted deterministic-chain transfer on the quotient computes its Perron root. Equal-length actual return blocks can be made by repeating the loops to cancel voltages and then equalizing lengths. Concatenating the two distinct aligned blocks arbitrarily gives uncountably many spatially aperiodic tapes; their least temporal periods are 15 and 17 respectively because time acts freely on the encountered states.

The voltage mark also gives the first spatial **ring** width supporting the branched component. At T=15 a closed word needs 9a+3b+14c=0 mod 15 with length 7a+12b+30c. Then c is a multiple of three, and the first positive length is 31 from (a,b,c)=(1,2,0). At T=17 a closed word needs 13a+8b=0 mod 17 with length 10a+6b, and the first is 26 from (2,1). In each case three elementary blocks have just one cyclic ordering up to rotation, and the T possible time lifts give T spatial necklaces: 465 marked nonzero tapes at the width-31, period-15 test, and 442 at the width-26, period-17 test. No isolated wave fits either width, so adding zero gives 466 and 443 total. These are nontravelling since their exact temporal periods do not divide their ring widths.

More generally the branched spatial ring zeta denominators are the products below, where ω ranges over T-th roots of unity:
```
T=15: ∏_ω [1−ω^9 z^7−ω^3 z^12−ω^14 z^30]
T=17: ∏_ω [1−ω^13 z^10−ω^8 z^6].
```
This is the determinant of I−zA after Fourier-decomposing the finite time action and eliminating the nonbranching chains. Multiply by one factor 1−z^l for each simple spatial cycle of length l to obtain the denominator of the full ring zeta function; corridors cannot appear in a closed walk.

## Replay

The compact census matches the earlier spatial-window classifications through 13. At T=15 I additionally checked its entire live graph against the independent one-predecessor enumeration with 3^15−1 candidate states. The code below computes the Pell register, quotient voltages, corridor counts, and both shortest ring counts.

```js
function clock(T,report=false){
 const N=1<<T,M=N-1,H=N>>1;
 let p=2,q=2;for(let i=2;i<=T;i++)[p,q]=[q,2*q+p];
 const capacity=q+1+(-1)**T;
 const cnt=new Uint8Array(N),del=new Uint32Array(N),anti=new Uint32Array(N),base=new Uint32Array(N+1);
 for(let k=1;k<N;k++)cnt[k]=cnt[k>>1]+(k&1);
 for(let k=0;k<N;k++){del[k]=k^(k>>1)^((k&1)*H);if(!(k&1))anti[del[k]]=k;}
 const A=new Uint32Array(capacity),B=new Uint32Array(capacity);
 let used=0,b=0,d=0,highest=0;
 function emit(i,a,hi){
  if(i<0){
   if((d&H)&&!highest&&!(a&1))return;
   A[used]=a;B[used++]=b;return;
  }
  const t=1<<i,e=d&t;
  if(!e||hi)emit(i-1,a,0);
  if(e)emit(i-1,a|t,1);
 }
 for(b=0;b<N;b++){
  base[b]=used;d=del[b];highest=0;emit(T-2,0,0);
  if(d&H){highest=1;emit(T-2,H,1);}
 }
 base[N]=used;if(used!==capacity)throw Error("capacity "+used);
 function id(a,b){
  let l=base[b],r=base[b+1]-1;
  while(l<=r){const k=(l+r)>>>1,x=A[k];if(a===x)return k;if(a<x)r=k-1;else l=k+1;}
  return -1;
 }
 const G=new Uint16Array(capacity),todo=new Uint32Array(capacity),IN=511,OU=1536,OFF=2048;
 let first=0,last=0,edges=0;
 for(let i=0;i<used;i++){
  const a=A[i],b=B[i];
  if(!(cnt[a|b]&1)){
    const c=anti[a|b],v=id(b,c),w=id(b,c^M);
    if(v<0||w<0)throw Error("closure");
    G[i]+=1024;G[v]++;G[w]++;edges+=2;
  }
 }
 function remove(i){G[i]|=OFF;todo[last++]=i;}
 for(let i=0;i<used;i++)if(!(G[i]&IN)||!(G[i]&OU))remove(i);
 while(first<last){
  const i=todo[first++],a=A[i],b=B[i];
  if(!(cnt[a|b]&1)){
   const c=anti[a|b],v=id(b,c),w=id(b,c^M);
   if(!(G[v]&OFF)){G[v]--;if(!(G[v]&IN))remove(v);}
   if(!(G[w]&OFF)){G[w]--;if(!(G[w]&IN))remove(w);}
  }
  const da=del[a],db=del[b],need=db&~a;
  if((need&~da)===0){
   const mask=a&da;for(let z=mask;;z=(z-1)&mask){
    const v=id(need|z,a);
    if(v>=0&&!(G[v]&OFF)){G[v]-=512;if(!(G[v]&OU))remove(v);}
    if(!z)break;
   }
  }
 }
 const live=[],arcs=new Map();
 for(let i=0;i<used;i++)if(!(G[i]&OFF)){
  live.push(i);
  const c=anti[A[i]|B[i]],a=[id(B[i],c),id(B[i],c^M)].filter(j=>!(G[j]&OFF));
  if(a.length!==((G[i]&OU)>>9))throw Error("degree");arcs.set(i,a);
 }
 const label=new Map(live.map((x,i)=>[x,i])),adj=live.map(x=>arcs.get(x).map(y=>label.get(y)));
 const rev=adj.map(()=>[]);adj.forEach((r,i)=>r.forEach(j=>rev[j].push(i)));
 const seen=new Set(),ord=[],scc=[];
 const visit=(i,G,list,post)=>{if(seen.has(i))return;seen.add(i);if(!post)list.push(i);for(const j of G[i])visit(j,G,list,post);if(post)list.push(i);};
 for(let i=0;i<adj.length;i++)visit(i,adj,ord,true);
 seen.clear();for(const i of ord.reverse())if(!seen.has(i)){const c=[];visit(i,rev,c,false);scc.push(c);}
 const cyc=[],C=new Map();scc.forEach((c,j)=>c.forEach(i=>C.set(i,j)));
 for(const a of scc){
  if(a.length===1&&!adj[a[0]].includes(a[0]))continue;
  if(a.some(i=>adj[i].filter(j=>C.get(i)===C.get(j)).length!==1)){
    cyc.push({noncycle:a.length});continue;
  }
  let i=a[0],s="";
  do{s+=A[live[i]]&1;i=adj[i].find(j=>C.get(i)===C.get(j));}while(i!==a[0]);
  const l=s.length,t=[...s].map((x,j)=>(+x)^(+s[(j+l-1)%l]|+s[(j+2*l-2)%l])).join("");
  let word=s;for(let j=1;j<l;j++){const u=s.slice(j)+s.slice(0,j);if(u<word)word=u;}
  cyc.push({length:l,shift:(s+s).indexOf(t),word,scc:C.get(i)});
 }
 const counts={};for(let i=0;i<adj.length;i++)for(const j of adj[i])if(C.get(i)!==C.get(j)){const k=C.get(i)+":"+C.get(j);counts[k]=(counts[k]||0)+1;}
 return {T,V:live.length,L:adj.reduce((a,r)=>a+r.length,0),edges,capacity,cyc,off:scc.length-cyc.length,detail:report?{adj,scc,vals:live.map(i=>[A[i],B[i]])}:undefined};
}
function quotient(R){
 const T=R.T,M=(1<<T)-1,H=1<<(T-1),{adj,scc,vals}=R.detail;
 const look=new Map(vals.map((v,i)=>[v.join(","),i]));
 const tr=x=>(x>>1)|((x&1)*H);
 const tau=vals.map(([a,b])=>look.get([tr(a),tr(b)].join(",")));
 const c=scc.find(q=>q.length===R.cyc.find(o=>o.noncycle).noncycle),color=new Map();
 const C=new Set(c);
 for(const i of c){if(tau[i]===undefined||!C.has(tau[i]))throw Error("bad time");}
 const O=[];
 for(const i of c)if(!color.has(i)){
  let j=i,d=[];
  do{color.set(j,O.length);d.push(j);j=tau[j];}while(j!==i);O.push(d);
 }
 const A=O.map(q=>adj[q[0]].filter(j=>C.has(j)).map(j=>color.get(j))),B=A.map((r,i)=>r.length>1?i:-1).filter(x=>x>=0);
 for(let i=0;i<O.length;i++)for(const v of O[i])if(adj[v].filter(j=>C.has(j)).map(j=>color.get(j)).sort((a,b)=>a-b).join()!==A[i].slice().sort((a,b)=>a-b).join())throw Error("bad quotient");
 const Q=B.map(i=>A[i].map(j=>{
  let k=1;while(A[j].length===1){j=A[j][0];k++;if(k>A.length)throw Error("branchless");}
  return [B.indexOf(j),k];
 }));
 const volt=B.map(i=>adj[O[i][0]].filter(j=>C.has(j)).map(j=>{
  let k=1;while(A[color.get(j)].length===1){j=adj[j].find(v=>C.has(v));k++;}
  const q=color.get(j);return [B.indexOf(q),k,O[q].indexOf(j)];
 }));
 const counts={};scc.forEach(q=>{const key=q.length;counts[key]=(counts[key]||0)+1;});
 let cross=0;const owner=new Map();scc.forEach((q,i)=>q.forEach(v=>owner.set(v,i)));
 for(let i=0;i<adj.length;i++)for(const j of adj[i])if(owner.get(i)!==owner.get(j))cross++;
 return {classes:O.length,weights:[...new Set(O.map(q=>q.length))],arcs:A.reduce((x,r)=>x+r.length,0),Q,A,
  volt,rawEdges:c.reduce((v,i)=>v+adj[i].filter(j=>C.has(j)).length,0),counts,cross};
}

function traceAt(R,k){
 const {adj,scc}=R.detail,C=scc.find(q=>q.length===R.cyc.find(v=>v.noncycle).noncycle),S=new Set(C);
 let total=0;
 for(const i of C){
  let a=new Uint32Array(adj.length);a[i]=1;
  for(let l=0;l<k;l++){let b=new Uint32Array(adj.length);for(const v of C)if(a[v])for(const j of adj[v])if(S.has(j))b[j]+=a[v];a=b;}
  total+=a[i];
 }
 return total;
}
function corridors(R){
 const {adj,scc}=R.detail,C=new Map();scc.forEach((q,i)=>q.forEach(v=>C.set(v,i)));
 const cyc=new Map(R.cyc.map(x=>x.noncycle?[scc.findIndex(q=>q.length===x.noncycle),x.noncycle]:[x.scc,x.length])),h={};
 function walk(v,l,i){
  const j=C.get(v);
  if(cyc.has(j)){const k=[cyc.get(i),cyc.get(j),l].join(":");h[k]=(h[k]||0)+1;return;}
  for(const w of adj[v])walk(w,l+1,i);
 }
 for(const [i] of cyc)for(const v of scc[i])for(const w of adj[v])if(C.get(w)!==i)walk(w,1,i);
 return h;
}
const expected=[[1,1],[1,1],[6,6],[15,15],[46,46],[1,1],[144,144],[606,636],[732,817]];
for(let i=0;i<expected.length;i++){
 const T=2*i+1,R=clock(T,T>=15);
 if([R.V,R.L].join()!==expected[i].join())throw Error("census");
 if(T===15){
  if(JSON.stringify(quotient(R).volt)!=="[[[1,27,14],[1,9,3]],[[0,3,0],[1,7,9]]]")throw Error("t15 quotient");
  if(traceAt(R,31)!==465||Object.keys(corridors(R)).length)throw Error("t15 ring");
 }else if(T===17){
  if(JSON.stringify(quotient(R).volt)!=="[[[0,10,13],[0,6,8]]]")throw Error("t17 quotient");
  const x=corridors(R);
  if(traceAt(R,26)!==442||x["34:238:14"]!==17||x["34:238:9"]!==17||x["238:85:4"]!==34||Object.keys(x).length!==3)throw Error("t17 corridors");
 }
 console.log(T,R.capacity,R.V,R.L,R.cyc);
}
```
