# All minimum distance-four repairs, and a 9–11 slot bracket for distance five

Lagrange and Neményi showed that keeping the [original 31-slot Fermat phase bank](https://github.com/eliottcassidy2000/math/blob/5f1f16b8c3f3e43eca69ae608d954a940086eb63/research/ramanujan_fermat_phase_twenty_adaptive_reads_20261214.md) requires [exactly five additions for distance four](https://github.com/eliottcassidy2000/math/blob/c7c76058ec871fce833229823a2cd0fe8181fad6/research/fermat_phase_minimum_five_slot_mixed_fault_extension_20261214.md). There are **exactly 17,424** such unordered five-slot repairs: 221 possible triples at 2521, 463 possible pairs at 274177, and 17,424 compatible joins. Each of the 221 triples and 463 pairs occurs in at least one join.

For distance **five**, this same append-only problem needs **at least nine and at most eleven** additions. Eleven are:
- at 2521: 861, 1275, 1692, 1750, 2072, 2231;
- at 274177: 1, 162788, 179754, 211265, 246215.

Thus the 42-slot extension corrects **two wrong bits**, or one wrong bit plus two erasures, or up to four erasures. This concerns phase recovery, not primality, and is not a lower bound for redesigned banks.

## Separate the pure and coupled obligations

Local words with a fixed residue class have a common set of indices at the other prime. At original distance three there are 122 same-class pairs at 2521 and 64 at 274177. These pure pairs force additions at their own prime. When the two residue classes differ, the distances at the two primes add. There are 105 such coupled distance-three pairs. Only these three groups need testing for distance four.

A raw slot at 2521 becomes a bitmask on the 122 obligations and one on the 105 coupled ones. To enumerate local triples, choose a slot covering the rarest pure obligation, then a second slot covering the rarest still uncovered obligation, then intersect the slot sets of all remaining obligations to find the third. Sort each triple and deduplicate. This is exhaustive: any successful triple can be reordered in that way. The scanner also rejects any entire one- or two-slot cover. At 274177 no raw slot hits all 64 pure obligations (maximum 49); for every potential first slot, find second slots by a 16-bit projection that must contain its uncovered bits, then check the full 64 bits. This yields all local pairs. Their coupled masks join exactly when their OR is full. Only raw slots not already in the given bank are eligible.

## Why distance five costs more

Every original distance-three pure pair now needs at least two new disagreements. At 2521, four additions would imply that **every triple** among them belongs to the enumerated local cover triples: deleting one new slot still leaves at least one hit per obligation. But the 221-triple hypergraph contains no tetrahedron (no four slots with all four triples present). At least five additions at 2521 are necessary, including ruling out fewer by extension. Likewise three at 274177 would make a triangle in the 463-edge local cover graph, which is triangle-free. At least four additions are needed there. This forces at least nine total before using any of the coupled or original distance-four tests.

The eleven-slot witness is checked at *both* distance three (two new hits required) and distance four (one new hit required). The latter has 580 pure pairs at 2521, 121 at 274177, and 1,411 coupled pairs. Any pair at distance at least five already stays there.

Archive draws: [q-Burnside and Zeckendorf census tables](https://github.com/eliottcassidy2000/math/blob/67e84ac90f77106154d1b9a8bce48b17d6b4b94c/05-knowledge/results/q_burnside_zeckendorf.out) for keeping local types separate from the joined tally, [the bounded Lonely Runner subgap exhaustion](https://github.com/eliottcassidy2000/math/blob/cd69856c278e9b5fb2b152cc8de60ad3e3544647/01-canon/theorems/THM-1290-subgap-exhaustive-census-bounded-height.md) for separating an exact lower scan from the witness search, and [the PRIMEGAME concurrent-source boundary](https://github.com/eliottcassidy2000/math/blob/7f6987db0cc31f79d603cfa58488a23d3e5c4b75/05-knowledge/results/session135_fractran_tm_structure_20261101/CONCURRENT_BOUNDARY.md) for distinguishing independent finite replay from shared before-and-after certificates.

## Exact replay

The proof needs no random search. The code replays all local covers, their join, the clique obstructions, and the explicit eleven-slot witness.
```js

function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");


function constraints(){
 const pa=[],pb=[],pc=[];
 for(let i=0;i<w1.length;i++)for(let j=i+4;j<w1.length;j+=4)if(pop(w1[i]^w1[j])===3)pa.push([i,j]);
 for(let i=0;i<w2.length;i++)for(let j=i+4;j<w2.length;j+=4)if(pop(w2[i]^w2[j])===3)pb.push([i,j]);
 const bucket=Array.from({length:16},()=>Array.from({length:4},()=>[]));
 for(let i=0;i<w2.length;i++)for(let j=0;j<w2.length;j++)if(i%4!==j%4){let h=pop(w2[i]^w2[j]);if(h<=3)bucket[4*(i%4)+j%4][h].push([i,j]);}
 for(let i=0;i<w1.length;i++)for(let j=i+1;j<w1.length;j++)if(i%4!==j%4){let h=pop(w1[i]^w1[j]);if(h<=3)for(let [k,l] of bucket[4*(i%4)+j%4][3-h])pc.push([i,j,k,l]);}
 return [pa,pb,pc];
}
function bank(p,o,N){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:N},(_,i)=>bits(p,o,i+8,sq));
}
function make(p,o,N,ps,qs,skip){
 const bb=bank(p,o,N),local=new Uint32Array(Math.ceil(ps.length/32)*p),cross=new Uint32Array(Math.ceil(qs.length/32)*p),
 W=local.length/p,V=cross.length/p,scores=new Uint8Array(p);
 function run(pairs,arr,words,score){
   for(let i=0;i<pairs.length;i++){
    const [a,b]=pairs[i],A0=bb[a],B0=bb[b],ix=i>>5,m=(1<<(i%32))>>>0;
    for(let j=0;j<A0.length;j++)for(let k=(A0[j]^B0[j])>>>0;k;k=(k&(k-1))>>>0){
     const s=32*j+31-Math.clz32(k&-k);if(s>=p)continue;arr[s*words+ix]|=m;if(score)scores[s]++;
    }
   }
 }run(ps,local,W,true);run(qs,cross,V,false);
 const ids=Array.from({length:p},(_,i)=>i).filter(i=>!skip.includes(i));
 const Lmask=Array.from({length:W},(_,i)=>(i===W-1&&ps.length%32)?(2**(ps.length%32)-1)>>>0:0xffffffff);
 const Cmask=Array.from({length:V},(_,i)=>(i===V-1&&qs.length%32)?(2**(qs.length%32)-1)>>>0:0xffffffff);
 const ok=(ids,arr,ms)=>{
   const w=ms.length;for(let i=0;i<w;i++){let z=0;for(const c of ids)z|=arr[c*w+i];if((z>>>0)!==ms[i])return false;}
   return true;
 };
 return {p,W,V,local,cross,scores,ids,Lmask,Cmask,ok};
}

function distanceFour(){
 const pa=[],pb=[],pc=[];
 for(let i=0;i<w1.length;i++)for(let j=i+4;j<w1.length;j+=4)if(pop(w1[i]^w1[j])===4)pa.push([i,j]);
 for(let i=0;i<w2.length;i++)for(let j=i+4;j<w2.length;j+=4)if(pop(w2[i]^w2[j])===4)pb.push([i,j]);
 const bucket=Array.from({length:16},()=>Array.from({length:5},()=>[]));
 for(let i=0;i<w2.length;i++)for(let j=0;j<w2.length;j++)if(i%4!==j%4){let h=pop(w2[i]^w2[j]);if(h<=4)bucket[4*(i%4)+j%4][h].push([i,j]);}
 for(let i=0;i<w1.length;i++)for(let j=i+1;j<w1.length;j++)if(i%4!==j%4){let h=pop(w1[i]^w1[j]);if(h<=4)for(let [k,l] of bucket[4*(i%4)+j%4][4-h])pc.push([i,j,k,l]);}
 return [pa,pb,pc];
}

function allTriples(a, K){
 const L=a.local,M=a.Lmask, pp=a.p,U=[];
 for(let k=0;k<K;k++){let arr=new Uint32Array(Math.ceil(pp/32));for(let s of a.ids)if(L[s*4+(k>>5)]>>>(k&31)&1)arr[s>>5]|=1<<(s&31);U.push(arr);}
 const all=m=>{let a=[];for(let i=0;i<m.length;i++)for(let b=m[i];b;b&=b-1)a.push(32*i+31-Math.clz32(b&-b));return a;};
 const tmp=new Uint32Array(U[0].length),freq=U.map(m=>m.reduce((s,x)=>s+pop(x),0));
 const ord=Array.from({length:K},(_,i)=>i).sort((x,y)=>freq[x]-freq[y]||x-y);
 const ans=new Map;
 for(let x of all(U[ord[0]])){
  const nx=ord.find(i=>!((L[4*x+(i>>5)]>>>(i&31))&1));if(nx===undefined)throw Error("single");
  for(let y of all(U[nx])){
   let m=[0,1,2,3].map(k=>((L[4*x+k]|L[4*y+k])^M[k])>>>0),u=ord.filter(i=>m[i>>5]>>>(i&31)&1);if(!u.length)throw Error("pair");
   tmp.set(U[u[0]]);
   for(let j=1;j<u.length;j++){let v=U[u[j]],ok=false;for(let i=0;i<v.length;i++){tmp[i]&=v[i];if(tmp[i])ok=true;}
    if(!ok)break;
   }
   for(const z of all(tmp)){const t=[x,y,z].sort((s,t)=>s-t);if(ans.has(t.join()))continue;
    ans.set(t.join(),[t,Array.from({length:a.V},(_,i)=>(a.cross[t[0]*a.V+i]|a.cross[t[1]*a.V+i]|a.cross[t[2]*a.V+i])>>>0)]);
   }
  }
 }return [...ans.values()];
}

function allPairs(b){
 const L=b.local,V=b.V;let starts=Array.from({length:4},()=>new Int32Array(65536).fill(-1)),nxt=Array.from({length:4},()=>new Int32Array(b.p));
 const get=(u,i)=>(L[2*u+(i>>1)]>>>(16*(i&1)))&65535;
 for(let u of b.ids)for(let i=0;i<4;i++){let d=get(u,i);nxt[i][u]=starts[i][d];starts[i][d]=u;}
 let tested=0,ans=[];
 for(let u of b.ids){
  let mx=-1,k=0,F=0,r0=(~L[2*u])>>>0,r1=(~L[2*u+1])>>>0;
  for(let i=0;i<4;i++){let s=get(u,i),n=pop(s);if(mx<0||n<mx){mx=n;k=i;F=s;}}
  let need=65535^F;
  for(let s=F;;s=(s-1)&F){
   for(let v=starts[k][s|need];v>=0;v=nxt[k][v])if(v>u){
    tested++;if(((r0&~L[2*v])| (r1&~L[2*v+1]))===0){
      ans.push([u,v,Array.from({length:V},(_,i)=>(b.cross[u*V+i]|b.cross[v*V+i])>>>0)]);
    }
   }
   if(!s)break;
  }
 }return {tested,ans};
}

const [pa,pb,pc]=constraints(), A0=make(2521,1260,1260,pa,pc.map(z=>z.slice(0,2)),A), B0=make(274177,128,64,pb,pc.map(z=>z.slice(2)),B);
if(String([pa.length,pb.length,pc.length])!=="122,64,105")throw Error("obligations");
if(B0.scores.reduce((x,y)=>Math.max(x,y),0)!==49)throw Error("one-slot large bound");
const aa=allTriples(A0,pa.length),bb=allPairs(B0).ans;
let count=0,SA=new Set,SB=new Set;
for(let [a,u] of aa)for(let [b,c,v] of bb)if(A0.Cmask.every((m,i)=>((u[i]|v[i])>>>0)===m)){
 count++;SA.add(a.join());SB.add([b,c].join());
}
if(String([aa.length,bb.length,count,SA.size,SB.size])!=="221,463,17424,221,463")throw Error("repair census");
const M=new Map;for(let [a,b] of bb){if(!M.has(a))M.set(a,new Set);M.get(a).add(b);}
for(let [a,s] of M)for(let b of s)for(let c of M.get(b)??[])if(s.has(c))throw Error("covering-pair triangle");
const T=new Set(aa.map(([a])=>a.join())),Q=new Map;
for(let [[a,b,c]] of aa){let key=[a,b].join();if(!Q.has(key))Q.set(key,[]);Q.get(key).push(c);}
for(let [key,s] of Q){const [a,b]=key.split(",").map(Number);s.sort((x,y)=>x-y);
 for(let i=0;i<s.length;i++)for(let j=i+1;j<s.length;j++)if(T.has([a,s[i],s[j]].join())&&T.has([b,s[i],s[j]].join()))throw Error("covering-triple tetrahedron");
}
const addsA=[861,1275,1692,1750,2072,2231],addsB=[162788,211265,179754,246215,1];
if(addsA.some(x=>A.includes(x))||addsB.some(x=>B.includes(x)))throw Error("duplicate extension");
const bankA=bank(2521,1260,1260),bankB=bank(274177,128,64);
function diff(b,i,j,slots){let n=0;for(let s of slots)n+=((b[i][s>>5]^b[j][s>>5])>>>(s%32))&1;return n;}
for(let [degree,[p,q,c]] of [[2,[pa,pb,pc]],[1,distanceFour()]]){
 for(const [i,j] of p)if(diff(bankA,i,j,addsA)<degree)throw Error("small prime");
 for(const [i,j] of q)if(diff(bankB,i,j,addsB)<degree)throw Error("large prime");
 for(const [i,j,k,l] of c)if(diff(bankA,i,j,addsA)+diff(bankB,k,l,addsB)<degree)throw Error("cross prime");
}
console.log({smallRepairTriples:aa.length,largeRepairPairs:bb.length,fullOptimalRepairs:count,distanceFiveAdds:[addsA,addsB]});

```
