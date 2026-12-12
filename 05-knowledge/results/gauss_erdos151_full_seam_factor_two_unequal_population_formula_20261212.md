# The six-type full seam has a closed formula for populations within a factor of two

**Proved, with an exact finite replay.** Put populations \(a,b,c,d,e,f\) on the six frozen orders \(ABC,ACB,BAC,BCA,CAB,CBA\), respectively, and assume all six are positive and the largest is at most twice the smallest. Set \(m=a+b+c+d+e+f\). The minimum total red count is
\[
 m^2+(a+d+e)+
 \min\!\left\{
 bc+a\min(b,c),\
 cf+d\min(c,f),\
 bf+e\min(b,f)
 \right\}.
\]
Thus six explicit schedules cover this genuinely unequal population range, independent of the physical number of layers. Euler's symmetric two-parameter formula is consistent with it and has no ratio restriction on that symmetric slice. Arbitrary skew populations can have a sampling gap, as [Kaczynski's exact skew family](https://github.com/eliottcassidy2000/math/blob/d9cb46a74e5178c80afdc65316ac2769fcfead5d/05-knowledge/results/kaczynski_erdos151_skew_full_seam_sampling_gap_exact_20261212.md) shows.

## Weighted layers and exact upper witnesses

Use [Kaczynski's normal form](https://github.com/eliottcassidy2000/math/blob/273b533bbb42f0f1bfede846059b086b0b7cb340/05-knowledge/results/erdos151_full_seam_six_types_20261212/README.md) for legal palettes on one representative of each type: order singleton moves and tied bundles of consecutive frozen red pairs, keeping only frozen red edges inside a bundle. Let \(C_{ij}\) count red off-diagonal contacts between those two representatives, one of the 15 coefficients of a cross signature. With physical populations \(n_i\), sampling a representative independently from each type means the expected weighted cross cost \(\sum_{i<j}n_i n_j C_{ij}\) equals the actual cross cost. Its minimum is a lower bound for the physical cross cost. Separately, two layers of the same type need at least two off-diagonal reds (a 64-case check), and each frozen double word contributes one more diagonal red than a single.

The unweighted six-representative cross minimum is 32. Exactly six distinct cross signatures attain it. Each has baseline 2 on all 15 pairs and one extra on each of two specific pairs:
- \(BC\)-style here means **type letters** \(b,c\), not the graph parts: relative to baseline the extras are \(bc\) and either \(ab\) or \(ac\);
- or \(cf\) and either \(cd\) or \(df\);
- or \(bf\) and either \(be\) or \(ef\).

Each of the six signatures has a schedule in which every double type is bundled once. Cloning every singleton move and every bundle by its marked type population therefore attains it physically. It also meets the two-red lower bound for each pair of clones of a type: an unbundled one-red word has its one red pair between blocks, and a bundled two-red word has one red pair between blocks and one pair whose off-diagonal bundle contacts are blue. Combining cross baseline, same-type cost and frozen diagonals gives \(m^2+a+d+e\).

## Why an apparently cheaper skew signature cannot win here

Normalize \(n_{\min}=1\), so \(1\le n_i\le2\) and pair weights are \(w_{ij}=n_i n_j\). Relative to 2, a negative coefficient is always \(-1\) and can occur only between two distinct double types; the same two-layer check proves this. At most two such coefficients occur: the minimum unweighted cross cost on the three double-double pairs is six, checked directly by the three-weight specialization of the representative recurrence, so three costs of one are impossible.

Put \(E=\sum_{i<j}(C_{ij}-2)\). If \(E\ge10\), the weighted excess is at least \(12\) minus the two largest double-double weights: all positive units cost at least one, and this remains a bound if there are fewer than two negative units. If a minimum population is a single, the two largest weights sum to at most eight, and one of the six candidate schedules costs at most four in weighted excess (choose a pair of extras sharing that single). If a minimum population is a double, at most one of those weights can avoid it, so they sum to at most six, and one of the six schedules costs at most six in excess (choose an extra incident to that double). Thus all totals at least 40 are harmless. At total 39 the same argument for at most one negative coefficient gives weighted excess at least six, so only signatures with two negative coefficients need testing there.

For totals through 38, enumerate the finite signatures exactly, using shortest remaining unweighted cost as a sound pruning bound. There are 167,304 signatures; 66,948 require more than simple coordinatewise domination by a 32-signature. At 39, enumerate separately for each choice of the two double-double contacts forced to cost one; each gives 5,527 further candidates after coordinatewise exclusion. For every remaining candidate, there is *one fixed* 32-signature whose weighted cost is never larger on the whole box. The replay verifies this by checking the 64 corners of \([1,2]^6\): the difference is multi-affine in the six populations, hence attains its minimum at a corner. It does not merely choose the best signature independently at each corner. This establishes the formula for all positive populations in range, not just finite integer examples.

## Exact replay

The code enumerates relative orders for just six representatives, not the full physical populations. Signatures pack in base eight (each pair has at most six contacts), and the integer corner comparisons use exact arithmetic. Allow a little time for the 38-signature table.

~~~js

const orders=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],K=[1,4,16,64,256,1024], pred=u=>(u+2)%3;
const q=r=>[...Array(r).keys()];
const states=q(4**6).map(s=>{
 let c=K.map(k=>Math.floor(s/k)%4);
 let placements=orders.map((O,i)=>O.slice(0,c[i]));
 let moves=[];
 let sing=[];
 for(let i=0;i<6;i++)if(c[i]<3){let u=orders[i][c[i]], v=placements.flatMap((L,j)=>j!==i&&L.includes(pred(u))?[j]:[]);
  moves.push([s+K[i],0,[[i,v]]]);}
 for(let u=0;u<3;u++){
  let V=c.flatMap((x,i)=>x<2&&orders[i][x]===u&&orders[i][x+1]===(u+1)%3?[i]:[]);
  for(let m=1;m<(1<<V.length);m++){
   let I=V.filter((i,j)=>m>>j&1),vs=I.map(i=>[i,placements.flatMap((L,j)=>j===i?[]:[...(L.includes(pred(u))?[j]:[]),...(L.includes(u)?[j]:[])])]);
   moves.push([s+I.reduce((z,i)=>z+2*K[i],0),I.reduce((z,i)=>z|1<<i,0),vs]);
  }
 }
 return moves;
});
const DB=(1<<0)|(1<<3)|(1<<4);
function run(N){
 const cost=vs=>vs.reduce((s,[i,V])=>s+N[i]*V.reduce((z,j)=>z+N[j],0),0);
 const cd=new Float64Array(4096).fill(Infinity), cb=Array.from({length:8},()=>new Float64Array(4096).fill(Infinity));
 const code=b=>(b&1)|((b>>2)&2)|((b>>2)&4);
 cd[0]=0;cb[0][0]=0;
 for(let s=0;s<states.length;s++)for(let [t,b,V] of states[s]){
  let z=cost(V);cd[t]=Math.min(cd[t],cd[s]+z);
  for(let i=0;i<8;i++){let u=i|code(b);cb[u][t]=Math.min(cb[u][t],cb[i][s]+z);}
 }
 return [cd.at(-1),cb[7].at(-1)];
}

const make=(()=>{

const pairs=q(6).flatMap(i=>q(6).filter(j=>i<j).map(j=>[i,j]));
const p=pairs.map((_,i)=>8**i), C=states.map(H=>H.map(([t,b,V])=>[t,b,V.reduce((s,[i,A])=>s+A.length,0),V.reduce((s,[i,A])=>s+A.reduce((s,j)=>s+p[pairs.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j))],0),0)]));
const d=Array(4096).fill(Infinity);d[4095]=0;for(let s=4094;s>=0;s--)for(let [t,b,c] of C[s])d[s]=Math.min(d[s],c+d[t]);
return (cap, ban)=>{
 const M=Array.from({length:4096},()=>new Map);M[0].set(0,0);
 for(let s=0;s<4096;s++)for(let [sig,tot] of M[s]){
  for(let [t,b,x,k] of C[s])if(tot+x+d[t]<=cap&&ban.every(i=>Math.floor((sig+k)/p[i])%8<=1))M[t].set(sig+k,tot+x);
  if(s!==4095)M[s].delete(sig);
 }
 const a=[...M.at(-1)].map(([v,c])=>({x:p.map(z=>Math.floor(v/z)%8),c}));
 const f=a;
 return {N:a.length,F:f.length,h:Object.fromEntries(q(cap+1).filter(k=>f.some(v=>v.c===k)).map(k=>[k,f.filter(v=>v.c===k).length])),f,pairs};
};

})();

const signature=(cap,ban=[])=>make(cap,ban);
const all=signature(38);
if(all.N!==167304)throw Error("through 38");
const frontier=all.f.filter(x=>x.c===32);
const keys=frontier.map(c=>c.x.join("")).sort();
const target=["232223222222222","322223222222222","222222222323222","222222222223232","222222233222222","222222223222223"].sort();
if(keys.join()!==target.join())throw Error("balanced vectors");
const pairs=all.pairs, score=x=>x.join("");
const corners=Array.from({length:64},(_,j)=>pairs.map(([a,b])=>(1+(j>>a&1))*(1+(j>>b&1))));
const simple=x=>frontier.some(b=>b.x.every((q,i)=>q<=x[i]));
const covers=x=>simple(x)||frontier.some(b=>corners.every(w=>w.reduce((s,q,i)=>s+q*(x[i]-b.x[i]),0)>=0));
const a=all.f.filter(c=>!simple(c.x));
if(a.length!==66948||a.some(c=>!covers(c.x)))throw Error("box through 38");
const dd=[2,3,12], H=[];
for(let j=0;j<3;j++){
 const r=signature(39,dd.filter((_,k)=>k!==j));
 const K=r.f.filter(c=>c.c===39&&!simple(c.x));
 if(r.N!==7610||K.length!==5527||K.some(c=>!covers(c.x)))throw Error("box at 39");
 H.push(K.length);
}
const O=[5,1,4,6,3,2], parts=[[0,1],[0,2],[1,2]], isDouble=i=>[0,3,4].includes(i);
for(let a=0;a<6;a++)for(let b=a;b<6;b++){
 let best=7;
 for(let f=0;f<64;f++){
  let ok=true;
  for(let i=0;i<8;i++){let nr=0;
   for(let j=0;j<3;j++){const [u,v]=parts[j], x=i>>u&1,y=i>>v&1;
    nr+=x===y?((x?O[b]:O[a])>>j&1):(f>>(2*j+x)&1);
   }
   if(nr===0||nr===3){ok=false;break;}
  }
  if(ok)best=Math.min(best,f.toString(2).replace(/0/g,"").length);
 }
 if(best!==((a!==b&&isDouble(a)&&isDouble(b))?1:2))throw Error("two-layer seam");
}
if(run([1,0,0,1,1,0])[0]!==6)throw Error("three doubled words");

const idx=q(6).map(i=>q(6).map(j=>pairs.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j))));
const dist=Array(4096).fill(Infinity);dist[4095]=0;
for(let s=4094;s>=0;s--)for(let [t,b,V] of states[s])dist[s]=Math.min(dist[s],dist[t]+V.reduce((a,[i,L])=>a+L.length,0));
let w=new Int8Array(15),seen=new Set,complete=0;
function walk(s,b){
 if(s===4095){
  complete++;if((b&DB)===DB)seen.add([...w].join(""));return;
 }
 for(let [t,n,V] of states[s])if(dist[s]===dist[t]+V.reduce((a,[i,L])=>a+L.length,0)){
  for(let [i,L] of V)for(let j of L)w[idx[i][j]]++;
  walk(t,b|n);
  for(let [i,L] of V)for(let j of L)w[idx[i][j]]--;
 }
}
walk(0,0);
if(dist[0]!==32||complete!==5184||[...seen].sort().join()!==target.join())throw Error("all-doubles bundled witness");
console.log({lowVectors:all.N,notCoordinateDominated:a.length,exceptionAt39:H,balancedBundled:seen.size});

~~~
