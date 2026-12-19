# The lightest Gilbreath five-fence can leave only fifteen phases

The [82-placement census](https://github.com/eliottcassidy2000/math/blob/dd5c58612c6732bd73ca0c73dc00cbbf83e037e6/research/erdos-gilbreath-mixed-five-fence-pareto-census.md) finds four placements with minimal shared guard cap 163. Their phase counts split into two reflected pairs:
```
start spread       count modulo 163#   count modulo 167#   modulo 173#   modulo 179#
5,793,662,827,078          15                   495          146,790     10,629,657
5,793,662,827,080          15                   495          146,790     10,629,657
7,281,081,998,190          96                14,160        1,445,904    130,328,496  (each of two)
```
Their mark-only admissible phase totals at 163# are 57,984,696,849,530,880 for each shorter orientation and 102,903,047,494,041,600 for each longer orientation. Thus the longer pair is about 3.61 times as likely to pass the entire bounded fence *conditional on mark-only admissibility* under the finite uniform CRT measure. This is a density of phase classes, not a probability of occurrence on consecutive primes.

## The exact 15-phase geometry

For the shorter orientation (A,c,A,C,C), use the *guard residue*, the negative of the global start modulo a prime. Of the 38 prime coordinates through 163, **35 are fixed** across all surviving phases. The remaining three are:
```
(guard mod 79, guard mod 83) in
   {(6,6),(34,6),(37,6),(37,19),(37,77)};
guard mod 101 independently in {9,32,45}.
```
The first two coordinates give a horizontal and a vertical three-point arm meeting at one phase, so multiplying the single-prime marginal counts would give 27 instead of 15. The independent coordinate at 101 really does multiply by three. Modulo 89 the guard residue is forced to be 35 at caps 163 through 181 (one required hole has no other available prime). The first release is at 191: all 2,321,725,959 newly allowed non-35 phases have guard residue 185 at 191, while 75,907,562,625 phases retain 35 at 89.

At the common cap 193 the shorter cap-163 placement has 6,650,710,493,649 phases out of 167,156,243,016,498,517,377,024,000 mark-only possibilities. The [nearest overall five](https://github.com/eliottcassidy2000/math/blob/da484a03c17ab50bac3c8f7fa25b3bb487cb0e31/research/gilbreath-first-five-hole-fence-193-and-quad-phase-census.md) has 493,146,823,260 out of 312,826,771,234,661,754,470,400,000. On the same wheel the conditional phase density is about 25.24 times higher for the shorter cap-163 placement, even though it has the greater start spread.

## Replay

Represent a choice at one prime by the bitmask of residual holes it covers. Weighted union DP counts different residues with the same mask separately; CRT then identifies one full residue tuple with one phase. A singleton safe residue can be stripped, as can a hole with just one available prime: that prime must use its unique residue for this hole. Continue until no singleton hole remains. At cap 163 reverse the DP by tracing every predecessor mask and every distinct residue; this yields the fifteen literal tuples rather than just their count or marginals. The input rows are independently pinned in the census above and all results retain all prime marks.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const rows=[[[0,5,0,2,2],[0,2346030053736,2626695451380,4018959046228,5793662827078]],[[0,3,2,2,1],[0,116157811266,2787932589568,5536659840838,7281081998190]],[[4,5,5,0,3],[0,1744422157350,4493149408620,7164924186924,7281081998190]],[[5,5,3,2,3],[0,1774703780850,3166967375700,3447632773342,5793662827080]]];
function fence(X,types,starts,cap,restrict=null,enumerate=false){
 const P=Array.from({length:cap-1},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
 const A=types.flatMap((j,i)=>X[j].map(x=>starts[i]+x));
 const H=types.flatMap((j,i)=>Array.from({length:X[j].at(-1)-1},(_,k)=>k+1).filter(k=>!X[j].includes(k)).map(x=>starts[i]+x));
 let R=P.map(p=>{let a=new Set(A.map(h=>h%p));return Array.from({length:p},(_,r)=>r).filter(r=>!a.has(r))});
 if(restrict){const [p,r,only]=restrict,i=P.indexOf(p);R[i]=R[i].filter(x=>(x===r)===only);}
 const total=R.reduce((a,r)=>a*BigInt(r.length),1n);
 if(!total)return null;
 let U=[...new Set(H)], forcedByHole=[];
 do{U=U.filter(x=>P.every((p,i)=>R[i].length!==1||x%p!==R[i][0]));var forced=false;
 for(const x of U){const m=[];for(let i=0;i<P.length;i++)if(R[i].includes(x%P[i]))m.push(i);
 if(!m.length)return {count:"0",total:String(total)};if(m.length===1){const i=m[0];R[i]=[x%P[i]];forcedByHole.push([P[i],x%P[i]]);forced=true;break;}}
 }while(forced);
 if(U.length>=31)throw Error("large mask");
 const F=(1<<U.length)-1;
 const G=P.map((p,i)=>{const z=new Map();for(const r of R[i]){const b=U.reduce((m,x,k)=>m|(x%p===r?1<<k:0),0);z.set(b,(z.get(b)??0n)+1n)}return [...z]});
 const suf=[0];for(let i=G.length-1;i>=0;i--)suf.unshift(G[i].reduce((m,[b])=>m|b,suf[0]));
 let cur=new Map([[0,1n]]),peak=1;const layers=[cur];
 for(let i=0;i<G.length;i++){const nxt=new Map();for(const [b,w] of G[i])for(const [m,u] of cur){const q=b|m;if((q|suf[i+1])===F)nxt.set(q,(nxt.get(q)??0n)+w*u)}cur=nxt;if(enumerate)layers.push(cur);peak=Math.max(cur.size,peak);if(!cur.size)break;}
 const phases=[];
 if(enumerate && cur.get(F)){
  function walk(i,y,r){
   if(i<0){phases.push(r);return;}
   const p=P[i];for(const x of R[i]){
    const b=U.reduce((m,t,k)=>m|(t%p===x?1<<k:0),0);
    for(const m of layers[i].keys())if((m|b)===y)walk(i-1,m,[x,...r]);
   }
  }
  walk(P.length-1,F,[]);
 }
 return {count:String(cur.get(F)??0n),total:String(total),residual:U.length,forcedByHole,peak,P,phases};
}
for(let i=0;i<4;i++){
 const [t,s]=rows[i];
 const found=[157,163,167,173,179].map(c=>fence(X,t,s,c).count).join();
 const want=i===0||i===3?"0,15,495,146790,10629657":"0,96,14160,1445904,130328496";
 if(found!==want)throw Error(found);
}
const [t,s]=rows[0],f=fence(X,t,s,163,null,true),m=f.P.map((p,i)=>[p,new Set(f.phases.map(x=>x[i])).size]).filter(x=>x[1]>1);
if(f.P.length!==38||String(m)!=="79,3,83,3,101,3"||f.phases.length!==15)throw Error("marginals");
const allowed=new Set(["6,6","34,6","37,6","37,19","37,77"].flatMap(a=>[9,32,45].map(b=>a+","+b)));
for(const x of f.phases)if(!allowed.delete([79,83,101].map(p=>x[f.P.indexOf(p)]).join()))throw Error("joint");
if(allowed.size)throw Error("phase missing");
const old=fence(X,t,s,191,[89,35,true]),q=fence(X,t,s,191,[89,35,false]);
if(old.count!=="75907562625"||q.count!=="2321725959"||!q.forcedByHole.some(x=>String(x)==="191,185"))throw Error("release");
const a=fence(X,t,s,193),b=fence(X,[1,5,2,3,2],[0,248064704256,3912766840108,4668144730746,4960857143368],193);
if(a.count!=="6650710493649"||b.count!=="493146823260")throw Error("common cap");
```

The cross is a literal joint residue register, not a claim that the additive operations create a tournament. Its carrier makes concrete the [marked-matrix seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) distinction: individual-coordinate projections can retain all labels while losing the compatibility restriction.
