# Named prefix holes exclude 31–33 replacements at the equal-ratio 3617 wheel

A different minimum with 451 full arms would now need **at least 34 replacements** at the equal-ratio stem, extending the [dirty-lane collision bound](https://github.com/eliottcassidy2000/math/blob/4fe1023e7c2b9701ee31ef0a5a180b2f03e73069/research/gilbreath-3617-rival-dirty-lane-collisions-29-and-30.md). This is a synthetic wheel, not a claim about actual prime gaps.

## Pin an actual hole, not just a repeat count

Restore the missing reference tile (step −6). In lane coordinates mod 452, the eight extra prefix cells are (1,367), (2,307), (2,450), (2,300), (3,57), (6,122), (6,327), (7,6). These come from the negative stem addresses by taking the base-3 discrete log modulo 3617, subtracting the log of −6, subtracting the tile exponent in that residue lane, and dividing by eight. In each lane R is the set of missing reference coordinates when the rival's old steps are retained. The invading steps are indexed by their targets in lane 0.

A genuine rival must leave at least one cell of R uncovered by the invading steps in some lane: otherwise the restored bank covers every address once, hence is a perfect tiling containing the −6 tile. The [tiling classification](https://github.com/eliottcassidy2000/math/blob/1016206065fbb6a3594bc91590e5e0876d7e1612/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md#addendum-the-disjoint-minimum-at-3617-is-unique-on-the-wheel) forces the reference coset. Consequently any rival must actually spend one of the eight named prefix sites. Try each pin: its coordinate must be in R, and forbid any invader from covering that specific lane/coordinate. Also, zero cannot be in R because we restored its reference tile.

From every active coordinate x in R require an assigned step (lane 0), and a predecessor in each lane unless the prefix has a site there. The outgoing steps in the clean lanes 4 and 5 must have distinct targets and activate their targets as elements of R. Incoming obligations for the other lanes also activate their predecessor as an element of R. Keep all seven invading types distinct. This is stronger than bounding the total number of collisions and does not identify different absolute translations. At 31, 32, 33 the shift-sum census gives exactly one merged histogram each, none containing a proper joint-zero subhistogram. Thus the common orbit of the two clean permutations is connected, and beginning at the forced pin does not miss disconnected assignments. All 18 splits of the three histograms fail.

## Replay

```js
function counts(max){
 const a=[193,443,187,250,0,256], b=[391,187,385,189,446,198], N=452, M=new Map(), C=Array.from({length:max+1},()=>[]);
 function walk(i,j,n,x,y,c,cb){
  if(i===j){cb(n,x,y,c);return;}
  for(let k=0;k<=max-n;k++)walk(i+1,j,n+k,(x+k*a[i])%N,(y+k*b[i])%N,c.concat(k),cb);
 }
 walk(3,6,0,0,0,[],(n,x,y,c)=>{const z=x+N*y;if(!M.has(z))M.set(z,[]);M.get(z).push([n,c]);});
 walk(0,3,0,0,0,[],(n,x,y,c)=>{for(const [m,d] of M.get((N-x)%N+N*((N-y)%N))??[])if(n+m<=max)C[n+m].push(c.concat(d));});
 return C;
}
function exact(C,limit){
const N=452, mod=x=>((x%N)+N)%N;
const E=[0,18,1,36,2085,19,2055,54].sort((x,y)=>x%8-y%8);
const shift=Array.from({length:7},(_,i)=>E.map((e,j)=>mod((E[(j-i+7)%8]-e-E[7-i])/8)));
const F=[[],[367],[307,450,300],[57],[],[],[122,327],[6]], pins=F.flatMap((v,j)=>v.map(x=>[j,x]));
const M=C.reduce((a,b)=>a+b),left=C.slice(), has=new Uint8Array(N), type=new Int8Array(N).fill(-1), incoming=Array.from({length:8},()=>new Uint8Array(N));
const allowed=F.map(a=>{const out=new Uint8Array(N);for(let x of a)out[x]=1;return out;});
const go=shift.map(row=>row.map(d=>Array.from({length:N},(_,x)=>(x+d)%N))),back=shift.map(row=>row.map(d=>Array.from({length:N},(_,x)=>(x+N-d)%N)));
const active=[];
let nodes=0,result=null, blocked=false,pinJ,pinX;
function can(x,i){return x>0&&left[i]&&type[x]<0&&go[i][pinJ][x]!==pinX&&[4,5].every(j=>{const y=go[i][j][x];return y>0&&!incoming[j][y]});}
function push(x){if(!has[x]){has[x]=1;active.push(x);}}
function add(x,i,k){
const old=active.length;
push(x);push(go[i][4][x]);push(go[i][5][x]);
if(active.length<=M){
 type[x]=i;left[i]--;
 for(let j=1;j<8;j++)incoming[j][go[i][j][x]]++;
 search(k+1);
 for(let j=1;j<8;j++)incoming[j][go[i][j][x]]--;
 left[i]++;type[x]=-1;
}
while(active.length>old)has[active.pop()]=0;
}
function search(k){
 if(++nodes>limit){blocked=true;return;}
 let best=null;
 for(const x of active){
   if(type[x]<0){const opts=[];for(let i=0;i<7;i++)if(can(x,i))opts.push([x,i]);if(!opts.length)return;if(!best||opts.length<best.length)best=opts;}
   for(let j=1;j<8;j++)if(!allowed[j][x]&&!incoming[j][x]){
      const opts=[];for(let i=0;i<7;i++){const y=back[i][j][x];if(can(y,i))opts.push([y,i]);}if(!opts.length)return;if(!best||opts.length<best.length)best=opts;
   }
 }
 if(k===M){result=active.map(x=>[x,type[x]]);return;}
 if(!best)throw Error("extra disconnected component");
 for(const [x,i] of best){add(x,i,k);if(result||blocked)return;}
}
for(const [j,x] of pins){
 pinJ=j;pinX=x;push(x);search(0);has[active.pop()]=0;
 if(result||blocked)break;
}
return {C,nodes,blocked,result};
}
const C=counts(33);
const expected=[[31,[2527,7902,13008,14275,13610,11178,7873,2513]],[32,[1235,4775,9281,11099,10673,8409,5924,3249]],[33,[1443,1183]]];
for(const [n,w] of expected){
 if(C[n].length!==1)throw Error('histogram');
 const h=C[n][0];
 if(C.slice(1,n).flat().some(d=>d.every((x,i)=>x<=h[i])))throw Error('components');
 for(let i=0;i<=h[1];i++){
  const r=exact([h[0],i,h[2],h[1]-i,h[3],h[4],h[5]],4000000);
  if(r.blocked||r.result||r.nodes!==w[i])throw Error(JSON.stringify(r));
 }
}
```
