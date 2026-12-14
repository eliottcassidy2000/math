# Erdős #151: 112 free edges in the degree-nine no-touch case

If a graph has at least 40 vertices and maximum degree nine, and at most 112 of its edges lie in no triangle with none of these edges incident to a degree-nine vertex, then it has a ten-set containing no ambient maximal clique of size at least two. This is a restricted conclusion, not a solution of unrestricted Erdős #151.

## Price a square together with its mate

Start with [Kaczynski's contact ledger and bipartite support atlas at 109](https://github.com/eliottcassidy2000/math/blob/00be15a58767e864f19325a73fdbd63c9aa0846f/research/erdos151_no_touch_109_bipartite_support_atlas_20261214.md), using its reductions and the earlier one-arm extra charges. Here a support edge names an outsider with two free contacts. For a square of supports, remove its four parents and add four representatives and the simple mate of one of those parents. These candidates have no retained contacts and are triangle-free, as explained in the source. A charged free edge is not available to block a candidate. The only possible uncharged blockers are precisely the two opposing representative pairs and the two pairs consisting of the chosen mate and a representative whose support misses its parent.

Independently, [Gauss's 110 proof](https://github.com/eliottcassidy2000/math/blob/c761faeb2b61599f6749d1f63854b6ec5236f29e/research/erdos151_no_touch_110_variant_weight_20261214.md) uses the same refinement. Here the new read is the *pair* (square, simple mate), not the square or just the number of simple mates on it. Put a nonnegative integer weight on each such variant. Sum its weight into the four blocker prices. For any budget U, if the sum of the U largest blocker prices is strictly less than the total weight, one candidate survives. This is the weighted union bound with adversarial choice of blockers after the weights. The weights use only the support chart and its simple-parent marks. The procedure proposing weights uses floating point, but no proposed weight is accepted until the inequality is checked on its rounded integer vector. All prices and sums in that check are exact integers smaller than 2^53. The inherited square weights are likewise checked with integer splits (the half-integral option has been doubled).

The same 43 integer ledger rows survive at cap 112. The charts with nine usable parents and seven simple ones now use the full K_(4,5) variant test, checking even every placement of the two nonsimple marks. The other nine-usable rows still pass the original coarse inequalities. For the eight mixed families the replay checks every chart by the inherited square pricing or the refined integer pricing. The chart quotient only permutes vertices within a part of the complete core; the deleted edge endpoints, arm membership and nonsimple mark are retained. This fixes a deletion at the first vertex in each part without losing any arm assignments. This is the local instance of the atlas's [marked exchange principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-page-budgets-to-clique-transversals.md): prices attach to actual variant incidence, not to unmarked counts.

## Where this particular argument stops at 113

One surviving row has crossing cost 51, 15 charged core supports and 47 uncharged slots at cap 113. Its chart is K_(4,4) minus 0–4, with the ninth parent 8 joined to 0,1,2,4,5,6. The first eight parents are simple. It has 47 squares. Its core is bipartite, so the chart has no K4 (a K4 using parent 8 would require a core triangle). Each opposite representative pair therefore belongs to at most one square. On the level of formal blockers, one can take one opposite pair per square and cover every variant with 47 blockers. Even the crude per-representative cap of six extra incidences does not preclude it: in the square enumeration and edge order below, choose the opposite pair (first or second) according to this string:

```text
01110111001101111010010110111011111101000111000
```

Edge order: [[0,5],[0,6],[0,7],[1,4],[1,5],[1,6],[1,7],[2,4],[2,5],[2,6],[2,7],[3,4],[3,5],[3,6],[3,7],[0,8],[1,8],[2,8],[4,8],[5,8],[6,8]]. The induced blocker degrees in that order are 3, 4, 4, 4, 6, 6, 6, 5, 6, 6, 6, 5, 6, 5, 2, 5, 3, 2, 2, 4, 4. This is a blocker-chart witness, not a graph counterexample; it need not obey the remaining graph constraints. The next advance must exploit another exchange or compatibility beyond this family of individual square exchanges and the basic degree cap.

## Reproducible certificate

The replay below uses the 109-proof ledger and chart generator, with the variant price test, cap, and checked symmetry reduction changed. It has no dependencies.

```js
const cap=112, fail=[];

function hyper(E,mk){
 const M=Array.from({length:9},()=>Array(9).fill(-1)); E.forEach(([a,b],i)=>M[a][b]=M[b][a]=i);
 const keys=new Map,nbr=[], variants=[];
 const idx=k=>{if(!keys.has(k)){keys.set(k,nbr.length);nbr.push([]);}return keys.get(k)};
 for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=a+1;c<9;c++)for(let d=b+1;d<9;d++){
  if(c===b||c===d)continue;const e=[M[a][b],M[b][c],M[c][d],M[d][a]];if(e.some(x=>x<0))continue;
  for(const r of [a,b,c,d])if(mk>>r&1){
   const pair=(x,y)=>100*Math.min(x,y)+Math.max(x,y);
   const v=[idx(pair(e[0],e[2])),idx(pair(e[1],e[3])),...e.filter(i=>!E[i].includes(r)).map(i=>idx(3000+9*i+r))];
   const j=variants.push(v)-1;for(const i of v)nbr[i].push(j);
  }
 }
 return {nbr,variants,keys};
}
function run(H,U,steps=2000){
 const {nbr,variants}=H,N=variants.length, w=new Float64Array(N).fill(1), av=new Float64Array(N),hits=new Int8Array(N);
 function score(xs){ const bill=nbr.map(ns=>ns.reduce((a,i)=>a+xs[i],0));let ord=Array.from(bill.keys()).sort((a,b)=>bill[b]-bill[a]||a-b).slice(0,U);return [xs.reduce((a,b)=>a+b,0)-ord.reduce((a,i)=>a+bill[i],0),ord];}
 for(let t=1;t<=steps;t++){
  let z=w.reduce((a,b)=>a+b,0);for(let i=0;i<N;i++){w[i]/=z;av[i]+=w[i];}
  const [,ord]=score(w);hits.fill(0);for(const j of ord)for(const i of nbr[j])hits[i]++;
  const a=-0.8/Math.sqrt(t);for(let i=0;i<N;i++)w[i]*=Math.exp(a*hits[i]);
  if(!(t%100)) { const iw=Array.from(av,x=>Math.round(x*100000/t));const [m]=score(iw); if(m>0)return {m,iw,N,t}; }
 }
 return {m:score(av)[0]/steps};
}
const rows=[];
for(let u=30;u<=31;u++)for(let e=5;e<=36;e++)
 for(let w=0;w<=9;w++)for(let D=w;D<=11;D++)
  for(let t=0;t<=2+w-D;t++){
   const C=Math.min(e-Math.ceil(w/2),(9-w)*(8-w)/2);
   for(let b=Math.max(w+t,3*u-72+2*e+D-w+t-C);b<=u;b++)
    for(let A=w;A<=Math.min(D,9,b-t);A++){
      const F=b-A-t;
      const lo=2*b-A-t,hi=Math.min(2*b-A+6*t,6*Math.min(D,9),
        72-2*e-D-2*(u-b),D<9?56-D-(u-b):Infinity);
      let loss=(9-w)*(8-w)/2;
      // w=7, b=29, one clean outsider uses both nonsimple parents.
      if(u===30&&e===5&&D===9&&w===7&&b===29&&t===0)loss=0;
      const j=Math.max(0,F-6*(9-A)-loss,b-w-t-6*Math.min(9-w,D-w));
      for(let h=lo;h<=hi;h++)if(h+j<=cap)rows.push({u,e,D,w,b,t,h,A,j});
    }
  }
function board(mk,E,limit){
 const edges=[],M=Array.from({length:9},()=>Array(9).fill(-1));
 for(const [a,b] of E){M[a][b]=M[b][a]=edges.length; edges.push([a,b]);}
 let cycles=[];
 for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=a+1;c<9;c++)for(let d=a+1;d<9;d++)if(b<d&&b!==c&&c!==d&&M[a][b]>=0&&M[b][c]>=0&&M[c][d]>=0&&M[d][a]>=0){
   let vs=[a,b,c,d], es=[M[a][b],M[b][c],M[c][d],M[d][a]],rs=vs.filter(v=>mk>>v&1);
   cycles.push({n:4-rs.length,es,rs});
 }
 const opts=[[12,12,12],[24,24,12],[24,24,18],[24,24,6]];
 let best=-Infinity, bestOpt;
 for(const weights of opts){
   let bill=new Map, tot=0;
   const add=(k,v)=>bill.set(k,(bill.get(k)||0)+v);
   for(const {n,es,rs} of cycles){
     let w=weights[n]; if(!w)continue;
     tot+=w;
     add(100*Math.min(es[0],es[2])+Math.max(es[0],es[2]),w);
     add(100*Math.min(es[1],es[3])+Math.max(es[1],es[3]),w);
     for(let i=0;i<4;i++)for(let r of rs)if(!edges[es[i]].includes(r))add(3000+es[i]*9+r,w/rs.length);
   }
   let margin=tot-[...bill.values()].sort((x,y)=>y-x).slice(0,limit).reduce((s,v)=>s+v,0);
   if(margin>best){best=margin;bestOpt=weights;}
 }
 return [best,bestOpt,cycles.length];
}
function scans(cap){
 const sets=(n)=>Array.from({length:1<<n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>i>>j&1));
 let mins={},seen=new Set;
 function skip(key,nn,a,b,omit,L,R,ns){if(omit>0)return true;const v=[];
 for(const [lo,hi] of [[0,a],[a,a+b]]){const u=[];
 for(let i=lo;i<hi;i++)u.push((L.includes(i)?1:0)+(R.includes(i)?2:0)+(i===ns?4:0)+(omit===0&&i===lo?8:0));
 v.push(u.sort((x,y)=>x-y).join(","));}
 let k=[key,nn,a,omit,...v].join("|");if(seen.has(k))return true;seen.add(k);return false;}
 function fill(key,E,mk,U,val){
 if(val[0]<=0){let r=run(hyper(E,mk),U,600);if(r.m<=0)fail.push([key,E,mk,U,r.m]);else val=[r.m,"lifted",r.t];}
 if(!mins[key]||mins[key][0]>val[0])mins[key]=val;
 }
 function accept(key,p,U,typ){
   let val=board(typ===7?127:255,p,U);
   fill(key,p,typ===7?127:255,U,val);
 }
 for(let d=0;d<=1;d++)for(let l=5-d;l<=6-d;l++)for(let k=l;k<=6-d;k++){
 let z=l+k+d;if(z+d<11||z+d>12)continue;
 let m=23-z;if(m>12)continue;
 for(let a=1;a<=3;a++) {
 let b=7-a,cut=a*b-m;if(cut<0||cut>1)continue;
 for(let omit=-1;omit<a*b;omit++){if((omit<0)!==(cut===0))continue;
 let base=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(i*b+j!==omit)base.push([i,a+j]);
 for(const L of sets(7))if(L.length===l)for(const R of sets(7))if(R.length===k){
 let p=[...base,...L.map(i=>[i,7]),...R.map(i=>[i,8])];if(d)p.push([7,8]);
 if(Array.from({length:7},(_,i)=>p.filter(e=>e.includes(i)).length).some(s=>s>5))continue;
 const key=[7,d,l,k,m].join("/");if(skip(key,7,a,b,omit,L,R,-1))continue;accept(key,p,cap-53-m,7);
 }
 }
 }
 }

 for(const [w,E,h,maxD] of [[8,21,51,6],[8,22,52,6],[7,21,50,5],[7,22,52,6]])
 for(let m=E-maxD;m<=16;m++)for(let a=1;a<=4;a++) {
 let b=8-a,cut=a*b-m;if(cut<0||cut>1)continue;
 for(let omit=-1;omit<a*b;omit++){if((omit<0)!==(cut===0))continue;
 let base=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(i*b+j!==omit)base.push([i,a+j]);
 for(const L of sets(8))if(L.length===E-m){
 let p=[...base,...L.map(i=>[i,8])];
 for(let ns=w===7?0:8;ns<=(w===7?7:8);ns++){
  const mk=w===7?255^(1<<ns):255;
  if(Array.from({length:8},(_,i)=>i===ns?0:p.filter(e=>e.includes(i)).length).some(s=>s>5))continue;
  let key=[w,E,h,m].join("/");
  if(skip(key,8,a,b,omit,L,[],ns))continue;const U=cap-h-m-(w===7&&E===21?5:0);fill(key,p,mk,U,board(mk,p,U));
 }
 }
 }
 }
 return mins;
}


function complete9(w,U){
 const E=[];for(let a=0;a<4;a++)for(let b=4;b<9;b++)E.push([a,b]);
 for(let mk=0;mk<512;mk++)if(mk.toString(2).replace(/0/g,"").length===w)
  if(!(run(hyper(E,mk),U,600).m>0))return false;
 return true;
}
// Confirm that every surviving ledger row falls in one of the covered regimes.
if(rows.length!==43)throw Error("row count");
for(const {u,e,D,w,b,t,h,A,j} of rows){
 const F=b-A-t;
 if(w===9&&A===9){
   if(F>20)continue;
   if(F<19||cap-h-F>=(F===19?48:60))throw Error("nine-mate price");
 }else if(w===8&&A===9){
   if(F>20)continue;
   if(F!==20||4*(cap-h-F)>=3*60)throw Error("eight-mate price");
 }else if(w===7&&A===9){
   if(u!==30||e!==5||D!==9||t!==0||j!==20||b<29||b>30)throw Error("seven / nine");
   if(!complete9(w,cap-h-20-(b===29?3:0)))throw Error("seven / nine price");
 }else if(w===7&&A===7){
   if(u!==30||e!==5||D!==9||t!==0||b<29||b>30||h!==(b===29?51:53))throw Error("seven / seven");
 }else if(A===8){
   if(w===7){
     if(u!==30||e!==5||D!==9||t!==0||b<29||b>30||h!==(b===29?50:52))throw Error("seven / eight");
   }else if(w===8){
     if(u!==30||e!==5||F<21||F>22||b<29||b>30||
       (b===29?(h!==50||D!==9||t!==0):(h<(F===21?51:52))))throw Error("eight / eight");
   }else throw Error("eight usable");
 }else throw Error("unexpected");
}

const ans=scans(cap);
if(Object.keys(ans).length!==8||fail.length||Object.values(ans).some(([m])=>m<=0))throw Error(JSON.stringify({ans,fail}));
console.log("Certified at",cap,"on",rows.length,"ledger rows and",Object.keys(ans).length,"mixed families.");

```
