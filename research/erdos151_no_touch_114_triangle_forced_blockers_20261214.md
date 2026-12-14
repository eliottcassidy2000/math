# Erdős #151: forced triangle exchanges raise the degree-nine no-touch allowance to 114

**Proved by reduction and exact finite replay.** Every graph of order at least 40 and maximum degree nine, with at most 114 edges belonging to no triangle and none incident to a degree-nine vertex, has a ten-set containing no ambient maximal clique of size at least two. This improves the [109-edge support atlas](https://github.com/eliottcassidy2000/math/blob/00be15a58767e864f19325a73fdbd63c9aa0846f/research/erdos151_no_touch_109_bipartite_support_atlas_20261214.md). This is not the marked or unrestricted case.

## Triangles force the blockers before squares price them

Keep the support atlas notation. A support edge ab is represented by the corresponding double-free outsider D_ab. The simple mate M_r contacts only r in the center link, and its contact is free. Failure implies that every support triangle abc forces the free edge D_ab–M_c whenever c is simple (and the two analogous edges). Indeed, remove a,b,c from the center's open neighborhood and insert D_ab,D_bc,D_ca,M_c. The three representatives are pairwise nonadjacent since they share parents with free contacts. M_c is nonadjacent to D_bc and D_ca for the same reason. There are no retained contacts. The ten-set is safe unless the sole possible newcomer edge D_ab–M_c is free. An edge belonging to an ambient triangle does not constitute an ambient maximal two-clique, and the ten-set induces no triangle.

This exact smaller exchange plays two roles: count its forced edge once, and remove all variants and proposed blockers it makes impossible. Every edge in our forced graph is free, so it cannot lie in a triangle. Any proposed free blocker with endpoints sharing a forced neighbor is impossible. An exterior vertex already at degree eight in the forced graph cannot acquire another free edge by no-touch. Any exterior vertex with nine forced neighbors, or any forced triangle, excludes the chart.

For surviving charts, delete just the square variants already spoiled by a forced edge; give each surviving square a mass and split it evenly across its live simple-mate choices. Sum only legal blocker prices. Budget is cap minus crossing edges, charged mate–mate edges and new distinct triangle charges. The five charges from the ordinary outsider W in the eight-usable w=7,b=29 row are still subtracted: W is distinct from every representative and used by no square. The replay deliberately does not use the three W-charges on the nine-usable analogous row.

## Reduction and sharp point of this certificate

The numerical ledger has the same 43 rows at 114 as at 109. Use the same chart classification and nonusable-parent exclusions in the 109 proof. Additionally, the row w=9,b=28,h=47 is disposed of by the ordinary-outsider exchange already proved in the [78-edge argument](https://github.com/eliottcassidy2000/math/blob/961a2fca5d161a490af28da454bd0bad2bf3e15b/research/erdos151_no_touch_seventy_eight_weighted_cycle_blockers_20261214.md). For nine usable parents take K_(4,5), or K_(4,5) less an edge in the 19-support cases. When w=7 retain the 20 charged supports and ignore the possible additional xy support. Ignoring an uncharged support only removes available exchanges/constraints. The smallest margin there is 48 in integer scaling, in the w=9,b=29,h=48 row. All three seven-usable chart families are excluded already by the forced-edge degree/triangle test. The smallest remaining mixed chart margin is 432.

The next limiting chart for this proof is the nine-simple K_(4,5) minus one support, not the eight-simple mixed chart that stopped the 109 test. At cap 115 the former admits a budget of 48 exterior blockers for 48 squares. At this equality boundary any putative cover by the square exchanges must use one representative–representative blocker per square: a mate in the five-vertex side has at most three affected squares, thus a price at most 3/4, while every blocker has price at most one. This gives a concrete target for the next replay: a diagonal-selection problem with degree and triangle constraints, not a graph counterexample.

Archive transfer: the [closed knight-tour ghost audit](https://github.com/eliottcassidy2000/math/blob/77331417bdb4b7f4876bcd3c7bdab80bd83f3072/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md) separates local counts from the feasibility of cyclic joins. Here a local obstruction is first imposed as an actual edge; only afterward is its compatibility with overlapping exchanges priced.

## Exact JavaScript replay

```js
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
      for(let h=lo;h<=hi;h++)if(h+j<=114)rows.push({u,e,D,w,b,t,h,A,j});
    }
  }
function board(mk,E,limit,U=8){
const simple=i=>!!(mk>>i&1);
const M=Array.from({length:9},()=>Array(9).fill(-1));
E.forEach(([a,b],i)=>M[a][b]=M[b][a]=i);
const N=18+E.length;
const A=Array.from({length:N},()=>new Uint8Array(N)),D=new Int8Array(N);
const edge=(a,b)=>{if(!A[a][b]){A[a][b]=A[b][a]=1;D[a]++;D[b]++;}};

for(let i=0;i<E.length;i++){const[a,b]=E[i];edge(a,18+i);edge(b,18+i);
 if(a<U&&b<U&&(simple(a)||simple(b))&& (mk!==127 || (a<7&&b<7)))edge(9+a,9+b);
}
for(let a=0;a<9;a++)if(simple(a))edge(a,9+a);

let newForced=0;
for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=b+1;c<9;c++)
 if(M[a][b]>=0&&M[a][c]>=0&&M[b][c]>=0)
 for(const [r,i] of [[a,M[b][c]],[b,M[a][c]],[c,M[a][b]]])
 if(simple(r)&&!A[9+r][18+i]){edge(9+r,18+i);newForced++;}
const common=(a,b)=>A[a].some((x,i)=>x&&A[b][i]);
for(let a=9;a<N;a++){if(D[a]>8)return [1e9];for(let b=a+1;b<N;b++)if(A[a][b]&&common(a,b))return [1e9];}
limit-=newForced;
if(limit<0)return [1e9];
const possible=(a,b)=>!A[a][b]&&D[a]<8&&D[b]<8&&!common(a,b);
let best=-1e9;const cyc=[];
for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=a+1;c<9;c++)for(let d=b+1;d<9;d++)if(b!==c&&d!==c&&M[a][b]>=0&&M[b][c]>=0&&M[c][d]>=0&&M[d][a]>=0)cyc.push([[a,b,c,d],[M[a][b],M[b][c],M[c][d],M[d][a]]]);
for(const w of [[48,48,48],[48,36,24],[48,48,24],[48,48,12],[48,36,12],[48,24,12]]){
const bill=new Map();let tot=0;
const add=(a,b,k)=>{if(!possible(a,b))return;const key=N*Math.min(a,b)+Math.max(a,b);bill.set(key,(bill.get(key)||0)+k);};
for(const [vs,es] of cyc){
const R=vs.filter(simple).filter(r=>!es.some(i=>A[r+9][18+i]));if(!R.length)continue;
const p=es.map(i=>18+i),z=w[4-vs.filter(simple).length];
tot+=z;
add(p[0],p[2],z);add(p[1],p[3],z);
for(const r of R)for(let i=0;i<4;i++)if(!E[es[i]].includes(r))add(9+r,p[i],z/R.length);
}
best=Math.max(best,tot-[...bill.values()].sort((a,b)=>b-a).slice(0,limit).reduce((a,b)=>a+b,0));
}
return [best];
}function scans(cap){
 const sets=(n)=>Array.from({length:1<<n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>i>>j&1));
 let mins={};
 function accept(key,p,U,typ){
   let val=board(typ===7?127:255,p,U,typ);
   if(!mins[key]||mins[key][0]>val[0])mins[key]=val;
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
 accept([7,d,l,k,m].join("/"),p,cap-53-m,7);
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
  let val=board(mk,p,cap-h-m-(w===7&&E===21?5:0));
  if(!mins[key]||mins[key][0]>val[0])mins[key]=val;
 }
 }
 }
 }
 return mins;
}


if(rows.length!==43)throw Error("ledger");
const K=Array.from({length:20},(_,i)=>[Math.floor(i/5),4+i%5]);
let mn=Infinity;
for(const r of rows)if(r.A===9){
  const {w,b,h}=r,F=b-9-r.t;
  if(w>=8&&F>20)continue;
  if(w===9&&b===28){if(h!==47||r.t!==0)throw Error("ordinary");continue;}
  const k=w===7?20:F;
  if(k!==19&&k!==20)throw Error("nine-parent shape");
  for(let m=0;m<512;m++)if(m.toString(2).replaceAll("0","").length===w)
  for(let i=0;i<(k===19?20:1);i++)
    mn=Math.min(mn,board(m,k===19?K.filter((_,j)=>i!==j):K,114-h-k,9)[0]);
}
if(mn!==48)throw Error("nine-parent margin "+mn);
const mixed=scans(114);
if(Object.keys(mixed).length!==8||Object.values(mixed).some(([v])=>v<=0))throw Error(JSON.stringify(mixed));

```
