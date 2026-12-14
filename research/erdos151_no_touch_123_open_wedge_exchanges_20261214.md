# Erdős #151: 123 no-touch free edges via open wedge exchanges

**Restricted theorem.** Every graph on at least 40 vertices, of maximum degree nine, with at most 123 free edges and none meeting a degree-nine vertex, has a ten-set avoiding all ambient maximal cliques of size at least two. Free means an edge in no triangle. This is not the marked or unrestricted case.

The [109-edge atlas](https://github.com/eliottcassidy2000/math/blob/00be15a58767e864f19325a73fdbd63c9aa0846f/research/erdos151_no_touch_109_bipartite_support_atlas_20261214.md) gives the 43 ledger rows and support-chart classification. [Euclid's 114-edge proof](https://github.com/eliottcassidy2000/math/blob/c3cd790fdf1b653d209543c19328c82ec716b942/research/erdos151_no_touch_114_triangle_forced_blockers_20261214.md) charges forced edges from support triangles before pricing the blockers. [Cauchy's 115-edge proof](https://github.com/eliottcassidy2000/math/blob/56ce5582cf933823167c531e1e66badf088e5994/research/erdos151_no_touch_115_diagonal_incompatibility_20261214.md) resolves equality for squares alone. The change here is to add **open wedges**, not to force a choice among more diagonals.

## A wedge is an exchange with three possible blockers

For supports ab and ac, suppose b and c have simple mates. Remove a,b,c from the nine-neighborhood and add D_ab,D_ac,M_b,M_c. Every newcomer has no retained contact. The representatives are nonadjacent because of their common free neighbor a. The pairs D_ab–M_b and D_ac–M_c are nonadjacent for the same reason, using b and c respectively. So the only possible edges among newcomers are D_ab–M_c, D_ac–M_b, and M_b–M_c. These form a possible path, not a triangle. The new ten-set is therefore safe unless at least one of those three edges is free. This works also if the wedge closes in the support graph: forced-edge accounting simply discards any variant already blocked. No edge outside the three can spoil the exchange.

Pool all wedge and square incidences by *actual* possible blocker. If the total weight exceeds the sum of the U largest column loads, some exchange survives. This is the same integer certificate as [marked variant weighting](https://github.com/eliottcassidy2000/math/blob/c761faeb2b61599f6749d1f63854b6ec5236f29e/research/erdos151_no_touch_110_variant_weight_20261214.md), with both shapes in the same matrix. The 115 equality chart makes the gain intuitive: a mate from the five-site side receives square load at most 3/4; one corresponding wedge adds load at most 1/4. A same-side mate pair receives no square load and at most four such wedges. Thus adding a quarter-unit to each of the 36 wedges on that side raises the total by nine without raising any blocker past one. Other charts and markings require the exact replay.

The replay inherits Euclid's exclusions and mixed atlas. In the nine-usable w=7,b=29 case it also deducts the three distinct ordinary-outsider charges proved in the 109-edge atlas. The outsider W is not a representative or simple mate in the scan, so none of these charges can cover a priced exchange. It is safe to omit the possible xy support at w=7,b=30: removing options only weakens the search. In the adaptive fallback the update rule only proposes integer weights; the strict inequality is checked independently with those exact weights.

The two prior atlas routes are [compatible gcd charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/reciprocal-exterior-budgets/fractional-one-sided-compatible-gcd-charging.md) and [spoke-state transport](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-link-extension/true-twin-spoke-states.md). The same session's archive draws were cochromatic involution vs doubling, three-site harmonic observers, and Chan–Pak tagged star inverses, with exact links in the 110 note. The wedge's small menu is the analogy to tagged templates: two patterns can share a parent without sharing their actual blocking edge.

## Replay

The 43 ledger rows clear. Minimum nine-usable positive margin is 24 in the stated integer scaling; 28 chart instances use adaptive weights. The 1e9 sentinel denotes a chart excluded by forced edges. No sharpness at 123 is claimed.

```js
let adapted=0;
function adaptive(opts,K,U,N=150){
const n=opts.length;if(!n)return -1;
let W=Array(n).fill(1024),z=new Array(K),I=Array.from({length:K},(_,i)=>i),Q=new Uint8Array(K);
for(let t=0;t<N;t++){
 z.fill(0);Q.fill(0);let tot=0,b=0;
 for(let i=0;i<n;i++){tot+=W[i];for(const j of opts[i])z[j]+=W[i];}
 I.sort((a,b)=>z[b]-z[a]||a-b);
 for(let i=0;i<Math.min(U,K);i++){const j=I[i];b+=z[j];Q[j]=1;}
 if(tot>b)return tot-b;
 for(let i=0;i<n;i++){let k=0;for(const j of opts[i])k+=Q[j];
   W[i]=Math.max(1,Math.floor((W[i]*[1180,1000,847,718,609][k]+500)/1000));}
 if(Math.max(...W)>1e10)W=W.map(w=>Math.max(1,Math.round(w/1000)));
}
return -1;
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
      for(let h=lo;h<=hi;h++)if(h+j<=123)rows.push({u,e,D,w,b,t,h,A,j});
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
for(const w of [[48,48,48],[48,36,24],[48,48,24],[48,48,12],[48,36,12],[48,24,12]])for(const wing of [0,12,24])for(const wing2 of U===9?[0,12,24]:[0]){
const bill=new Map();let tot=0;
const add=(a,b,k)=>{if(!possible(a,b))return;const key=N*Math.min(a,b)+Math.max(a,b);bill.set(key,(bill.get(key)||0)+k);};
for(const [vs,es] of cyc){
const R=vs.filter(simple).filter(r=>!es.some(i=>A[r+9][18+i]));if(!R.length)continue;
const p=es.map(i=>18+i),z=w[4-vs.filter(simple).length];
tot+=z;
add(p[0],p[2],z);add(p[1],p[3],z);
for(const r of R)for(let i=0;i<4;i++)if(!E[es[i]].includes(r))add(9+r,p[i],z/R.length);
}
if(wing||wing2)for(let a=0;a<9;a++)for(let b=0;b<9;b++)for(let c=b+1;c<9;c++){
 let ww=U!==9?wing:(a<4&&b>=4?wing:a>=4&&c<4?wing2:0); if(!ww)continue;
 if(!simple(b)||!simple(c)||M[a][b]<0||M[a][c]<0)continue;
 const x=M[a][b]+18,y=M[a][c]+18,B=b+9,C=c+9;
 if(A[x][C]||A[y][B]||A[B][C])continue;
 tot+=ww; add(x,C,ww);add(y,B,ww);add(B,C,ww);
}
best=Math.max(best,tot-[...bill.values()].sort((a,b)=>b-a).slice(0,limit).reduce((a,b)=>a+b,0));
}
if(best<=0){
 const opts=[],ix=new Map();
 const push=(pairs)=>opts.push(pairs.filter(([a,b])=>possible(a,b)).map(([a,b])=>{
  const k=N*Math.min(a,b)+Math.max(a,b);if(!ix.has(k))ix.set(k,ix.size);return ix.get(k);
 }));
 for(const [vs,es] of cyc){
  const p=es.map(i=>18+i);
  for(const r of vs.filter(simple))if(!p.some(j=>A[r+9][j])){
   push([[p[0],p[2]],[p[1],p[3]],...p.filter((_,i)=>!E[es[i]].includes(r)).map(j=>[j,r+9])]);
  }
 }
 for(let a=0;a<9;a++)for(let b=0;b<9;b++)for(let c=b+1;c<9;c++){
  if(!simple(b)||!simple(c)||M[a][b]<0||M[a][c]<0)continue;
  const x=M[a][b]+18,y=M[a][c]+18,B=b+9,C=c+9;
  if(A[x][C]||A[y][B]||A[B][C])continue;
  push([[x,C],[y,B],[B,C]]);
 }
 const z=adaptive(opts,ix.size,limit); if(z>0){adapted++;return [z];}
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
let mn=Infinity,bad=[];
for(const r of rows)if(r.A===9){
  const {w,b,h}=r,F=b-9-r.t;
  if(w>=8&&F>20)continue;
  if(w===9&&b===28){if(h!==47||r.t!==0)throw Error("ordinary");continue;}
  const k=w===7?20:F;
  if(k!==19&&k!==20)throw Error("nine-parent shape");
  for(let m=0;m<512;m++)if(m.toString(2).replaceAll("0","").length===w)
  for(let i=0;i<(k===19?20:1);i++)
    {let v=board(m,k===19?K.filter((_,j)=>i!==j):K,123-h-k-(w===7&&b===29?3:0),9)[0];mn=Math.min(mn,v);if(v<=0)bad.push([r,m,i,v]);}
}

const mixed=scans(123);
if(mn!==24 || bad.length || Object.keys(mixed).length!==8 || Object.values(mixed).some(([v])=>v<=0) || adapted!==28)throw Error(JSON.stringify({mn,bad,mixed,adapted}));
console.log({rows:rows.length,mn,mixed,adapted});
```
