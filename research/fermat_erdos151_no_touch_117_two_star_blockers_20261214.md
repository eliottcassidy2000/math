# Erdős #151: a two-star obstruction yields 117 free edges in the degree-nine no-touch case

**If n≥40 and maximum degree is nine, at most 117 edges lie in no triangle, and none of those edges touches a degree-nine vertex, then some ten-set contains no ambient maximal clique of size at least two.** This does not cover the marked case or the unrestricted problem. It strengthens the [triangle-forced atlas at 114](https://github.com/eliottcassidy2000/math/commit/c3cd790fdf1b653d209543c19328c82ec716b942) and the [independent 115-edge diagonal result](https://github.com/eliottcassidy2000/math/commit/56ce5582cf933823167c531e1e66badf088e5994).

## Keep the identities of both opposite parent pairs

Use the earlier support atlas and [114-edge chart replay]. With cap 117 the numerical ledger still has the same 43 rows, and all the mixed charts pass their original weight tests. For the row with seven simple mates, nine usable parents and 29 exceptional outsiders, reinstate the three W–mate forced charges proved in the [109-edge atlas](https://github.com/eliottcassidy2000/math/commit/00be15a58767e864f19325a73fdbd63c9aa0846f). They are distinct from the crossing and mate–mate edges already charged, and W appears in no square exchange. The [ordinary-outsider exception in the 114 proof] still excludes its row. The only remaining nonpositive margins (100 labeled charts in the replay) are all-simple K_(4,5) minus one support, with crossing bill h≥48, support/mate bill 19, and at most 50 exterior blockers left for 48 squares.

A chosen representative–representative blocker (an occupied-cell diagonal) serves at most one square in this bipartite chart. Write z for the number of squares without a chosen diagonal. At least 48−z diagonal blockers have been paid. A square without one needs a representative–mate blocker for each of its four choices: two row mates and two column mates. One row-mate blocker affects at most four of these square/row-mate choices, and a column-mate blocker at most three. Thus the number of representative–mate blockers is at least ceil(z/2)+ceil(2z/3). Since at most z+2 blockers remain, z≤12.

Now retain the full register. Let a be the number of distinct pairs of row parents of those z squares and b the number of distinct pairs of column parents. A row-mate blocker fixes the unordered pair consisting of that mate's row and the support's row. Likewise a column-mate blocker fixes a column pair. Each used row pair needs a blocker for **each** of its two distinct mates, and similarly for each used column pair. Consequently
    z ≤ ab,          2a+2b ≤ z+2,          z ≤ 12.
For z>0 and a,b positive integers this forces exactly (a,b,z)=(3,4,12) or (4,3,12). Indeed for a+b≤6 the maximum product is insufficient for z≥2(a+b)−2; a+b=7 forces z=12 and product at least 12.

Every missing-diagonal square is then present in the entire Cartesian product of those row and column pairs, and only one representative–mate blocker is available per mate per pair. Fix a row pair and one of its mates. All the chosen column pairs must contain the column of that single support representative. Hence the selected column pairs are a star. The symmetric argument forces the row pairs to form a star. Four distinct row pairs cannot form a star on four rows, so a=3 and b=4. But the Cartesian product of a full row-star on four rows and a full column-star on five columns uses **every cell** of the 4×5 grid as some square corner. One of those cells is missing. This excludes every z>0.

If z=0, select one available diagonal per square, discarding any extras. Omitting the column with the missing cell leaves a complete 4×4 subgrid, and the following independent replay proves that every diagonal selection on it has a triangle. A subset of actual free edges cannot have a triangle. Thus z=0 is impossible too. The proof uses compatibility of labels, not an assumption that all large per-edge prices are simultaneously attainable.

## Replay: 4×4 diagonal impossibility

A potential triangle has three distinct row indices and three distinct column indices. Each requires exactly three specified diagonal choices; its exclusion is a ternary clause. Unit propagation followed by exhaustive binary branching shows that the 96 clauses on 36 variables are inconsistent. The replay imposes no normalization of the first square.

```js
function solveDiag(r,c,miss=[]){
 const V=[];for(let i=0;i<r;i++)for(let j=0;j<c;j++)if(!miss.includes(i*c+j))V.push(i*c+j);
 const k=(a,b)=>Math.min(a,b)*100+Math.max(a,b);const B=new Map(),opts=[];
 for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)for(let a=0;a<c;a++)for(let b=a+1;b<c;b++){const W=[i*c+a,i*c+b,j*c+a,j*c+b];if(W.some(v=>miss.includes(v)))continue;const v=opts.length;opts.push([[W[0],W[3]],[W[1],W[2]]]);B.set(k(W[0],W[3]),v+1);B.set(k(W[1],W[2]),-v-1);}
 const bad=[];for(let a=0;a<V.length;a++)for(let b=a+1;b<V.length;b++)for(let c=b+1;c<V.length;c++){const x=B.get(k(V[a],V[b])),y=B.get(k(V[a],V[c])),z=B.get(k(V[b],V[c]));if(x&&y&&z)bad.push([-x,-y,-z]);}
 let nodes=0; const val=new Int8Array(opts.length+1);
 function dfs(z){nodes++;let n=val.length-1;while(true){let ch=0;for(const q of bad){let cnt=0,u=0,ok=false;for(const t of q){const v=val[Math.abs(t)];if(v===Math.sign(t)){ok=true;break;}if(!v){cnt++;u=t;}}if(ok)continue;if(!cnt){while(z.length){val[z.pop()]=0;}return null;}if(cnt===1){val[Math.abs(u)]=Math.sign(u);z.push(Math.abs(u));ch++;}}if(!ch)break;}
 let best=0,b=0,bd=0;const ss=new Float64Array(val.length*2);for(const q of bad){if(q.some(t=>val[Math.abs(t)]===Math.sign(t)))continue;let ns=q.filter(t=>!val[Math.abs(t)]);const c=ns.length===2?6:1;for(const t of ns)ss[2*Math.abs(t)+(t<0?1:0)]+=c;}
 for(let i=1;i<=n;i++)if(!val[i]&&ss[2*i]+ss[2*i+1]>b){b=ss[2*i]+ss[2*i+1];best=i;bd=ss[2*i]>=ss[2*i+1]?1:-1;}
 if(!best)return [...val];for(const s of [bd,-bd]){val[best]=s;const o=dfs([best]);if(o)return o;}while(z.length)val[z.pop()]=0;return null;}
 const sol=dfs([]);return{r,c,miss,n:opts.length,clauses:bad.length,nodes,sol:sol?opts.map((v,i)=>v[sol[i+1]===-1?1:0]):null};
}
const q=solveDiag(4,4,[]);
if(q.sol!==null||q.n!==36||q.clauses!==96||q.nodes!==489)throw Error(JSON.stringify(q));
```

## Replay: cap 117 chart arithmetic

This is the 114-edge atlas replay with the three forced W charges restored and the residual chart identified rather than discarded by a strict scalar price comparison.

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
      for(let h=lo;h<=hi;h++)if(h+j<=117)rows.push({u,e,D,w,b,t,h,A,j});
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
let residual=0;
for(const r of rows)if(r.A===9){
  const {w,b,h}=r,F=b-9-r.t;
  if(w>=8&&F>20)continue;
  if(w===9&&b===28){if(h!==47||r.t!==0)throw Error("ordinary");continue;}
  const k=w===7?20:F;
  if(k!==19&&k!==20)throw Error("nine-parent shape");
  for(let m=0;m<512;m++)if(m.toString(2).replaceAll("0","").length===w)
  for(let i=0;i<(k===19?20:1);i++)
 {const budget=117-h-k-(w===7&&b===29?3:0);const v=board(m,k===19?K.filter((_,j)=>i!==j):K,budget,9)[0];if(v<=0){if(w!==9||m!==511||k!==19||h<48||budget>50)throw Error("unexpected residual");residual++;}}
}
if(residual!==100)throw Error("residual count "+residual);
const mixed=scans(117);
if(Object.keys(mixed).length!==8||Object.values(mixed).some(([v])=>v<=0))throw Error(JSON.stringify(mixed));

```
