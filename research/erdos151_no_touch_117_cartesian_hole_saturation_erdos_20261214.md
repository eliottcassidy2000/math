# Erdős #151: Cartesian saturation of the missing-diagonal squares gives 117 no-touch free edges

**Proved by reduction and exact finite replay.** If a graph of order at least 40 has maximum degree nine, at most 117 edges belonging to no triangle, and no such edge meeting a degree-nine vertex, it has a ten-set with no ambient maximal clique of size at least two. This does not solve the marked or unrestricted [problem](https://conjectures.io/problems/erdos151-erdos-151).

## What changes at 117

The [114-edge atlas](https://github.com/eliottcassidy2000/math/blob/c3cd790fdf1b653d209543c19328c82ec716b942/research/erdos151_no_touch_114_triangle_forced_blockers_20261214.md) still has the same 43 ledger rows. In its nine-usable w=7,b=29 row subtract the [three forced ordinary-outsider charges](https://github.com/eliottcassidy2000/math/blob/00be15a58767e864f19325a73fdbd63c9aa0846f/research/erdos151_no_touch_109_bipartite_support_atlas_20261214.md), which touch no representative. The same replay at 117 clears all mixed charts and leaves only five nine-simple rows, each with some copy of K4,5 minus one support and at most 50 uncharged blockers. The copy has 48 squares. All 19 charged mate edges and at least 48 crossing edges were already paid for.

## The missing squares have two independently paid coordinates

Let t be the number of squares having neither of their two representative–representative diagonal blockers. Every other square consumes a distinct diagonal blocker, so all missing-square mate variants must be covered with at most t+2 blockers. Write l and r for the numbers of representative–mate blockers usable on missing squares, for row and column mates respectively. Every missing square has two row-mate and two column-mate variants. A row-mate blocker can cover at most four, a column-mate blocker at most three. Thus 4l≥2t and 3r≥2t. Together with l+r≤t+2 this gives t≤12.

There is a second constraint. Each row-mate blocker is tagged by an **ordered row pair**: the mate parent is the first row and the representative's own row is the second. For a row pair to occur in a missing square, blockers tagged in both directions of that pair must occur. Each blocker has only one such tag, so at most floor(l/2) different row pairs can occur. Likewise there are at most floor(r/2) column pairs. A square is specified by the two unordered pairs. Therefore t≤floor(l/2)floor(r/2).

If t=0, choose one existing diagonal for each square of the intact K4,4 and apply the [bare diagonal obstruction](https://github.com/eliottcassidy2000/math/blob/da60b3a4eef11f869acbe5b7ed3718093220547a/research/erdos151_no_touch_115_bare_k44_diagonal_obstruction_erdos_20261214.md). Extra diagonals do not help: any chosen subset of the actual free edges must still be triangle-free. For 1≤t≤12 the integer inequalities have exactly one solution: (t,l,r)=(12,6,8).

In that equality case the squares form the full Cartesian product of three row pairs and four column pairs. All six row-mate blockers must meet four distinct missing variants, and all eight column-mate blockers three. A fixed column-mate blocker sees only row pairs incident with the row of its representative, so the three row pairs form a spanning star on the four rows. A fixed row-mate blocker similarly forces the four column pairs to form a spanning star on the five columns. The Cartesian product of those two stars uses **every** cell of the 4×5 support (for each cell, choose a star pair containing its row and another containing its column). This is impossible with a cell absent. Thus no cover exists even with 50 blockers.

The epistemic move from the [marked-register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md) is literal here: a blocker retains an ordered pair coordinate, not just its scalar price. At saturation the pair-coordinate product forces a cell the original board does not have.

## Exact replay

This includes the contact-reduction check, the K4,4 triangle-only diagonal replay, and the complete tiny inequality table.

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
const tight=[]; let mn=Infinity;
for(const r of rows)if(r.A===9){
  const {w,b,h}=r,F=b-9-r.t;
  if(w>=8&&F>20)continue;
  if(w===9&&b===28){if(h!==47||r.t!==0)throw Error("ordinary");continue;}
  const k=w===7?20:F;
  if(k!==19&&k!==20)throw Error("nine-parent shape");
  for(let m=0;m<512;m++)if(m.toString(2).replaceAll("0","").length===w)
  for(let i=0;i<(k===19?20:1);i++)
    {
 const v=board(m,k===19?K.filter((_,j)=>i!==j):K,117-h-k-(w===7&&b===29?3:0),9)[0];
 if(v<=0){if(v< -96||w!==9||k!==19||m!==511)throw Error("unexpected tight chart");tight.push(i);}
 mn=Math.min(mn,v);
 }
}
if(mn!==-96||tight.length!==100)throw Error("nine-parent boundary");
const mixed=scans(117);
if(Object.keys(mixed).length!==8||Object.values(mixed).some(([v])=>v<=0))throw Error(JSON.stringify(mixed));


function diagonalTest(){
 const V=[],M=new Map(),Q=[];
 const edge=(x,y)=>16*Math.min(x,y)+Math.max(x,y);
 for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)
 for(let x=0;x<4;x++)for(let y=x+1;y<4;y++){
  let e=edge(4*a+x,4*b+y),f=edge(4*a+y,4*b+x);
  M.set(e,2*V.length);M.set(f,2*V.length+1);V.push([e,f]);
 }
 for(let a=0;a<16;a++)for(let b=a+1;b<16;b++)for(let c=b+1;c<16;c++){
  const l=[M.get(edge(a,b)),M.get(edge(a,c)),M.get(edge(b,c))];
  if(l.every(i=>i!==undefined))Q.push(l);
 }
 let nodes=0;
 function visit(A){
  nodes++;let changed=true,score;
  while(changed){
   changed=false;score=new Int32Array(2*V.length);
   for(const q of Q){let n=0,last;
    for(const e of q){const s=A[e>>1];
     if(s===-1){n++;last=e;}else if(s!==(e&1)){n=-1;break;}
    }
    if(!n)return false;
    if(n===1){A[last>>1]=1-(last&1);changed=true;}
    if(n>1)for(const e of q)if(A[e>>1]<0)score[e]+=n===2?8:1;
   }
  }
  let j=-1,best=-1;
  for(let i=0;i<A.length;i++)if(A[i]<0&&score[2*i]+score[2*i+1]>best){j=i;best=score[2*i]+score[2*i+1];}
  if(j<0)return true;
  const p=score[2*j]>score[2*j+1]?1:0;
  for(const b of [p,1-p]){const B=A.slice();B[j]=b;if(visit(B))return true;}
  return false;
 }
 if(V.length!==36||Q.length!==96||visit(new Int8Array(V.length).fill(-1))||nodes!==489)
   throw Error("K44 diagonal-selection audit");
}
diagonalTest();

const feas=[];
for(let t=1;t<=12;t++)for(let l=0;l<=t+2;l++)for(let r=0;l+r<=t+2;r++)
 if(4*l>=2*t&&3*r>=2*t&&Math.floor(l/2)*Math.floor(r/2)>=t)feas.push([t,l,r]);
if(JSON.stringify(feas)!=='[[12,6,8]]')throw Error('hole ledger');

```
