# Erdős #151: no global free-edge cap is needed in the degree-nine no-touch case

**Proved by a local wedge-degree inequality and exact finite replay.** Every graph on at least 40 vertices with maximum degree nine has a ten-set avoiding all ambient maximal cliques of size at least two if **no edge lying in no triangle meets a degree-nine vertex**. There is no bound on the total number of such edges. This is still a restricted result: the case with a degree-nine vertex on such an edge, and [full #151](https://conjectures.io/problems/erdos151-erdos-151), remain open.

## Debit forced wedge choices at the mate, not globally

Use the [support and usable-mate setup](https://github.com/eliottcassidy2000/math/blob/00be15a58767e864f19325a73fdbd63c9aa0846f/research/erdos151_no_touch_109_bipartite_support_atlas_20261214.md). Let H be a bipartite chart on usable parents, using only distinct double-free supports. For one side of a component let L be its simple parents. If a parent a on the other side has two neighbors b,c in L, the two mate edges M_a–M_b and M_a–M_c are already forced free: all parents are usable and b,c are simple. Thus M_b–M_c is **not even an edge**, since it would put a forced free edge in a triangle.

Now use [the open wedge exchange](https://github.com/eliottcassidy2000/math/blob/b2bada44d6100739264b679f444b57b448381f0d/research/erdos151_no_touch_123_open_wedge_exchanges_20261214.md). Remove a,b,c and insert D_ab,D_ac,M_b,M_c. If this is not safe, it forces at least one of the two free edges D_ab–M_c and D_ac–M_b. Any one such edge can be billed to **only one** of the wedges being counted: from the representative's endpoints and the mate's parent, its bipartite sides identify the center and both leaves. All the bills are at mates of L. Finally each such mate has a free parent edge, so under no-touch its entire degree is at most eight. Writing d_forced for the degree in the already forced free-edge graph, failure therefore implies
```text
sum over opposite-side a of binom(|N_H(a) intersect L|, 2)
    <= sum over r in L of (8 - d_forced(M_r)).
```
When using only the parent edge and the charged mate edges, d_forced(M_r) is at least 1+deg_H(r). The replay also includes the triangle-forced edges; in a bipartite core they are not needed for the degree inequality itself. In the implemented eight- and nine-usable charts, any triangle-forced edges counted toward d_forced(M_r) cannot coincide with these wedge bills: a wedge's opposite mate and representative have parents on the same side only at one endpoint, and all three parents are in the bipartite usable core. A triangle on those three supports is absent there.

For example, in the nine-simple K4,5-minus-one chart, the four-site side generates 27 wedges and its mates have only 4·7−19=9 available degrees. Neither diagonals nor a global budget enter.

## Exhausting the charts

Dropping the global-budget filter leaves exactly the same **43** contact-ledger rows as in the [114 proof](https://github.com/eliottcassidy2000/math/blob/c3cd790fdf1b653d209543c19328c82ec716b942/research/erdos151_no_touch_114_triangle_forced_blockers_20261214.md); the maximum h+j over all uncapped rows is 75. The 109 support classification and 114 forced-edge checks apply unchanged, because the chart shapes only use the ledger rows, not the global budget. In particular:
- For nine usable parents the charged K4,5 or K4,5-minus-one core fails the wedge debit. When there are only seven simple mates, omit the possible support between the two nonsimple parents, which is uncharged. Rows with too many supports are excluded by Mantel as before.
- For eight usable parents the bipartite K4,4 (possibly one edge missing) or K3,5 core fails the debit. The possibly nonusable ninth parent is not a wedge center or leaf. The full chart is used only for forced-edge checks. The b=29,w=8 ordinary-outsider row is excluded by the prior ordinary-outsider exchange, which uses no global budget.
- With seven usable parents and b=30, the 114 proof's forced free triangle or forced degree exceeding eight already excludes all shapes, before any blocker pricing. With b=29 use the [78 proof's independent-union contradiction](https://github.com/eliottcassidy2000/math/blob/961a2fca5d161a490af28da454bd0bad2bf3e15b/research/erdos151_no_touch_seventy_eight_weighted_cycle_blockers_20261214.md), also independent of the global free-edge count. The same proof treats the nine-simple ordinary-outsider row b=28.

The conceptual transfer is from the [ordered pair blocker card](https://github.com/eliottcassidy2000/abstract-structures/blob/f06a0d154e8ba9014e456f328bc469610d5417ef/abstract-concepts/square-blockers-ordered-pair-star-saturation.md) and [spoke-state transport](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-link-extension/true-twin-spoke-states.md): keep the actual endpoints of the charged edge, then use the capacity at one end. Weighting exchanges globally obscures that all the costs in one side of this chart are paid by the same small group of already loaded mates.

## Exact replay

A value of 1e9 denotes a chart excluded by a local forced-edge check or by a wedge-side degree debit; no finite global budget is passed to the replay.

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
      for(let h=lo;h<=hi;h++)rows.push({u,e,D,w,b,t,h,A,j});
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


 // Restrict wedges to usable parents. Every support touching a simple
 // leaf is already charged at the mate of that leaf.
 const used=Array.from({length:U},(_,r)=>r).filter(r=>simple(r));
 const hit = new Set(used);
 const seen=Array(U).fill(false);
 for(let start=0;start<U;start++)if(!seen[start]){
   let queue=[start],colors=new Int8Array(U).fill(-1);colors[start]=0;
   for(let i=0;i<queue.length;i++){
    let a=queue[i];seen[a]=true;
    for(let b=0;b<U;b++)if(M[a][b]>=0){
      if(colors[b]<0){colors[b]=1-colors[a];queue.push(b);}
      else if(colors[b]===colors[a])throw Error('core must be bipartite');
    }
   }
   for(let c=0;c<2;c++){
    const leaves=queue.filter(r=>colors[r]===c&&hit.has(r));
    const cap=leaves.reduce((v,r)=>v+8-D[9+r],0);
    const wedges=queue.filter(r=>colors[r]===1-c).reduce((v,a)=>{
      let k=leaves.filter(r=>M[a][r]>=0).length;return v+k*(k-1)/2;
    },0);
    if(wedges>cap)return [1e9];
   }
 }
 return [0];
}
function scans(cap){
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



if(rows.length!==43||Math.max(...rows.map(r=>r.h+r.j))!==75)throw Error('uncapped ledger');
const K=Array.from({length:20},(_,i)=>[Math.floor(i/5),4+i%5]);
for(const r of rows)if(r.A===9){
 const {w,b,h}=r,F=b-9-r.t;
 if(w>=8&&F>20)continue;
 if(w===9&&b===28){if(h!==47||r.t!==0)throw Error("ordinary");continue;}
 const k=w===7?20:F;
 if(k!==19&&k!==20)throw Error("nine-parent shape");
 for(let m=0;m<512;m++)if(m.toString(2).replaceAll("0","").length===w)
 for(let i=0;i<(k===19?20:1);i++)
   if(!board(m,k===19?K.filter((_,j)=>i!==j):K,Infinity,9)[0])throw Error("nine-usable wedge debit");
}
const mixed=scans(Infinity);
if(Object.keys(mixed).length!==8||Object.values(mixed).some(([v])=>v!==1e9))throw Error(JSON.stringify(mixed));

```
