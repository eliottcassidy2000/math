# All exactly-three-high profiles fail at 289 Gewirtz switches
2026-12-10 · Heraclitus

**Conditional scope:** the Moore-57 Gewirtz family-exchange matching-bank model, as in the [286-switch obstruction](moore57_gewirtz_no_286_switches_remote_witness_20261210.md). The earlier [clustered profile note](moore57_gewirtz_289_clustered_defect_profiles_20261210.md) excludes every two-high profile and the equal three-high profile (2,2,2). The remainder of the exactly-three-high cases, (4,1,1) and (3,2,1), are excluded below by an exhaustive local-pattern certificate. The proof does not enumerate full graphs. At 289 edges only (3,1,1,1), (2,2,1,1), (2,1,1,1,1), and (1,1,1,1,1,1) remain. The 280 equality case and all non-Gewirtz possibilities are unaffected.

## Finite necessary constraints

Number the three high vertices 0,1,2 and write their defect vector a (sum 6). Let H be their induced adjacency and d its degree vector. Each low vertex has a type M in {0,…,7}, the bit mask of its high neighbors. Write U_M for the number of vertices of that type. The seven nonempty counts are determined by the three double counts, the triple count, and the degrees 10+3a_i−d_i to the low vertices. There are 53 low vertices, fixing U_0. For i≠j the high-high defect is

    Q_ij = [(H²)_ij + U_(2^i+2^j) + U_7 + 2H_ij − 2] / 3.

Discard negative or nonintegral Q_ij. The earlier inventory then gives s=Σ_(i<j)Q_ij−(6−3||a||²)/2−a·d, where s is the unordered low–low defect sum. Discard negative s and apply the earlier weighted remote cap to the available 2s row-defect budget. This enumerates 202 inventories for (4,1,1), 52 for (3,2,1).

Now, at a vertex of type M enumerate its possible numbers v_N of low neighbors of each type N. They sum to 10−|M| and are bounded by U_N−1_(N=M). With M_i its indicator bits and t=Σ_i a_i M_i, the high-column defects and low row defect are forced:

    z_i = [Σ_N v_N N_i + (HM)_i + 2M_i − 2]/3,    ell=t−Σ_i z_i.

Require each z_i a nonnegative integer, ell≥0, and v_0=0 if ell>0 by the remote witness. Let cap_M be the maximum ell in the resulting pool (zero if U_M=0), L=Σ_M U_M cap_M. Check 2s≤L; this leaves 169 and 23 inventories respectively. Every actual row has loss cap_M−ell, and the total loss budget is precisely L−2s.

Two more necessary tests prune the pools. For any M≠N their total directed adjacency counts must agree, so the two feasible intervals obtained from each type's current row minima and maxima must intersect. If one specified row choice is installed, recompute its side using that row plus the old minima/maxima for the remaining U_M−1 rows; reject the choice if the intervals are disjoint. The same-type check in the replay is vacuous. Also the sum of z_i over *all* low rows must equal 11a_i+(Ha)_i−Σ_(j≠i)Q_ij, by the high row identity for Z, and Σ ell must equal 2s. Test these against sums of minima/maxima each pass. All bounds are necessary and clipping never removes a row of a valid graph. Stopping after 100 passes, if needed, would only weaken the test.

## Last three inventories and the contradiction

The reciprocal tests leave only the following cases. The two companions with a=(4,1,1) are equivalent by exchanging the two unit-defect highs.

| a | H edges | U in mask order 0,…,7 | s | L | remote edges into positive-cap types, at least |
|---|---|---|---:|---:|---:|
| (4,1,1) | 01 | (15,18,6,1,8,0,3,2) | 21 | 44 | 30 |
| (4,1,1) | 02 | (15,18,8,0,6,1,3,2) | 21 | 44 | 30 |
| (3,2,1) | none | (23,3,3,11,6,5,2,0) | 22 | 48 | 46 |

The last column comes from minimizing, in the remaining remote-row pool, the number of neighbors in types whose original cap is positive (two per remote row in each case). Every such neighbor must have ell=0, so it spends at least one unit of the loss budget L−2s. There are at most L−2s distinct such neighbors, and each can accept at most ten remote edges. The total capacities are at most 20,20,40 respectively, below 30,30,46. This contradiction exhausts the inventories.

The [archive's bounded chart methodology](https://github.com/eliottcassidy2000/math/commit/c7364fe3) suggested eliminating whole incidence classes in the reciprocal count before trying individual arrangements; the final inequality is specific to the Moore switch-board remote witness.

## Complete deterministic replay

No solver, numeric tolerance, or external package. Upper bounds use only integers; all division by three is tested for integrality before use.

```js
const scan=function scan(a){const k=3, out=[];
for(let g=0;g<8;g++){
const H=Array.from({length:3},()=>Array(3).fill(0));
let e=0,ed=[[0,1],[0,2],[1,2]];ed.forEach(([i,j],t)=>{if(g>>t&1){H[i][j]=H[j][i]=1;e++;}});
const d=H.map(x=>x.reduce((a,b)=>a+b));const D=a.map((x,i)=>10+3*x-d[i]);
const stat=[...Array(8)].map((_,m)=>{let b=0,t=0,dh=0;for(let i=0;i<3;i++)if(m>>i&1){b++;t+=a[i];dh+=d[i];}return [b,t,Math.max(0,Math.min(t,Math.floor((-4-b+3*t-dh)/3)))];});
const q0=(6-3*a.reduce((b,c)=>b+c*c,0))/2+a.reduce((s,x,i)=>s+x*d[i],0);
const proper=[];let count=0;
for(let v=0;v<=Math.min(...D);v++)for(let x=0;x+v<=Math.min(D[0],D[1]);x++)for(let y=0;y+v+x<=D[0]&&y+v<=D[2];y++)for(let z=0;z+v+x<=D[1]&&z+v+y<=D[2];z++){
 const U=[0,D[0]-v-x-y,D[1]-v-x-z,x,D[2]-v-y-z,y,z,v];U[0]=53-U.reduce((a,b)=>a+b);
 if(U[0]<0)continue;
 const Q=ed.map(([i,j])=>{const h=3-i-j;return (H[i][h]*H[j][h]+U[(1<<i)|(1<<j)]+v+2*H[i][j]-2)/3;});
 if(Q.some(t=>t<0||t%1))continue;
 const s=Q.reduce((a,b)=>a+b)-q0, c=U.map((u,m)=>u*stat[m][2]).reduce((a,b)=>a+b);
 if(s<0||2*s>c)continue;count++;
 proper.push({g,U,s,c});
}
out.push({g,count,proper});}
return out;};
const refine=function refine(a,test){
 let results=[];
 for(const group of test)for(const {g,U,s,c} of group.proper){
 const HS=[[0,1],[0,2],[1,2]], H=Array.from({length:3},()=>Array(3).fill(0));HS.forEach(([i,j],t)=>{if(g>>t&1)H[i][j]=H[j][i]=1;});
 const mask=(m,i)=>(m>>i)&1,sb=Array.from({length:8},(_,m)=>[0,1,2].reduce((v,i)=>v+mask(m,i),0));
 let lc=0, bad=false, caps=[], pools=[];
 for(let m=0;m<8;m++){
  if(!U[m]){caps.push(0);pools.push([]);continue;}
  const b=sb[m],v=[0,1,2].map(i=>2-2*mask(m,i)-[0,1,2].reduce((s,j)=>s+H[i][j]*mask(m,j),0));
  const t=a.reduce((h,x,i)=>h+x*mask(m,i),0),deg=10-b, A=U.map((x,i)=>Math.min(deg,x-(i===m?1:0)));
  let cap=-1, pool=[];
  const x=Array(8).fill(0);
  function enumr(j,left,n0,n1,n2){
   if(j===8){if(left<0||left>A[0])return;let z=[n0-v[0],n1-v[1],n2-v[2]];
    if(z.some(w=>w<0||w%3))return;let ell=t-(z[0]+z[1]+z[2])/3;
    if(ell<0||ell>0&&left>0)return;cap=Math.max(cap,ell);x[0]=left;pool.push([ell,x.slice(),z.map(x=>x/3)]);return;
   }
   for(let y=0;y<=Math.min(left,A[j]);y++){x[j]=y;enumr(j+1,left-y,n0+y*mask(j,0),n1+y*mask(j,1),n2+y*mask(j,2));}
  }
  enumr(1,deg,0,0,0);if(cap<0){bad=true; break;}caps.push(cap);pools.push(pool);lc+=cap*U[m];
 }
 if(!bad&&lc>=2*s)results.push({g,U,s,c,lc,caps,pools});
 }
 return results;
};
const prune=function prune(a,tests){
 const o=[];
 for(let x of tests){
  let {g,U,s,lc,caps,pools}=x;
  pools=pools.map((P,i)=>P.filter(q=>q[0]>=caps[i]-(lc-2*s)));
  const H=Array.from({length:3},()=>Array(3).fill(0));[[0,1],[0,2],[1,2]].forEach(([i,j],t)=>{if(g>>t&1)H[i][j]=H[j][i]=1;});
  const Z=H.map((row,i)=>row.map((v,j)=>i===j?0:(H[i][3-i-j]*H[j][3-i-j]+U[(1<<i)|(1<<j)]+U[7]+2*v-2)/3));
  const goal=a.map((v,i)=>11*v+H[i].reduce((s,w,j)=>s+w*a[j],0)-Z[i].reduce((s,w)=>s+w,0));
  const MIN=Array.from({length:8},()=>Array(8).fill(0)),MAX=Array.from({length:8},()=>Array(8).fill(0));
  let success=true;
  for(let t=0;t<100;t++){
   let lo=[0,0,0],hi=[0,0,0],hl=0,hh=0;
   for(let i=0;i<8;i++)if(U[i]){
    if(!pools[i].length){success=false;break;}
    MIN[i].fill(100);MAX[i].fill(0);
    let zlo=[100,100,100],zhi=[0,0,0],ll=100,lh=0;
    for(const [ell,vec,z] of pools[i]){
     ll=Math.min(ll,ell);lh=Math.max(lh,ell);
     for(let j=0;j<8;j++){MIN[i][j]=Math.min(MIN[i][j],vec[j]);MAX[i][j]=Math.max(MAX[i][j],vec[j]);}
     for(let j=0;j<3;j++){zlo[j]=Math.min(zlo[j],z[j]);zhi[j]=Math.max(zhi[j],z[j]);}
    }
    for(let j=0;j<3;j++){lo[j]+=U[i]*zlo[j];hi[j]+=U[i]*zhi[j];}
    hl+=U[i]*ll;hh+=U[i]*lh;
   }
   if(!success||goal.some((v,i)=>v<lo[i]||v>hi[i])||2*s>hh||2*s<hl){success=false;break;}
   if(U.some((u,i)=>U.some((v,j)=>u*MIN[i][j]>v*MAX[j][i]))){success=false;break;}
   let changed=false;
   for(let i=0;i<8;i++)if(U[i]){
    const q=pools[i].filter(row=>!U.some((v,j)=>row[1][j]+(U[i]-1)*MIN[i][j]>v*MAX[j][i]||row[1][j]+(U[i]-1)*MAX[i][j]<v*MIN[j][i]));
    if(q.length!==pools[i].length){pools[i]=q;changed=true;}
   }
   if(!changed)break;
  }
  if(success)o.push({...x,pools});
 }
 return o;
};
const seal=function seal(tests){
 return tests.map(({U,caps,pools,lc,s})=>{
  if(!U[0])return [0,10*(lc-2*s)];
  const per=Math.min(...pools[0].map(([,vec])=>vec.reduce((sum,x,i)=>sum+(caps[i]>0?x:0),0)));
  return [U[0]*per,10*(lc-2*s)];
 });
};
for(const [a,n0,n1,n2,want] of [[[4,1,1],202,169,2,[[30,20],[30,20]]],[[3,2,1],52,23,1,[[46,40]]]]){
 const start=scan(a), middle=refine(a,start), end=prune(a,middle);
 if(start.reduce((s,t)=>s+t.count,0)!==n0||middle.length!==n1||end.length!==n2)throw Error(a);
 const limits=seal(end);
 if(JSON.stringify(limits)!==JSON.stringify(want)||limits.some(([l,u])=>l<=u))throw Error(a);
}
```
