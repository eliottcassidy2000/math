# Both exactly-four-high profiles fail at 289 Gewirtz switches

2026-12-11. In the **conditional Moore-57 Gewirtz family-exchange matching-bank model**, the 289-switch profiles (3,1,1,1) and (2,2,1,1) are impossible. This extends the [three-high exclusion](moore57_gewirtz_289_three_high_pattern_reciprocity_20261210.md). The only profiles still possible at 289 are (2,1,1,1,1) and (1,1,1,1,1,1). Nothing here excludes 280, 292 or higher, or resolves the existence of a degree-57 Moore graph.

## Local intersection tax

Use the notation and identities from the earlier notes: B is the 56×56 adjacency matrix, the degree of vertex x is 10+3a_x, the defect vector a sums to 6, and

    Z=(B²+2B−8I−2J)/3,   Z1=12a+Ba,   [B,Z]=2(1aᵀ−a1ᵀ).

The symmetric matrix Z is nonnegative integral with diagonal a. Fix four high vertices, whose induced graph is H with degree vector d. The 52 low vertices have high-incidence types M⊆{0,1,2,3}; U_M is their count. For a low vertex x let v_N be the number of its low neighbors of type N, z_i=Z_(x,i) for high i, and ell=∑_(y low) Z_(x,y). Put t=∑_(i∈M)a_i. Then `ell=t−sum z_i`, and the row cap is the larger of zero and the integer part of `(-2−|M|+3t−sum_(i∈M)d_i)/3` (the earlier weighted remote cap at k=4). Also ell>0 implies v_0=0.

The extra constraint is that two distinct low vertices of types M,N already have c=|M∩N| common **high** neighbors. Their low-low defect is at least max(0,ceil((c−2)/3)) off an edge and at least ceil(c/3) on an edge, by the (x,y) entry of the defining equation. Thus the row must pay one base unit for every other vertex sharing three or four high neighbors, plus one extra unit for each adjacent vertex sharing one, two or four. For example a zero-defect low row can never be adjacent to a low vertex sharing any high neighbor.

## Finite census

Enumerate H up to permutations preserving a. Choose the counts of triple and quadruple types first. For each of six pair types, the high-high congruence selects one residue modulo 3 for its count; the four singletons and the remote count follow from degrees. Set Q_ij=Z_ij for distinct highs and s=∑_(i<j)Q_ij−(6−3||a||²)/2−a·d, the unordered low-low defect sum. Require s≥0 and the type caps to supply 2s.

For a possible ell at a row of type M, the intersection tax separates the low candidate neighbors into free and paid types. The row may use at most ell minus its base tax paid neighbors. First bound the total available neighbors and each high-incidence count using free/paid capacities; check that the resulting intervals for z can sum to t−ell. Then enumerate actual low-neighbor type vectors with those constraints and require the exact high counts

    3 z_i = sum_N v_N 1_(i∈N) + (HM)_i + 2 1_(i∈M) − 2.

Reciprocally cap each ordered type-pair incidence by what the other type can supply, as in the three-high note. In every pruning pass check the total of z_i over low rows against `11a_i+(Ha)_i−sum_(j ≠ i)Q_ij`, and total ell against 2s. The census is:

| defect profile | inventory caps | free/paid bounds | exact local pools | reciprocal constraints |
|---|---:|---:|---:|---:|
| (3,1,1,1) | 103403 | 1931 | 100 | 3 |
| (2,2,1,1) | 99667 | 1420 | 60 | 0 |

The three survivors are equivalent by permuting the unit-defect highs. Take high 0 as the center of a star on the four highs. There are 6 remote lows, 16 lows seeing only 0, singleton counts 10,7,7 at the other three highs, and pair counts 1,1,4 on those three highs (the four is opposite the singleton count 10). There are no other types. The low-low defect sum is s=4, and only the 16 lows of type {0} can have ell>0, with cap one. Thus their four positive-Z low-low pairs form a matching, covering eight of those lows.

## The final commutator obstruction

Any low x of type {0} has z_0(x)=0: the high-column identity gives 3z_0 equal to the number of its low neighbors of type {0}, and each of those adjacencies costs a unit of intersection tax, so this number is at most ell≤1. Choose x of that type with ell=0. For each low y whose type M lies in the other three highs, ell(y)=0. The low-low commutator entry vanishes and reduces to

    z_0(y) = sum_(i∈M) z_i(x).

All three pair types occur and have z_0(y)≤2. The three unit-high coordinates of x are nonnegative and sum to three, hence each equals one. It follows that z_0(y)=|M| for every singleton or pair low y on the three unit highs.

Now choose a positive-ell low x with its unique low defect mate x'. In the same commutator calculation the only additional term is Z_(x,x')B_(x',y), so

    B_(x',y) = |M| − sum_(i∈M) z_i(x).

For each of the three singleton types this forces z_i(x)≤1. Their sum is 3−ell(x)=2, so exactly one coordinate i is missing. Vertex x' must then be adjacent to **every** low y whose type on the unit highs contains i. There are 12 such vertices for each i (10+1+1, 7+1+4, or 7+1+4). But x' sees high 0 and has low degree nine. This contradiction closes both four-high profiles.

## Integer replay

The code enumerates incidence counts and row profiles, not full graphs. Every cutoff is a necessary condition. The row-vector pass also retains the earlier remote capacity test, which does not further shrink these three survivors.

```js
function scan(a,outlimit=100000){
const k=4, E=[];for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)E.push([i,j]);
const masks=Array.from({length:16},(_,m)=>Array.from({length:4},(_,i)=>i).filter(i=>m>>i&1));
const permutations=[];for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let l=0;l<4;l++)for(let m=0;m<4;m++){const p=[i,j,l,m];if(new Set(p).size===4&&p.every((q,r)=>a[q]===a[r]))permutations.push(p);}
const allowed=[];let tested=0,counts={cap:0,s:0,remote:0};
for(let g=0;g<64;g++){
 const H=Array.from({length:4},()=>Array(4).fill(0));
 for(let z=0;z<6;z++)if(g>>z&1){let [i,j]=E[z];H[i][j]=H[j][i]=1;}
 if(permutations.some(p=>E.reduce((s,[i,j],z)=>s+(H[p[i]][p[j]]<<z),0)<g))continue;
 const d=H.map(x=>x.reduce((s,y)=>s+y,0)),D=a.map((x,i)=>10+3*x-d[i]);
 const cap=masks.map(S=>Math.max(0,Math.floor((-2-S.length+S.reduce((s,i)=>s+3*a[i]-d[i],0))/3)));
 const q0=(6-3*a.reduce((s,x)=>s+x*x,0))/2+a.reduce((s,x,i)=>s+x*d[i],0);
 const offset=E.map(([i,j])=>H[i].reduce((s,x,l)=>s+x*H[j][l],0)+2*H[i][j]-2);
 const U=new Int16Array(16),B=D.slice(),Q=new Int16Array(6),T=[15,7,11,13,14];
 const poss=E.map(([i,j])=>T.filter(m=>(m>>i&1)&&(m>>j&1)));
 function multis(idx){
  if(idx===5){const base=poss.map(L=>L.reduce((s,m)=>s+U[m],0));const initial=base.map((v,z)=>(3-((v+offset[z])%3+3)%3)%3);
  function pairs(y,S,amount,sc){
   if(y===6){tested++;const l=52-(amount+B.reduce((v,w)=>v+w,0));if(l<0)return;
    let c=sc;for(let i=0;i<4;i++)c+=B[i]*cap[1<<i];const s=S-q0;if(s<0){counts.s++;return;}if(2*s>c){counts.cap++;return;}
    U[0]=l;for(let i=0;i<4;i++)U[1<<i]=B[i];
    const crowd=U.reduce((t,v,m)=>t+v*masks[m].length,0);
    if(8*l>U.reduce((t,v,m)=>t+v*(10-masks[m].length)*masks[m].length,0)){counts.remote++;return;}
    if(allowed.length<outlimit)allowed.push([g,Array.from(U),s,c]);return;
   }
   const [i,j]=E[y],m=(1<<i)|(1<<j);
   for(let x=initial[y];x<=Math.min(B[i],B[j]);x+=3){const q=(base[y]+x+offset[y])/3;if(q<0)continue;
    U[m]=x;B[i]-=x;B[j]-=x;pairs(y+1,S+q,amount+x,sc+x*cap[m]);B[i]+=x;B[j]+=x;
   }
  }
  pairs(0,0,T.reduce((s,m)=>s+U[m],0),T.reduce((s,m)=>s+U[m]*cap[m],0));return;
 }
 const m=T[idx],L=masks[m],n=Math.min(...L.map(i=>B[i]));
 for(let x=0;x<=n;x++){U[m]=x;for(const i of L)B[i]-=x;multis(idx+1);for(const i of L)B[i]+=x;}
 }
 multis(0);
}
return {tested,counts,allowed};
}
function cheap(a, src){
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], pop=Array.from({length:16},(_,i)=>i.toString(2).replace(/0/g,"").length), kept=[], hm=[];
 for(let g=0;g<64;g++){const H=Array.from({length:4},()=>Array(4).fill(0));E.forEach(([i,j],t)=>{H[i][j]=H[j][i]=(g>>t)&1;});const d=H.map(row=>row.reduce((s,x)=>s+x,0));hm[g]=Array.from({length:16},(_,m)=>{const t=a.reduce((s,x,i)=>s+x*((m>>i)&1),0), cap=Math.max(0,Math.floor((-2-pop[m]+3*t-d.reduce((s,x,i)=>s+x*((m>>i)&1),0))/3));const r=H.map((row,i)=>2-2*((m>>i)&1)-row.reduce((s,x,j)=>s+x*((m>>j)&1),0));return {t,cap,r};});}
 for(const row of src){const [g,U,s,c]=row;let L=0, bad=false,caps=[];
 for(let m=0;m<16;m++){if(!U[m]){caps.push(0);continue;}const {t,cap,r}=hm[g][m], deg=10-pop[m];
   const A=U.map((u,n)=>u-(m===n?1:0)),base=A.reduce((z,u,n)=>z+(pop[m&n]>=3?u:0),0);
   let max=-1;
   for(let l=cap;l>=base;l--){
    let free=0,paid=0, b=[0,0,0,0],p=[0,0,0,0];
    for(let n=0;n<16;n++){if(l&&n===0)continue;const u=A[n];if(!u)continue;
     const common=pop[m&n],pay=(common===1||common===2||common===4);
     if(pay){paid+=u;for(let i=0;i<4;i++)if(n>>i&1)p[i]+=u;}else{free+=u;for(let i=0;i<4;i++)if(n>>i&1)b[i]+=u;}
    }
    const extra=l-base;if(free+Math.min(paid,extra)<deg)continue;
    let min=0,maxz=0;
    for(let i=0;i<4;i++){const maxn=Math.min(deg,b[i]+Math.min(extra,p[i])),minn=Math.max(0,deg-(free-b[i]+Math.min(extra,paid-p[i])));
     const low=Math.max(0,Math.ceil((minn-r[i])/3)),hi=Math.floor((maxn-r[i])/3);
     if(low>hi){maxz=-100;break;}min+=low;maxz+=hi;
    }
    if(min<=t-l&&t-l<=maxz){max=l;break;}
   }
   if(max<0){bad=true;break;}caps.push(max);L+=max*U[m];
 }
 if(!bad&&L>=2*s)kept.push([...row,L,caps]);
 }
 return kept;
}
function deep(a,src){
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], pop=Array.from({length:16},(_,i)=>i.toString(2).replace(/0/g,"").length), kept=[];
let afterpool=0, afterrec=0;
for(const row of src){
 let [g,U,s,oldc,c,caps]=row;const loss=c-2*s;
 const H=Array.from({length:4},()=>Array(4).fill(0));E.forEach(([i,j],t)=>{H[i][j]=H[j][i]=(g>>t)&1;});
 const Z=E.map(([i,j])=>(H[i].reduce((w,x,l)=>w+x*H[j][l],0)+2*H[i][j]-2+U.reduce((w,x,n)=>w+(n>>i&1)*(n>>j&1)*x,0))/3);
 const goal=H.map((row,i)=>11*a[i]+row.reduce((s,x,j)=>s+x*a[j],0)-E.reduce((v,[j,l],p)=>v+(j===i||l===i?Z[p]:0),0));
 let pools=Array.from({length:16},()=>[]), bad=false, fresh=0,actual=[];
 for(let m=0;m<16;m++){if(!U[m]){actual.push(0);continue;}
 const t=a.reduce((s,x,i)=>s+x*((m>>i)&1),0), deg=10-pop[m];
 const r=H.map((row,i)=>2-2*((m>>i)&1)-row.reduce((s,x,j)=>s+x*((m>>j)&1),0));
 const base=U.reduce((v,u,n)=>v+(pop[m&n]>=3?u-(n===m?1:0):0),0);
 const word=new Uint8Array(16);
 let best=-1;
 for(let ell=Math.max(base,caps[m]-loss);ell<=caps[m];ell++){
  const need=r.reduce((s,x)=>s+x,0)+3*(t-ell);
  const T=[];for(let n=0;n<16;n++){const u=U[n]-(m===n?1:0);if(!u||ell&&n===0)continue;
   const common=pop[m&n], pay=+(common===1||common===2||common===4);
   if(pay&&ell===base)continue;T.push([n,u,pay]);}
  T.sort((x,y)=>pop[y[0]]-pop[x[0]]);
  const tot=Array(T.length+1).fill(0), sf=Array(T.length+1).fill(0), minV=Array(T.length+1).fill(0);
  for(let j=T.length;j--;){tot[j]=tot[j+1]+T[j][1];sf[j]=sf[j+1]+(!T[j][2]?T[j][1]:0);minV[j]=pop[T.at(-1)[0]];}
  function dfs(j,left,pay,remain,n0,n1,n2,n3){
   if(!left){if(remain)return;const w=[n0-r[0],n1-r[1],n2-r[2],n3-r[3]];if(w.some(x=>x<0||x%3))return;
    pools[m].push([ell,Array.from(word),w.map(x=>x/3)]);best=ell;return;}
   if(j===T.length||left>tot[j]||left>sf[j]+pay||left*pop[T[j][0]]<remain||left*minV[j]>remain)return;
   const [n,u,p]=T[j],mx=Math.min(u,left,p?pay:99);for(let v=Math.max(0,left-tot[j+1]);v<=mx;v++){word[n]=v;dfs(j+1,left-v,pay-v*p,remain-v*pop[n],n0+v*(n&1),n1+v*((n>>1)&1),n2+v*((n>>2)&1),n3+v*((n>>3)&1));}word[n]=0;
  }
  dfs(0,deg,ell-base,need,0,0,0,0);
 }
 if(best<0){bad=true;break;}fresh+=U[m]*best;actual.push(best);
 }
 if(bad||fresh<2*s)continue;afterpool++;
 const lost=fresh-2*s;
 pools=pools.map((P,i)=>P.filter(x=>x[0]>=actual[i]-lost));
 const L=Array.from({length:16},()=>Array(16).fill(0)), R=Array.from({length:16},()=>Array(16).fill(0));let ok=true;
 for(let step=0;step<100;step++){
  let lo=[0,0,0,0],hi=[0,0,0,0],lowell=0,hiell=0;
  for(let i=0;i<16;i++)if(U[i]){
   if(!pools[i].length){ok=false;break;}
   L[i].fill(100);R[i].fill(0);
   let u=[100,100,100,100],v=[0,0,0,0],le=100,he=0;
   for(const [ell,n,z] of pools[i]){
    le=Math.min(le,ell);he=Math.max(he,ell);
    for(let j=0;j<16;j++){L[i][j]=Math.min(L[i][j],n[j]);R[i][j]=Math.max(R[i][j],n[j]);}
    for(let j=0;j<4;j++){u[j]=Math.min(u[j],z[j]);v[j]=Math.max(v[j],z[j]);}
   }
   for(let j=0;j<4;j++){lo[j]+=U[i]*u[j];hi[j]+=U[i]*v[j];}
   lowell+=U[i]*le;hiell+=U[i]*he;
  }
  if(!ok||2*s<lowell||2*s>hiell||goal.some((w,i)=>w<lo[i]||w>hi[i])){ok=false;break;}
  if(U.some((u,i)=>U.some((v,j)=>u*L[i][j]>v*R[j][i]))){ok=false;break;}
  let change=false;
  for(let i=0;i<16;i++)if(U[i]){
   const p=pools[i].filter(([,n])=>!U.some((v,j)=>n[j]+(U[i]-1)*L[i][j]>v*R[j][i]||n[j]+(U[i]-1)*R[i][j]<v*L[j][i]));
   if(p.length!==pools[i].length){pools[i]=p;change=true;}
  }
  if(!change)break;
 }
 if(!ok)continue;afterrec++;
 if(U[0]){
  const min=pools[0].reduce((w,[,n])=>Math.min(w,n.reduce((s,v,j)=>s+(actual[j]>0?v:0),0)),100);
  if(U[0]*min>10*lost)continue;
 }
 kept.push({g,U,s,fresh,actual,pools});
}
return {kept,afterpool,afterrec};}
for (const [a,want] of [
  [[3,1,1,1],[103403,1931,100,3]],
  [[2,2,1,1],[99667,1420,60,0]]
]){
  const S=scan(a,200000).allowed, C=cheap(a,S), R=deep(a,C);
  const got=[S.length,C.length,R.afterpool,R.afterrec];
  if(JSON.stringify(got)!==JSON.stringify(want))throw Error([a,got]);
  if(R.kept.length!==want[3])throw Error(a);
  for(const {g,U,s,actual} of R.kept){
    const u=U[2]===10?2:U[4]===10?4:8;
    if(g!==7||U[0]!==6||U[1]!==16||s!==4||
       [2,4,8].some(m=>U[m]!==((m===u)?10:7))||
       [6,10,12].some(m=>U[m]!==((m&u)?1:4))||
       U.some((v,m)=>![0,1,2,4,8,6,10,12].includes(m)&&v)||
       actual.some((v,m)=>v!==(m===1?1:0)))throw Error(U);
  }
}
```
