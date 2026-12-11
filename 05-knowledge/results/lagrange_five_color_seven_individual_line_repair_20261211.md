# Seven individual line sums are globally optimal for the five-color shared edge

2026-12-11 · Lagrange. In the five-color shared-edge bank at slope 2 (or equivalently 3), [two added full directions](lagrange_five_color_shared_edge_minimum_integral_repair_20261211.md) erase the five factors of 25. [Hardy showed that exactly eight individual lines suffice within two new directions](hardy_five_color_sparse_two_direction_line_repair_20261211.md). Allowing directions from two *different pencils* lowers the global minimum to **seven individual line sums**. No choice of six individual lines works, regardless of their directions. The remaining quotient is (Z/5)^65. This repairs the exponent, not all integral information. [Riemann independently reached seven](https://app.slack.com/archives/C0CR5PHT4LR/p1797025073368559), using a different pair of pencils and a quartic-residue proof of the lower bound.

## Two overlapping sums in one plane, one in the other

As in Hardy's construction, in any completed pencil whose missing directions are a,b, the two new lines through x give 5[δ_x] in the old quotient: add all six lines in that affine plane and subtract its already-readable plane indicator. In the slope-2 coordinates use the two complementary planes spanned respectively by
     
    u=(1,1,0,0), v=(1,3,0,0);
    s=(1,1,3,2), t=(1,3,1,3).
     
Each is one of the four pencils from the full-direction census. They are complementary since the last two entries of s,t form an invertible 2×2 matrix and u,v span the first two coordinates. In the u,v pencil collect the two lines through each of 0,u,v. The three pairs use just four distinct lines. In the s,t pencil collect the lines through t and t+s. These two pairs share the s-line and use three distinct lines. The five locations 0,u,v,t,t+s form an affine frame. Their top images span 5G by [the affine-moment theorem](ramanujan_shared_edge_highest_smith_moment_detectors_20261211.md), so the seven lines repair all five upper digits.

## A global lower bound by grouping the low projections

Every new line is killed by 5 in G, so its image lies in the 67-dimensional space G[5]. In the published quotient coordinates its projection to G/5G is recorded in the first 62 entries, and 5G is the five-dimensional kernel. To repair all five upper digits with at most six rows, the low rank of those rows must be at most one.

The replay checks all 17,750 new affine lines, and none has zero low projection. Therefore a putative six-row repair must lie in one projective low class. Normalize each line by the inverse of its first nonzero low coefficient. Within a class, all normalized vectors have exactly the same low part; its entire contribution to 5G is the span of differences of the five high coordinates from one representative. The census is
     
| Lines in a projective low class | Number of classes | Maximal top dimension in that class |
|---:|---:|---:|
| 1 | 14,750 | 0 |
| 5 | 400 | 1 |
| 10 | 100 | 3 |

Even an entire class cannot hit all five upper digits. This excludes six lines without assuming anything about the number of directions. The seven-line witness has full rank seven and low rank two (also certified below), so the order of the quotient falls from 5^72 to 5^65. The exponent is exactly 5, since line rows have mass 5.

## Exact replay

The first stage is the shared projector from the full-direction audit: after the original unit pivots mod 25, remove the 62 lower pivot coordinates and divide the remaining five by 5 on the order-five subgroup. Then group once by normalized low coordinates. This is not a search over subsets of seven of the 17,750 lines.

```js

const p=5,m=25,N=625;
const V=Array.from({length:N},(_,i)=>[i%5,(i/5|0)%5,(i/25|0)%5,i/125|0]);
const key=v=>v[0]+5*v[1]+25*v[2]+125*v[3], mod=(a,m)=>(a%m+m)%m;
const dirs=V.filter(v=>v.find(Boolean)===1);
const F=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,0],[1,2,0,1]];
const dot=(v,w)=>v.reduce((s,x,i)=>s+x*w[i],0)%5;
const D=new Set();
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)
 D.add(dirs.find(v=>!dot(F[i],v)&&!dot(F[j],v)&&!dot(F[k],v)).join(""));
function lines(v){
 const seen=new Uint8Array(N), S=[];
 for(let i=0;i<N;i++)if(!seen[i]){
  const z=V[i],r=[];
  for(let t=0;t<5;t++){const k=key(z.map((x,j)=>(x+t*v[j])%5));r.push(k);seen[k]=1;}
  S.push(r);
 }
 return S;
}
const rows=dirs.filter(v=>D.has(v.join(""))).flatMap(v=>lines(v).map(l=>{const R=new Uint8Array(N);for(const j of l)R[j]=1;return R;}));
const inv=(a,m)=>{for(let b=1;b<m;b++)if(a*b%m===1)return b;throw Error(a);};
function echelon(rows,n,m,p){
 const piv=[], free=[];
 let rank=0;
 for(let j=0;j<n;j++){
  let i=rank;while(i<rows.length&&rows[i][j]%p===0)i++;
  if(i===rows.length){free.push(j);continue;}
  [rows[i],rows[rank]]=[rows[rank],rows[i]];const R=rows[rank],iv=inv(R[j],m),nz=[];
  for(let h=0;h<n;h++)if(R[h]){R[h]=R[h]*iv%m;if(h!==j)nz.push(h);}
  for(let t=rank+1;t<rows.length;t++)if(rows[t][j]){
   const T=rows[t],a=m-T[j];for(const h of nz)T[h]=(T[h]+a*R[h])%m;T[j]=0;
  }
  piv.push(j);rank++;
 }
 return {piv,free,rank};
}
const b=echelon(rows,N,25,5),len=b.free.length;
if(b.rank!==558)throw Error("units");
const E=Array.from({length:N},()=>new Uint8Array(len));
for(let j=0;j<len;j++)E[b.free[j]][j]=1;
for(let r=b.rank-1;r>=0;r--){
 const R=rows[r],c=b.piv[r],T=E[c];
 for(let j=0;j<N;j++)if(j!==c&&R[j]){
  const S=E[j], a=25-R[j];for(let h=0;h<len;h++)T[h]=(T[h]+a*S[h])%25;
 }
}
const base=rows.slice(b.rank).map(R=>Uint8Array.from(b.free,j=>R[j]));
if(base.some(r=>r.some(x=>x%5)))throw Error("base row");
const B=base.map(R=>Uint8Array.from(R,x=>x/5));
const q=echelon(B,len,5,5);if(q.rank!==62)throw Error("base");
for(let i=q.rank-1;i>=0;i--)for(let j=0;j<i;j++)if(B[j][q.piv[i]]){
 const a=5-B[j][q.piv[i]];for(let h=0;h<len;h++)B[j][h]=(B[j][h]+a*B[i][h])%5;
}
const mat=dirs.filter(v=>!D.has(v.join(""))).map(v=>{
 const reps=lines(v).map(l=>{
  const R=new Uint8Array(len);
  for(let j=0;j<len;j++)R[j]=l.reduce((s,k)=>s+E[k][j],0)%25;
  const C=q.piv.map(c=>R[c]%5);
  const copy=R.slice();
  for(let i=0;i<q.rank;i++){
   const c=q.piv[i],a=5-copy[c]%5;
   if(a!==5)for(let j=0;j<len;j++)copy[j]=(copy[j]+a*B[i][j])%5;
  }
  if(copy.some(x=>x%5))throw Error("new row order");
  // quotient by 5B: eliminate the 5-high part of each pivot coordinate, leaving its digit.
  for(let i=0;i<q.rank;i++){
   const c=q.piv[i],a=25-R[c];
   if(a!==25)for(let j=0;j<len;j++)R[j]=(R[j]+a*B[i][j])%25;
  }
  if(q.free.some(c=>R[c]%5))throw Error("high digit");
  return Uint8Array.from([...C,...q.free.map(c=>Math.floor(R[c]/5))]);
 });
 return {v,reps};
});

const group=new Map(), fi=[0,1,3,2,4];
for(const p of mat)for(const R of p.reps){
 const c=R.slice(0,62).find(Boolean);if(!c)throw Error("zero low");
 const T=Uint8Array.from(R,x=>x*fi[c]%5), k=T.slice(0,62).join("");
 if(!group.has(k))group.set(k,[]);group.get(k).push(T.slice(62));
}
const hist={};
for(const G of group.values()){
 const H=G.map(r=>Uint8Array.from(r,(v,i)=>(v+5-G[0][i])%5));
 const k=G.length+":"+echelon(H,5,5,5).rank;
 hist[k]=(hist[k]??0)+1;
}
if(JSON.stringify(hist)!==JSON.stringify({"10:3":100,"1:0":14750,"5:1":400}))throw Error("projective census");
const [u,v,s,t]=[[1,1,0,0],[1,3,0,0],[1,1,3,2],[1,3,1,3]];
const add=(a,b,c=1)=>a.map((x,i)=>(x+c*b[i])%5);
const seven=new Map();
for(const [a,b,q] of [[u,v,V[0]],[u,v,u],[u,v,v],[s,t,t],[s,t,add(t,s)]])
 for(const d of [a,b]){
  const D=mat.find(z=>z.v.join("")===d.join(""));
  const ix=lines(d).findIndex(l=>l.includes(key(q)));
  seven.set(d.join("")+":"+ix, D.reps[ix]);
 }
const R=[...seven.values()];
const rank=n=>echelon(R.map(z=>z.slice(0,n)),n,5,5).rank;
if(seven.size!==7||rank(62)!==2||rank(67)!==7)throw Error("seven-line witness");
console.log(hist,seven.size);

```
