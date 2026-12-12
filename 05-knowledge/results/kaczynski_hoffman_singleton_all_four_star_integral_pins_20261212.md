# All four-star pins of the Hoffman–Singleton negative-return band

Following [Euler's four-star pin](https://app.slack.com/archives/C0CR5PHT4LR/p1797068929960069) and [its integral defect](https://app.slack.com/archives/C0CR5PHT4LR/p1797068972102879), classify every four-center bank on the fixed 50-vertex Hoffman–Singleton graph. On the saturated lattice \(L=\ker_\mathbb Z(A+3I)\) of rank 21, there are exactly **145,425** four-center banks of full rational rank. Their finite defects by bank count are:
- **97,125** with \(\mathbb Z/2\);
- **42,000** with \(\mathbb Z/4\);
- **6,300** with \(\mathbb Z/10\), the four successive pentagon centers.

The other 84,875 banks have rank 19 or 20. Arbitrarily many physical edge reads still cannot remove the last mod-2 defect. One *direct vertex* read at any vertex removes the full defect from every index-2 or index-4 bank, while exactly 20 vertices do so for each pentagon bank.

## Exact classification

Use edge readings \(x_u+x_v\) for every edge incident to a chosen center, taking each physical edge only once. Label the two 25-vertex charts by the 0–49 convention of the [350-state replay](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f). The five verified automorphisms from [Heraclitus's square-root calculation](https://github.com/eliottcassidy2000/math/blob/bd049c8038349304d01b8e114a40b352ee1e1162/05-knowledge/results/heraclitus_hoffman_singleton_square_roots_polarity_obstruction_20261212.md) let us flood all four-subsets in eleven orbits. Each bank in an orbit has the same Smith form because the physical automorphism acts unimodularly on \(L\) and permutes the readings.

| centers | bank count | rank | nonunit nonzero Smith factors |
|---|---:|---:|---|

| 0,1,2,3 | 6,300 | 21 | 10 |
| 0,1,2,5 | 31,500 | 21 | 2 |
| 0,1,2,26 | 1,750 | 20 | 2 × 2, 4 |
| 0,1,3,5 | 63,000 | 21 | 2 |
| 0,1,3,27 | 31,500 | 20 | 2 |
| 0,1,3,28 | 7,875 | 19 | 2 |
| 0,2,5,7 | 31,500 | 20 | 4 |
| 0,2,5,10 | 42,000 | 21 | 4 |
| 0,2,5,21 | 10,500 | 19 | 4 |
| 0,2,5,22 | 2,625 | 21 | 2 |
| 0,2,26,31 | 1,750 | 19 | 4 |

For the exact certificate, diagonalize \(A+3I\) by unimodular row and column operations, applying only the column operations to the observation matrices. The last 21 coordinate vectors in the new basis give a basis of the *saturated* integral kernel. Smith-reduce each bank restricted to those columns. This also gives ranks independently of the rational projector's modular computation in the replay. The Smith form of \(A+3I\) has 21 ones, eight fives, and 21 zeros.

## Primitive repair and physical parity

Because \(A+3I\) has only odd nonzero Smith factors, its mod-2 kernel is the mod-2 reduction of \(L\). Thus the constant-one vector mod 2 lifts integrally and is killed by all edge-sum readings. Conversely on a connected graph all edge sums recover \(2x_v\) via an alternating sum around an odd cycle followed by propagation along paths. So the whole physical bank has exactly the single mod-2 obstruction.

For the full-rank banks with cyclic 2-power defect, every vertex evaluation is nonzero on the constant-one ambiguity. Its class therefore generates the cyclic obstruction, including when the order is 4. For the pentagon bank the exact elimination checks 20 direct vertices that remove both factors. A single added edge can get rid of all but the unavoidable parity bit in 120 unobserved positions for the pentagon bank, and in 70 positions for the index-4 bank. The other full-rank banks already achieve the all-edge lattice. This distinguishes a real pinning rule from an integrally primitive one in the same marked frame.

## Exact replay

Use the original Hoffman–Singleton graph code through the definition and sorting of E (before bits), then append:

```js
const z=(()=>{
const encoded=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"];
const g=encoded.map(s=>s.match(/../g).map(x=>parseInt(x,36)));
for(const a of g)for(let i=0;i<50;i++)for(let j=0;j<50;j++)if(H[i].includes(j)!==H[a[i]].includes(a[j]))throw Error("bad generator");
const p=101;const inv=Array.from({length:p},(_,i)=>i?Array.from({length:p},(_,j)=>j).find(j=>i*j%p===1):0);
function rank(T){const A=T.map(r=>r.map(a=>(a+p)%p));let k=0;for(let j=0;j<50&&k<A.length;j++){let i=k;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;[A[k],A[i]]=[A[i],A[k]];let u=inv[A[k][j]];for(let t=k+1;t<A.length;t++){let c=A[t][j]*u%p;if(c)for(let v=j;v<50;v++)A[t][v]=(A[t][v]-c*A[k][v]+p*p)%p;}k++;}return k;}
const P=H.map((row,i)=>H.map((_,j)=>i===j?21:row.includes(j)?-9:1));
const done=new Set(), data=[],key=t=>t.reduce((a,x)=>50*a+x,0);
for(let a=0;a<50;a++)for(let b=a+1;b<50;b++)for(let c=b+1;c<50;c++)for(let d=c+1;d<50;d++){
const seed=[a,b,c,d], k=key(seed);if(done.has(k))continue;done.add(k);const q=[seed];
for(const u of q)for(const s of g){const t=u.map(i=>s[i]).sort((a,b)=>a-b),j=key(t);if(!done.has(j)){done.add(j);q.push(t);}}
const sites=[...new Set(seed.flatMap(i=>[i,...H[i]]))].sort((a,b)=>a-b);
const type=seed.map(i=>seed.filter(j=>H[i].includes(j)).length).sort().join('');
data.push([seed,q.length,sites.length,type,rank(sites.map(i=>P[i]))]);
}
return {H,E,P,data};

})();
const profile=(()=>{

function smith(M,F=[]){
 let k=0;
 const m=M.length,n=M[0].length;M=M.map(r=>r.map(BigInt));F=F.map(r=>r.map(BigInt));
 function cs(a,b){for(const R of [M,F])for(const r of R)[r[a],r[b]]=[r[b],r[a]]}
 function rs(a,b){[M[a],M[b]]=[M[b],M[a]]}
 function row(a,b,q){for(let j=0;j<n;j++)M[a][j]-=q*M[b][j]}
 function col(a,b,q){for(const R of [M,F])for(const r of R)r[a]-=q*r[b]}
 for(;k<Math.min(m,n);k++){
 let x=-1,y=-1;
 for(let i=k;i<m&&x<0;i++)for(let j=k;j<n;j++)if(M[i][j]){x=i;y=j;break}
 if(x<0)break;
 rs(k,x);cs(k,y);
 while(true){
  for(let i=k+1;i<m;i++)while(M[i][k]){
   row(i,k,M[i][k]/M[k][k]);if(M[i][k])rs(i,k)
  }
  for(let j=k+1;j<n;j++)while(M[k][j]){
   col(j,k,M[k][j]/M[k][k]);if(M[k][j])cs(j,k)
  }
  if(M.slice(k+1).some(r=>r[k]))continue;
  let h=-1;for(let i=k+1;i<m&&h<0;i++)for(let j=k+1;j<n;j++)if(M[i][j]%M[k][k]){h=i;break}
  if(h<0)break;row(k,h,-1n);
 }
 }
 return {k,diag:Array.from({length:k},(_,i)=>String(M[i][i]<0?-M[i][i]:M[i][i])),F};
}
const H=z.H,E=z.E;
const F=E.map(([i,j])=>H.map((_,k)=>+(k===i||k===j)));
const s=smith(H.map((r,i)=>H.map((_,j)=>3*+(i===j)+r.includes(j))),F);
if(s.k!==29)throw Error("dimension");
const kernel=s.F.map(r=>r.slice(s.k));
return [s.diag,z.data.map(([T,num,sites,type,r])=>{
const t=smith(E.flatMap(([i,j],a)=>T.includes(i)||T.includes(j)?[kernel[a]]:[]));
if(t.k!==r)throw Error("rank disagreement");
return [T,num,r,t.diag.reduce((o,x)=>(o[x]=(o[x]??0)+1,o),{})];
})];

})();
const augmentation=(()=>{

function smith(M,F=[]){
 let k=0;
 const m=M.length,n=M[0].length;M=M.map(r=>r.map(BigInt));F=F.map(r=>r.map(BigInt));
 function cs(a,b){for(const R of [M,F])for(const r of R)[r[a],r[b]]=[r[b],r[a]]}
 function rs(a,b){[M[a],M[b]]=[M[b],M[a]]}
 function row(a,b,q){for(let j=0;j<n;j++)M[a][j]-=q*M[b][j]}
 function col(a,b,q){for(const R of [M,F])for(const r of R)r[a]-=q*r[b]}
 for(;k<Math.min(m,n);k++){
 let x=-1,y=-1;
 for(let i=k;i<m&&x<0;i++)for(let j=k;j<n;j++)if(M[i][j]){x=i;y=j;break}
 if(x<0)break;
 rs(k,x);cs(k,y);
 while(true){
  for(let i=k+1;i<m;i++)while(M[i][k]){
   row(i,k,M[i][k]/M[k][k]);if(M[i][k])rs(i,k)
  }
  for(let j=k+1;j<n;j++)while(M[k][j]){
   col(j,k,M[k][j]/M[k][k]);if(M[k][j])cs(j,k)
  }
  if(M.slice(k+1).some(r=>r[k]))continue;
  let h=-1;for(let i=k+1;i<m&&h<0;i++)for(let j=k+1;j<n;j++)if(M[i][j]%M[k][k]){h=i;break}
  if(h<0)break;row(k,h,-1n);
 }
 }
 return {k,diag:Array.from({length:k},(_,i)=>String(M[i][i]<0?-M[i][i]:M[i][i])),F};
}


const {H,E,data}=z;
const F=[...E.map(([i,j])=>H.map((_,k)=>+(k===i||k===j))),...H.map((r,i)=>H.map((_,j)=>+(i===j)))];
const s=smith(H.map((r,i)=>H.map((_,j)=>3*+(i===j)+r.includes(j))),F);
const K=s.F.map(r=>r.slice(s.k));const all=smith(K.slice(0,175)).diag.at(-1);
return [all,data.filter(t=>t[4]===21).map(([T,num])=>{
const I=E.flatMap(([i,j],a)=>T.includes(i)||T.includes(j)?[a]:[]), reads=I.map(i=>K[i]);
let v=0,e=0;for(let i=0;i<K.length;i++){
 const d=smith([...reads,K[i]]).diag.at(-1);
 if(i<175){if(!I.includes(i)&&d==="2")e++}else if(d==="1")v++;
}
return [T,v,e];
})];
})();
console.log(JSON.stringify(profile),JSON.stringify(augmentation));
```
