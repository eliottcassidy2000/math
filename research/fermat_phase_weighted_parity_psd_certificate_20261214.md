# A certified weighted parity cut strengthens physical Fermat bounds

For fixed distinct-slot recovery of the 16-class quotient, the following are lower bounds on additional slots (mandatory banks retained):

| Wrong replies | Only 274177 | Either prime |
| ---: | ---: | ---: |
| 25 | **89** | **84** |
| 50 | 186 | 181 |
| 100 | 380 | 375 |
| 200 | **769** | **764** |
| 500 | 1,936 | 1,931 |
| 1,000 | 3,886 | 3,881 |

The 25- and 200-error rows raise the prior [minimum-weight parity surcharge](https://github.com/eliottcassidy2000/math/commit/b196b8fa18c2b0488489ed068930c2e5d3d13091) applied to these exact same gap weights by one slot in each model. The [weighted physical histograms](https://github.com/eliottcassidy2000/math/commit/ebf7dbdaa27a1f9e940650e2960170814560c986) and retained cuts stay unchanged. This is a better bound on the allowance for the **formal parity coordinate**, not a new query or a decoding construction.

For the symmetric adjacency-weight matrix M on the 64 local phase rows, set the diagonal and within-quotient entries to zero. Let W be the sum of all undirected pair weights. For a parity-sign vector x in {−1,1}^64 its cut weight is
```
W/2 − xᵀMx/4.
```
If M+λI is positive definite, then xᵀMx ≥ −64λ and its parity cut can pay at most W/2+16λ. Since appending parity raises the minimum distance from 2s+1 to at least 2s+2, physical columns must pay at least W(2s+1)+(W/2−16λ), including the retained columns. The same inequality holds in the mixed-prime problem on the [64 compatible CRT witnesses](https://github.com/eliottcassidy2000/math/commit/24b4823a83bc53e3c868dc5de2ac58281e8ef3e0); parity may depend on both primes but is still one sign vector on those rows.

For the three inherited gap vectors, integer shifts 305, 522 and 506 make the matrices positive definite. Exact fraction-free Bareiss pivots certify positive leading principal determinants; no numerical eigenvalue claim or exact max-cut claim is needed. The resulting surcharges are 55,120, 81,728 and 81,872, compared with 38,528, 67,200 and 71,680 from charging all necessarily even pairs at the minimum weight. The replay charges the top distinct physical scores against each target. It does not address primality.

```js
const QA=[43,67,59,51,74,58,64,58,44,60,60,72,67,71,60,81,66,45,75,70,58,48,62,62,73,59,61,73,61,57,63,67], QB=[79,90,91,89,98,87,96,75,101,89,92,110,97,109,108,101,102,85,114,100,75,77,95,86,112,88,83,100,81,97,87,96], QC=[82,92,96,85,92,86,103,88,103,89,87,108,97,103,104,95,102,87,114,97,80,87,93,88,100,97,81,93,81,101,85,94];

function parity(W){
 const n=64,M=Array.from({length:n},()=>Array(n).fill(0));let tot=0;
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(i>>2!==j>>2){let w=W[Math.min(i-j,n-i+j)-1];M[i][j]=M[j][i]=w;tot+=w;}
 function pos(t){
  const A=M.map((row,i)=>row.map((w,j)=>BigInt(i===j?t:w)));
  let prev=1n;
  for(let i=0;i<n-1;i++){
   const a=A[i][i];if(a<=0n)return false;
   for(let j=i+1;j<n;j++)for(let k=j;k<n;k++){
    const num=A[j][k]*a-A[j][i]*A[k][i];if(num%prev!==0n)throw Error('nonexact Bareiss');let p=num/prev;A[j][k]=A[k][j]=p;
   }
   prev=a;
  }
  return A[n-1][n-1]>0n;
 }
 let lo=0,hi=5000;while(lo+1<hi){const mid=(lo+hi)>>1;if(pos(mid))hi=mid;else lo=mid;}
 return {W:tot,lambda:hi,cap:tot/2+16*hi,surcharge:tot/2-16*hi,old:896*Math.min(...W)};
}

function certify(weight,extra){
 const p=274177,sq=new Uint8Array(p),seen=new Uint8Array(p);
 for(let i=0;i<p;i++)sq[i*i%p]=1;
 const keep=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
 const small=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961], phases=[440,145,406,255], p1=2521;
 const sq1=new Uint8Array(p1);for(let x=0;x<p1;x++)sq1[x*x%p1]=1;
 const sqp=(a,n,p)=>{let z=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;};
 const cols=phases.map((i,r)=>{if(i%4!==r)throw Error("CRT");const n=i+8,a=sqp(2,sqp(2,n-1,1260),p1),C=sqp(2,2*n+3,p1),F=(a*a+1)%p1;
 return Array.from({length:p1},(_,k)=>{let x=(a+1+k*C)%p1;return sq1[(x*x-F+p1)%p1];});});
 const M=Array.from({length:4},()=>Array(4).fill(0));
 for(let g=1;g<=32;g++)for(let i=0;i<(g===32?32:64);i++){
  const j=(i+g)%64;if((i>>2)===(j>>2)||i%4===j%4)continue;
  M[i%4][j%4]+=weight[g-1];M[j%4][i%4]+=weight[g-1];
 }
 const h1=k=>M.reduce((s,m,a)=>s+m.reduce((z,v,b)=>z+(a<b&&cols[a][k]!==cols[b][k]?v:0),0),0);
 const nEdges=Array.from({length:32},(_,i)=>i<3?16*(i+1):i===31?32:64);
 const D=nEdges.reduce((a,b,i)=>a+b*weight[i],0);
 function col(k){
  let C=2**19%p,bits=[];
  for(let i=0;i<64;i++){const x=(2+C*k)%p;bits.push(sq[(x*x-2+p)%p]);C=C*4%p;}
  let charge=0;
  for(let g=1;g<=32;g++)for(let i=0;i<(g===32?32:64);i++){
   const j=(i+g)%64;if((i>>2)!==(j>>2)&&bits[i]!==bits[j])charge+=weight[g-1];
  }
  return charge;
 }
 const hist=new Int32Array(D+1);
 let old=0,max=0,orbits=0;
 for(let k=1;k<p;k++)if(!seen[k]){
  let j=k;for(let t=0;t<16;t++){if(seen[j])throw Error("orbit");seen[j]=1;j=j*256%p;}
  if(j!==k)throw Error("orbit length");
  const h=col(k);hist[h]+=16;max=Math.max(max,h);orbits++;
 }
 hist[0]++;
 for(const k of keep){const h=col(k);hist[h]--;old+=h;}
 const HH=hist.slice();let oldSmall=0,maxSmall=0;
 const used=new Set(small);
 for(let k=0;k<p1;k++){const h=h1(k);if(used.has(k))oldSmall+=h;
 else {HH[h]++;maxSmall=Math.max(maxSmall,h);}}
 function bound(s,mixed){
  let need=(2*s+1)*D+extra-old-(mixed?oldSmall:0), h=mixed?Math.max(max,maxSmall):max,t=0; const H=mixed?HH:hist;
  const indiv=need>0?Math.ceil(need/max):0;
  while(need>0&&h>0){let x=Math.min(H[h],Math.ceil(need/h));t+=x;need-=x*h;h--;}
  return need>0?null:t;
 }
 return {D,old,oldSmall,max,maxSmall,orbits,ntop:hist[max],table:[9,12,20,25,50,100,200,500,1000,10000].map(s=>[s,bound(s,false),bound(s,true)])};
}
const Z=[QA,QB,QC].map(w=>{const a=parity(w);return {a,b:certify(w,a.surcharge),c:certify(w,a.old)};});
const rows=Z[0].b.table.map(([s],i)=>[s,Math.max(...Z.map(x=>x.b.table[i][1])),Math.max(...Z.map(x=>x.b.table[i][2])),Math.max(...Z.map(x=>x.c.table[i][1])),Math.max(...Z.map(x=>x.c.table[i][2]))]);

if(JSON.stringify(Z.map(x=>x.a.surcharge))!=="[55120,81728,81872]")throw Error("PSD shifts");
if(String(rows[3])!=="25,89,84,88,83"||String(rows[6])!=="200,769,764,768,763")throw Error("bounds");
console.log({rows,details:Z.map(x=>x.a)});
```

## Also apply the same certificate to residue-sensitive weights

The [122-coordinate residue-sensitive replay](https://github.com/eliottcassidy2000/math/blob/f4a8788052522b4e03d09f87d46d71525bd72330/research/fermat_phase_residue_sensitive_weighted_parity_bounds.md) gives weighted graphs invariant only under rotation by four. Their total pair weight is 180,160. Shifts 512 and 501 certify parity surcharges 81,888 and 82,064, respectively, rather than 56,448 and 58,240. Counting distinct slots this way improves the mixed 10,000-error row from 39,173 to **39,174**. At 200 errors these residue-sensitive weights and the lag-only PSD test give complementary bounds (769 at the large prime alone and at least 764 in the mixed model, taking the best of both). The mixed bounds at 500 and 1,000 remain 1,932 and 3,882 using these residue-sensitive weights.

To reproduce this addendum, take the linked replay, remove its bottom assertion loop starting at `if(G.length`, replace `m,full=false` by `m,bonus=0` in the signature of `ledger`, and replace `R=D*(2*s+1)-old` by `R=D*(2*s+1)-old+bonus`. Then append:

```js
function parity(w){
 const n=64,A=Array.from({length:n},()=>Array(n).fill(0));let D=0;
 for(let k=0;k<G.length;k++)for(const [i,j] of G[k][3]){if(A[i][j])throw Error("repeat"); A[i][j]=A[j][i]=w[k];D+=w[k];}
 function pos(d){
  const T=A.map((r,i)=>r.map((x,j)=>BigInt(i===j?d:x)));let prev=1n;
  for(let i=0;i<n-1;i++){
   const v=T[i][i];if(v<=0n)return false;
   for(let j=i+1;j<n;j++)for(let k=j;k<n;k++){
    const num=T[j][k]*v-T[j][i]*T[k][i];
    if(num%prev!==0n)throw Error("Bareiss");
    T[j][k]=T[k][j]=num/prev;
   }
   prev=v;
  }
  return T[n-1][n-1]>0n;
 }
 let l=0,h=3000;while(l+1<h){const m=l+h>>1;if(pos(m))h=m;else l=m;}
 return {D,shift:h,bonus:D/2-16*h,old:896*Math.min(...w)};
}
const specs=[U,V].map(parity);
const test=[25,100,200,500,1000,2000,5000,10000].map(s=>{
 const pick=(mix,key)=>Math.max(...[U,V].map((w,i)=>ledger(w,s,mix,0,specs[i][key]).bound));
 return [s,pick(false,"bonus"),pick(true,"bonus"),pick(false,"old"),pick(true,"old")];
});
if(String(specs.map(a=>a.shift))!=="512,501"||String(test.at(-1))!=="10000,39179,39174,39179,39173")throw Error("residue PSD");
console.log({specs,test});
```
