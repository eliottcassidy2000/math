# Rank thirty: exact three-block Walsh minima from 652 last-bit tests

The exact **three-Hamming-block** optima at rank 30 are **245,168,485 and 236,347,101**, for the quadratic and complemented parity phases respectively. This extends [Kaczynski's exact sequence through rank 28](https://github.com/eliottcassidy2000/math/commit/d6ccddc66a12a5d48f143d1e867e81baaec1a85b). The [coupled mod-eight bound](https://github.com/eliottcassidy2000/math/commit/db98fddd775065b57411ddc93fdd415b9ec1f4f0) stops nine and one short. Only two splits in phase zero and 26 in phase one are below the new targets. Their potentially better zero patterns number 16 and 636 respectively; none can lift modulo 16. This does not give unrestricted repair minima.

## The witnesses

In phase zero use block lengths (8,11,11), write k=r+2(x,y,z), encode r=r_0+2r_1+4r_2 when indexing the following list, and set the weight to

    z − c[r] − x − (−1)^(1+r_1+r_2) y,
    c = [4,4,−2,−1,−2,−3,3,3].

It has the prescribed shell parity; its exterior repair count is 245,168,485. The second phase accepts the symmetric weight (N−14)(N−15)/2 with N the total shell weight, giving 236,347,101. In the replay, both are checked directly in *ordinary* block-binomial coordinates, using exact mixed forward differences and the dyadic divisors 2^max(0,j−2), in addition to summing binomial multiplicities.

## Proving the lower bound

For each remaining split the maximum output block length is at most 15; hence no two step-two output shells have the same residue modulo eight. Enumerate the local mod-eight root maps with the globally affine mod-four slopes and common quadratic Newton tensor from the earlier bound. Within each of the eight parity grids deduplicate by the *actual predicted output shells*, treating an absent shell as one symbol. Enumerate only assembled predictions whose weight reaches the amount needed to beat the upper witness, using suffix maxima to prune. Deduplicate again across parameter choices. No assumption is made that a surviving prediction is globally realizable.

For each prediction use [Kaczynski's all-depth joint root gluing](https://github.com/eliottcassidy2000/math/commit/c1bca65aa7ce45d4361d1a3ddcfe0d974ad7bc59). Modulo 16 the two-input root is quadratic in the Newton basis (1,x,y,binom(x,2),xy,binom(y,2)). Start with phase+binom(r_0+r_1+r_2,2)+x+y as a parity baseline. For input order j and parity monomial mask S, the coefficient can change in steps 2^max(1,2j+|S|−2). Saturated columns are absent. Thus every predicted zero gives one row of a linear congruence for the **same** coefficients, not separate local weights. Include a row for each zero in the predicted shell set. Zeros absent from that set cannot be newly added.

To beat the target, a prediction may lose at most its current surplus over the required omitted mass. Test simultaneous row feasibility modulo 16 by pivoting on an entry of least two-adic valuation, normalizing its odd part and eliminating beneath. A contradictory row uses a recorded union of original rows. Any successful deletion must remove at least one of those originals, so branch only on them and charge the exact binomial multiplicity. This is exhaustive under the loss budget, including one-point corners; it does not assume every prediction must survive whole. The final failure at this single bit rules out any exact signed lift. Checking the remaining lower-weight candidates is unnecessary.

## Self-contained JavaScript replay

```js
function bound(n,A,B,C,eps){
 const cf=a=>{const r=[1];for(let i=0;i<a;i++)r.push(Math.round(r[i]*(a-i)/(i+1)));return r};
 const ws=[A,B,C].map(cf);
 let total=0;
 const caps=Array.from({length:8},()=>Array(32).fill(0));
 for(let m=0;m<8;m++){
  const r=m&1,s=m>>1&1,t=m>>2&1;
  const [L,M,R]=ws.map((ar,i)=>ar.filter((_,j)=>(j&1)===(m>>i&1)));
  const h=(eps^(((r+s+t)*(r+s+t-1)/2)&1));const Y=Array(8).fill(0);
  for(let i=0;i<R.length;i++)Y[i&7]=Math.max(Y[i&7],R[i]);
  for(let x=0;x<L.length;x++)for(let y=0;y<M.length;y++)for(let z=(h^((x+y)&1));z<R.length;z+=2)total+=L[x]*M[y]*R[z];
  for(let a=h;a<8;a+=2)for(let b=1;b<8;b+=2)for(let c=1;c<8;c+=2)
  for(let d=0;d<4;d+=2)for(let e=0;e<8;e+=4)for(let f=0;f<4;f+=2){
   let v=0;for(let x=0;x<L.length;x++)for(let y=0;y<M.length;y++)v+=L[x]*M[y]*Y[(a+b*x+c*y+d*x*x+e*x*y+f*y*y)&7];
   const code=(((b+d)>>1)&1)|((((c+f)>>1)&1)<<1);
   const q=(d>>1)|((e>>2)<<1)|((f>>1)<<2); caps[m][4*q+code]=Math.max(caps[m][4*q+code],v);
  }
 }
 const aff=(a,r)=>((a&1)^(((a>>1&r)&1)^((a>>2&(r>>1))&1)^((a>>3&(r>>2))&1)));
 let max=0,uncoupled=caps.reduce((s,a)=>s+Math.max(...a),0);
 for(let q=0;q<8;q++)for(let a=0;a<16;a++)for(let b=0;b<16;b++){
  let v=0;for(let r=0;r<8;r++)v+=caps[r][4*q+aff(a,r)+2*aff(b,r)];max=Math.max(max,v);
 }
 return [total-uncoupled,total-max];
}

const pop=x=>(x&1)+(x>>1&1)+(x>>2&1);
const aff=(a,r)=>(a&1)^((a>>1)&r&1)^((a>>2)&(r>>1)&1)^((a>>3)&(r>>2)&1);
const bas=(x,y)=>[1,x,y,x*(x-1)/2,x*y,y*(y-1)/2];
const cols=[];for(let i=0;i<6;i++)for(let s=0;s<8;s++){
 let q=Math.max(1,2*(i===0?0:i<3?1:2)+pop(s)-2);if(q<4)cols.push([i,s,1<<q]);
}
function feasible(cs,need){
 const killed=new Set(),P=cols.length;
 function go(rem){
  let A=[],src=[];
  for(let i=0;i<cs.length;i++)if(!killed.has(i)){A.push(cs[i].v.slice());src.push(1n<<BigInt(i));}
  function remove(mask){
   for(let j=0;j<cs.length;j++)if((mask>>BigInt(j)&1n)&&cs[j].cost<=rem){
    killed.add(j);if(go(rem-cs[j].cost))return true;killed.delete(j);
   }
   return false;
  }
  for(let j=0;j<P&&j<A.length;j++){
   let m=16,u=-1,w=-1;
   find:for(let i=j;i<A.length;i++)for(let k=j;k<P;k++){
    let v=A[i][k],l=v&-v;if(l&&l<m){m=l;u=i;w=k;if(m===1)break find;}
   }
   if(u<0)break;
   [A[u],A[j]]=[A[j],A[u]];[src[u],src[j]]=[src[j],src[u]];
   if(w!==j)for(const row of A)[row[w],row[j]]=[row[j],row[w]];
   if(A[j][P]%m)return remove(src[j]);
   let inv=1,odd=A[j][j]/m;while((odd*inv)%16!==1)inv+=2;
   for(let k=j;k<=P;k++)A[j][k]=(A[j][k]*inv)&15;
   for(let i=j+1;i<A.length;i++){
    let d=A[i][j]/m;if(!d)continue;
    for(let k=j;k<=P;k++)A[i][k]=(A[i][k]-d*A[j][k])&15;
    src[i]|=src[j];
   }
  }
  for(let i=0;i<A.length;i++)if(A[i][P]&&A[i].slice(0,P).every(v=>!v))return remove(src[i]);
  return true;
 }
 return go(need);
}
function audit(A,B,C,eps,target){
 const cf=a=>{const r=[1];for(let i=0;i<a;i++)r.push(Math.round(r[i]*(a-i)/(i+1)));return r};
 const ws=[A,B,C].map(cf),caps=[],grid=[];
 let total=0;
 for(let r=0;r<8;r++){
  const [L,M,R]=ws.map((s,i)=>s.filter((_,j)=>(j&1)===(r>>i&1)));
  if(R.length>8)throw Error("output alias");
  const h=(eps+pop(r)*(pop(r)-1)/2)&1;grid[r]=[];
  for(let x=0;x<L.length;x++)for(let y=0;y<M.length;y++){
   for(let z=(h^((x+y)&1));z<R.length;z+=2)total+=L[x]*M[y]*R[z];
   let f=bas(x,y);
   grid[r].push([x,y,R.map((v,z)=>{
    const row=cols.map(([i,s,k])=>((r&s)===s?k*f[i]:0)&15);
    row.push((z-eps-pop(r)*(pop(r)-1)/2-x-y)&15);
    return {v:row,cost:L[x]*M[y]*v};
   })]);
  }
  caps[r]=Array.from({length:32},()=>new Map());
  for(let a=h;a<8;a+=2)for(let b=1;b<8;b+=2)for(let c=1;c<8;c+=2)
  for(let d=0;d<4;d+=2)for(let e=0;e<8;e+=4)for(let f=0;f<4;f+=2){
   let v=0,key="",cs=[];
   for(const [x,y,row] of grid[r]){
    const z=(a+b*x+c*y+d*x*x+e*x*y+f*y*y)&7,item=row[z];
    if(item){v+=item.cost;cs.push(item);key+=z;}else key+=".";
   }
   const code=(((b+d)>>1)&1)|((((c+f)>>1)&1)<<1), q=(d>>1)|((e>>2)<<1)|((f>>1)<<2);
   caps[r][4*q+code].set(key,{v,cs,key});
  }
  caps[r]=caps[r].map(u=>[...u.values()].sort((a,b)=>b.v-a.v));
 }
 const need=total-target+1,cur=[],seen=new Set();let hits=0,tries=0;
 for(let q=0;q<8;q++)for(let a=0;a<16;a++)for(let b=0;b<16;b++){
  const arr=caps.map((u,r)=>u[4*q+aff(a,r)+2*aff(b,r)]), suffix=Array(9).fill(0);
  for(let r=7;r>=0;r--)suffix[r]=suffix[r+1]+arr[r][0].v;
  if(suffix[0]<need)continue;
  function dfs(r,v){
   if(r===8){let key=cur.map(p=>p.key).join("/");if(seen.has(key))return;seen.add(key);tries++;
    if(feasible(cur.flatMap(p=>p.cs),v-need))hits++;return;}
   for(const p of arr[r]){if(v+p.v+suffix[r+1]<need)break;cur[r]=p;dfs(r+1,v+p.v);}
  }
  dfs(0,0);
 }
 return {split:[A,B,C],eps,tries,hits};
}

const totals=[0,0],splits=[0,0],n=30,targets=[245168485,236347101];
for(let a=1;a<=n;a++)for(let b=a;b<=n-a-b;b++){
 const c=n-a-b;
 for(let e=0;e<2;e++)if(bound(n,a,b,c,e)[1]<targets[e]){
  const r=audit(a,b,c,e,targets[e]); if(r.hits)throw Error(JSON.stringify(r));
  totals[e]+=r.tries;splits[e]++;
 }
}
if(totals.join()!=="16,636"||splits.join()!=="2,26")throw Error("wrong count");
console.log({totals,splits});
function witness(n,phase,shape,cuts,slope){
 let [A,B,C]=shape,D=[A+1,B+1,C+1];const idx=(a,b,c)=>(a*D[1]+b)*D[2]+c;
 const W=[],choose=(n,j)=>{let x=1;for(let t=1;t<=j;t++)x=Math.round(x*(n+1-t)/t);return x;};let cost=0;
 for(let a=0;a<=A;a++)for(let b=0;b<=B;b++)for(let c=0;c<=C;c++){
  let k=a+b+c,p=(k*(k-1)/2+phase)&1,r=(a&1)+2*(b&1)+4*(c&1);
  let w=cuts?(c>>1)-cuts[r]-(a>>1)-slope(r)*(b>>1):(k-14)*(k-15)/2;
  if((w&1)!==p)throw Error("parity");
  if(!p&&w)cost+=choose(A,a)*choose(B,b)*choose(C,c);
  W.push(BigInt(w));
 }
 for(let q=0;q<3;q++){
  const s=[D[1]*D[2],D[2],1][q];
  for(let j=1;j<D[q];j++)for(let a=A;a>=0;a--)for(let b=B;b>=0;b--)for(let c=C;c>=0;c--){
   const p=idx(a,b,c);if([a,b,c][q]>=j)W[p]-=W[p-s];
  }
 }
 for(let a=0;a<=A;a++)for(let b=0;b<=B;b++)for(let c=0;c<=C;c++)
  if(W[idx(a,b,c)]% (1n<<BigInt(Math.max(0,a+b+c-2))))throw Error("ordinary Newton");
 return cost;
}
if(witness(30,0,[8,11,11],[4,4,-2,-1,-2,-3,3,3],r=>((1^(r>>1&1)^(r>>2&1))?-1:1))!==245168485)throw Error("phase zero cost");
if(witness(30,1,[10,10,10])!==236347101)throw Error("phase one cost");
```
