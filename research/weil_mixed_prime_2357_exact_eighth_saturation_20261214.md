# The exact saturation threshold for sheets {2,3,5,7} is 39/2

**Result.** Every normalized cost in (1/8)Z at or above 39/2 occurs, but 155/8 does not. Hence 39/2 is the true eighth-grid conductor, not just a cutoff bound. This settles the missing lower certificate for the [explicit one-block construction from 39/2](https://github.com/eliottcassidy2000/math/blob/266bf023a8a534f063db1f4f4741b2eedc4e5cd8/research/ramanujan_mixed_prime_eighth_saturation_45_quarter_20261214.md). It concerns minimum padded costs in this cycle model, not asymptotic Erdős #600.

## Exact obstruction envelope

By the [sitewise prefix norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md), a genuine eighth requires a block high on all four axes: a binary axis is a forced alternating factor, and after stripping it the reduced denominator divides four. The genuine eighth block must be address 1, since the next prime-free address is 11, which incurs at least 11·7 for a high 7-axis. A second block cannot accompany it at these costs: [the first eighth is 133/8](https://github.com/eliottcassidy2000/math/blob/ad9e239ced7da548a23ff11646fcf3daaef1ec7e/research/mixed_prime_first_eighth_all_banks_133_over_8_20261214.md), and adding 11 already takes it above 171/8.

Replay every genuine eighth through 171/8 to see the neighborhood of the gap. The 7-axis has levels 0,1,2 only. Write its slices U,−U−W,W. Its direction alone charges (||U||₁+||W||₁)/8. The marked-site bound gives ||W||₁/8≥7p if a high p coordinate occurs in W. Thus W is binary on 5; U must be high on 5 and cost at least 5 in this mass bound. Consequently W is binary on 3 too: a high 3 there would cost 21 before U enters. Remove W's binary 5 factor and divide by 7; the resulting two-axis array is enumerated with normalized raw budget at most 171/56, with the 3-axis binary as just proved.

For each allowed W, write the three slices of U in direction 5 as R,−R−T,T. The 5-axis in U has no higher level, and T is nonzero with all entries divisible by 5. If B=(171−||W||₁)/8 then ||U||₁≤8B. Because each slice is cancelled by the other slices, ||R||₁ and ||T||₁ are both at most 4B. Hence both can be enumerated as two-axis zero-line arrays with budget B and divisibilities for sheets 2 and 3; for T divide first by 5. The 4-rectangle sum bound controls the maximum magnitude of each entry by one fourth of the two-axis absolute mass, justifying the finite exponent bounds. The binary-factor and site-address bookkeeping are examples of a [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger): the high slices and their mass must stay in the marked block.

The enumeration retains **5** high 7-slices up to sign, **13,134** companions satisfying the absolute-mass bound, and **8,792** after requiring all high axes. Genuine eighth numerators through 171, counted up to sign, are:
```
133:1  139:4  143:4  145:1  149:4  151:2  153:3
157:3  159:9  161:3  163:7  165:7  167:7  169:9  171:10
```
In particular the count at 155 is zero. Together with the constructive upper bound, this proves the exact cutoff. The replay uses two nested zero-line slice tests, without enumerating every four-dimensional array or assuming a star shape.

```javascript
const result=(()=>{
function arrays(B,d=1){
 const m=2+Math.floor(Math.log(B/d)/Math.log(2)+1e-9),n=2+Math.floor(Math.log(B/d)/Math.log(3)+1e-9);
 if(m<2||n<2)return [];
 const L=Math.floor(4*B/d), ans=[];
 const norm=a=>a.reduce((u,v)=>u+Math.abs(v),0);
 const add=(a,b)=>a.map((v,j)=>v+b[j]);
 function rec(i,s,c,stack){
  if(i===m-1){const row=s.map(v=>-v);if(norm(row)<=c&&row.every((v,j)=>v%(2**Math.max(0,i-1)*3**Math.max(0,j-1))===0))ans.push([...stack,row].map(R=>Array.from({length:4},(_,j)=>(R[j]||0)*d)).concat(Array.from({length:5-m},()=>[0,0,0,0])));return}
  let row=[];const M=2**Math.max(i-1,0);
  function vec(j,left,sum){
   const step=M*3**Math.max(0,j-1);
   if(j===n-1){if((-sum)%step===0&&Math.abs(sum)<=left){row[j]=-sum;const t=add(s,row);const rem=left-Math.abs(sum);if(norm(t)<=rem)rec(i+1,t,rem,[...stack,row.slice()]);}return;}
   for(let v=Math.ceil(-left/step)*step;v<=left;v+=step){row[j]=v;vec(j+1,left-Math.abs(v),sum+v);}
  }
  vec(0,c,0);
 }
 rec(0,Array(n).fill(0),L,[]);return ans;
}
const dims=[5,4,3], stride=[1,5,20], N=60, cap=171;
const coord=Array.from({length:N},(_,n)=>stride.map((v,i)=>Math.floor(n/v)%dims[i]));
const hi=coord.map(e=>e.reduce((m,v,i)=>v>=2?m|(1<<i):m,0));
const pref=coord.map((e,i)=>stride.map((d,k)=>Array.from({length:e[k]},(_,u)=>i-(u+1)*d)));
const mass=A=>A.reduce((s,x)=>s+Math.abs(x),0);
const mask=A=>A.reduce((s,x,i)=>x?s|hi[i]:s,0);
function norm(A){
 let total=0;
 for(let t=0;t<3;t++)for(let i=0;i<N;i++){
  const z=t===0?0:t===1?A[0][i]:-A[2][i],v=A[t][i];
  let m=Math.abs(z)+Math.abs(z+v);
  for(const line of pref[i]){
   let s=0;for(const j of line)s+=A[t][j];
   m=Math.max(m,Math.abs(s)+Math.abs(s+v));
  }
  total+=m;if(total>2*cap)return -1;
 }
 return total;
}
const cache=new Map();
function companions(credit){
 if(!cache.has(credit)){
  const list=[];
  const all=arrays(credit/8), high5=arrays(credit/8,5).filter(a=>a.flat().some(Boolean));
  for(const R of all)for(const T of high5){
   const U=new Int32Array(60);
   for(let j=0;j<4;j++)for(let i=0;i<5;i++){
    const x=R[i][j],z=T[i][j],idx=i+5*j;
    U[idx]=x;U[idx+20]=-x-z;U[idx+40]=z;
   }
   if(mass(U)<=credit)list.push(U);
  }
  cache.set(credit,list);
 }
 return cache.get(credit);
}
let Wcount=0, eligible=0, pairs=0;
const hist={},Wstats={},witnesses={};
for(const w of arrays(cap/56)){
 if(w.some(row=>row[2]||row[3]))continue;
 const W=coord.map(([i,j,k])=>k<2?7*(-1)**k*w[i][j]:0);
 if((W.find(x=>x!==0)||0)<=0)continue;
 const L=mass(W), credit=cap-L, wm=mask(W);
 if(credit<40)continue;
 Wcount++;Wstats[L]=(Wstats[L]||0)+1;
 for(const U of companions(credit)){
  pairs++;
  if((wm|mask(U))!==7)continue;
  eligible++;
  const V=W.map((w,i)=>-w-U[i]),raw=norm([U,V,W]);
  if(raw>0&&raw%4===2){
   hist[raw/2]=(hist[raw/2]||0)+1;
   if(!witnesses[raw/2])witnesses[raw/2]=[Array.from(U),W];
  }
 }
}
return {Wcount,eligible,pairs,hist,Wstats,witnesses};
})();
if(result.Wcount!==5 || result.eligible!==8792 || result.pairs!==13134 ||
 JSON.stringify(result.hist)!=='{"133":1,"139":4,"143":4,"145":1,"149":4,"151":2,"153":3,"157":3,"159":9,"161":3,"163":7,"165":7,"167":7,"169":9,"171":10}')throw Error(JSON.stringify(result.hist));
```
