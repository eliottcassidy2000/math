# Dropping symmetry never improves the all-row floor on either 350-row carrier

For either [named 350-permutation Fano carrier](https://github.com/eliottcassidy2000/math/blob/e9ceec3e76455d11c23a6b42d7cacaf08b1277a6/research/septenary39-target-specific-cofinite-carriers-350.md) and any integer t≥2, the exact scales with **every row occurring at least t times, without any imposed symmetry**, are
```
20t + <4,7,13>.
```
The first scale remains 20t and the last gap is 20t+10. The [normalizer constructions](https://github.com/eliottcassidy2000/math/blob/456a734619ca4aa8502cb57ba52dabac74d51805/research/heraclitus-septenary350-exact-all-row-multiplicity-floor.md) attain every scale in this set. They also establish the same symmetric and asymmetric scale sets for t=1. This result supplies the missing asymmetric exclusion for all higher floors, not a verdict on width 39.

## The one-normalizer filter leaves just one extra offset

Put d=20t+f, average by **summing** over the order-21 normalizer, and write T=21t. The sum is at scale d'=20T+21f and floor T. Its coordinates (h,y,c) have s=3h+y=10T+2z, with
```
ceil(63f/13) <= z <= 6f.
```
Write c=5h−12T+u. The four tight floor inequalities in the reduced system give
```
max(8z−63f,105f−24z) <= u <= min(2z−21f,21f−6z).
```
For each normalizer orbit, the summed multiplicity must be divisible by its stabilizer size. The 26 multiplicities multiplied by 16 are affine integer forms of t,f,z,u,h, so for fixed f,z,u only t modulo 16 and h modulo 336 matter: T=21t, and each modulus divides 336. Enumerating those finite residues eliminates six of the seven missing offsets outright: f=1,2,3,5,6,9. At f=10 the only residue-compatible choices are u=−126, h=21k, and z=49,…,56. This comparison drops the other positivity inequalities, so a rejection is still necessary for every floor.

## The Singer average and the common selector constraints

The Singer quotient has 56 columns and rank 53 modulo 5. Hence its affine solution space over the rationals has dimension at most three. The normalizer quotient already has dimension three, so **every signed Singer-invariant solution on either carrier is normalizer-invariant**, even before positivity. Both affine systems are nonempty at every rational scale by scaling the seed. Averaging a purported asymmetric bank under a Singer subgroup therefore gives a normalizer-invariant rational bank. Every 21-row normalizer orbit splits into three seven-orbits whose original totals have to coincide. In particular the 21-row orbit at 1235476 has total 21t+63−z, which must be a multiple of three. Therefore z is either 51 or 54.

Repeat the necessary tests after relabeling by all eight conjugate normalizers. The parameter k must be the **same integer** in all eight: the total on the full Fano orbit containing 1347562 (or 1347256 on the other carrier) is 56k and is independent of the conjugate. The selectors of z are allowed to differ. Add the resulting orbit total equations to the original 1,225 transport equations. Eliminate the 350 original permutation variables modulo 2, leaving the residues of t,k and eight binary selectors b_j, z_j=51+3b_j. The original-variable rank is 344 on each carrier. No choice among the 256 selector masks and four (t,k) residue pairs satisfies the residual rows. This eliminates f=10 even though one normalizer alone accepts it. No reconstruction of individual weights is assumed.

The [410-row selector calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/04fa0c2a398c92d0622dfd27bac0ef6a3f50b135/abstract-concepts/septenary39-asymmetric-repeated-first-scale-twelve-on-410.md) motivates keeping separate conjugate choices; the [392-carrier ternary exclusions](https://github.com/eliottcassidy2000/math/blob/1d5c9d46dd25c45f5db64b2db13304a1c50c7d6c/research/septenary392-asymmetric-repeat-gap-through-31-conjugate-mod3.md) motivate adjoining original transport before testing selectors; and the [marked period/cokernel distinction](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) motivates retaining actual integer orbit totals rather than testing average orbit weights in isolation.

## Exact replay

```js

const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}

const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));

const keys=["1234567","1234657","1432567","1237465","1256437","1367452","2143576","1235476","1254637","1275463","1245367","1243576","1257634","1234576"];
const bas=perms.filter(P=>V.every(i=>((i&1?P[0]:0)^(i&2?P[1]:0)^(i&4?P[3]:0))===P[i-1]));
const GA=bas.map(P=>[V.map(i=>P.indexOf(i)+1),V.map(x=>V.find(y=>V.every(z=>dot(y,P[z-1])===dot(x,z))))]);
const orbit=key=>GA.map(([gi,gt])=>gi.map(i=>gt[Number(key[i-1])-1]));

const g=V.map(x=>(x&1?2:0)^(x&2?4:0)^(x&4?3:0)),mul=(a,b)=>b.map(i=>a[i-1]);
const gp=[];let t=V;for(let i=0;i<6;i++){t=mul(t,g);gp.push(t);}
const norm=GA.filter(([h])=>gp.some(t=>mul(h,g).join()===mul(t,h).join()));
const ix=new Map(perms.map((p,i)=>[p.join(),i])),O=new Map(),seen=new Set;
for(let i=0;i<perms.length;i++)if(!seen.has(i)){
 const P=perms[i];const U=[...new Set(norm.map(([gi,gt])=>ix.get(gi.map(j=>gt[P[j-1]-1]).join())))];
 for(const u of U)seen.add(u);O.set(i,U);
}
const cols=[...O].map(([i,U])=>{const x=new Uint8Array(1225);for(const u of U)for(const k of cells(perms[u]))x[k]++;
 return [i,Array.from(x).flatMap((v,k)=>v?[[k,v]]:[])];});

const list=["2143576","1235476","1254637","1543276","1237654","1257634","1256437","1367452"];
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
const q=(a,b=1n)=>{if(!b)throw Error("zero");if(!a)return [0n,1n];const g=gcd(a,b)*(b<0n?-1n:1n);return [a/g,b/g];};
const sub=(a,b)=>q(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),mulq=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]);
function prep(L){
 const chosen=new Set(L.flatMap(k=>orbit(k).map(x=>ix.get(x.join()))));
 const idx0=cols.filter(([i,C])=>chosen.has(i)),C=Array.from({length:1225},()=>Array(idx0.length+1).fill(0));
 for(let j=0;j<C.length;j++)C[j][idx0.length]=desired[j];
 for(const [[i,V],n] of idx0.map((x,i)=>[x,i]))for(const [j,w] of V)C[j][n]=w;
 const M=[...new Map(C.map(x=>[x.join(),x])).values()].map(a=>a.map(x=>q(BigInt(x))));
 let st=0;const piv=[];
 for(let j=0;j<idx0.length;j++){
  const i=M.findIndex((r,i)=>i>=st&&r[j][0]);if(i<0)continue;[M[i],M[st]]=[M[st],M[i]];
  const f=M[st][j];M[st]=M[st].map(a=>div(a,f));
  for(let k=0;k<M.length;k++)if(k!==st&&M[k][j][0]){const w=M[k][j];M[k]=M[k].map((x,c)=>sub(x,mulq(w,M[st][c])));}
  piv.push(j);st++;
 }
 const free=Array.from({length:idx0.length},(_,i)=>i).filter(i=>!piv.includes(i));
 return {N:chosen.size,v:idx0.map(([i])=>perms[i].join("")),sz:idx0.map(([i])=>O.get(i).length),piv,free,k:M.slice(0,st).map(r=>[r.at(-1),...free.map(j=>q(-r[j][0],r[j][1]))].map(x=>x.map(String)))};
}
const result=[prep([...list,"1347562"]),prep([...list,"1347256"])];
if(result.some(t=>t.N!==350||t.v.length!==26||t.piv.length!==23||t.free.join()!=="23,24,25")||
 JSON.stringify(result[0].k.toSorted())!==JSON.stringify(result[1].k.toSorted()))throw Error("carrier comparison");
const V16=result.map(t=>t.k.map(row=>row.map(([a,b])=>{
 const n=Number(a),z=Number(b);
 if(16%z)throw Error("denominator");
 return n*(16/z);
})));
function x16(i,d,h,y,c) {
 return V16[i].map(([a,b,e,f])=>a*d+b*(h-y)+e*2*y+f*c)
  .concat(16*(h-y),32*y,16*c);
}


const mod=(a,b)=>(a%b+b)%b;
const value=(i,t,f,z,u,h)=>{const T=21*t;return x16(i,20*T+21*f,h,10*T+2*z-3*h,5*h-12*T+u);};
function compile(i){
 const M=result[i].sz.map(x=>336/x),key=(v,sgn)=>v.map((w,j)=>mod(sgn*w,M[j])).join(",");
 const R=new Map();
 for(let t=0;t<16;t++)for(let h=0;h<336;h++){
  const k=key(value(i,t,0,0,0,h),1);if(!R.has(k))R.set(k,[]);R.get(k).push([t,h]);
 }
 return f=>{
  const Q=[];
  for(let z=Math.ceil(63*f/13);z<=6*f;z++){
   const lo=Math.max(8*z-63*f,105*f-24*z),hi=Math.min(2*z-21*f,21*f-6*z);
   for(let u=lo;u<=hi;u++)for(const [t,h] of R.get(key(value(i,0,f,z,u,0),-1))??[])Q.push([z,u,t,h]);
  }
  return Q;
 };
}

function signature(i,t,k,z){
 const R=value(i,t,10,z,-126,21*k).map((w,j)=>w*result[i].sz[j]/336);
 const keys=result[i].v.map(key=>orbit(key).map(u=>u.join("")).sort()[0]);const out=new Map();
 for(let j=0;j<R.length;j++)out.set(keys[j],(out.get(keys[j])??0)+R[j]);
 return [...out.entries()].sort((a,b)=>a[0].localeCompare(b[0]));
}

const sg=GA.filter(([h])=>gp.concat([V]).some(t=>t.join()===h.join()));
if(sg.length!==7)throw Error("Singer group");
function singer(w){
 const K=[...list,w],P=new Set(K.flatMap(k=>orbit(k).map(x=>x.join())));
 const Q=[],seen=new Set();
 for(const p of perms)if(P.has(p.join())&&!seen.has(p.join())){
  const C=[...new Set(sg.map(([hi,ht])=>hi.map(i=>ht[p[i-1]-1]).join()))];
  C.forEach(x=>seen.add(x));const v=new Uint8Array(1225);for(const x of C)for(const j of cells(x.split(",").map(Number)))v[j]++;
  Q.push({key:p.join(""),C,v});
 }
 return Q;
}

function system(i){
 const P=new Set([...list,i?"1347256":"1347562"].flatMap(k=>orbit(k).map(x=>x.join(""))));
 const keys=[...P].sort(),IX=new Map(keys.map((x,j)=>[x,j])), n=keys.length;
 const parts=[],seen=new Set();
 for(const [gi,gt] of GA){
  const Q=result[i].v.map(x=>O.get(ix.get([...x].map(Number).join(","))).map(VV=>IX.get(gi.map(j=>gt[perms[VV][j-1]-1]).join(""))).sort((a,b)=>a-b));
  if(Q.flat().some(x=>x===undefined))throw Error("undefined index");
  const sig=Q.map(x=>x.join(",")).sort().join("|");if(!seen.has(sig)){seen.add(sig);parts.push(Q);}
 }
 if(parts.length!==8||n!==350)throw Error("profile size");
 const U=Array.from({length:1225},()=>new Int32Array(n+11));
 for(let j=0;j<n;j++)for(const k of cells([...keys[j]].map(Number)))U[k][j]++;
 for(let k=0;k<1225;k++){U[k][n]=-20*desired[k];U[k][n+10]=10*desired[k];}
 const profile=(t,k,z)=>value(i,t,10,z,-126,21*k).map((w,j)=>w*result[i].sz[j]/336);
 const a=profile(0,0,51),b=profile(1,0,51),c=profile(0,1,51),d=profile(0,0,54);
 parts.forEach((Q,h)=>Q.forEach((V,j)=>{
  const R=new Int32Array(n+11);
  for(const v of V)R[v]=1;
  R[n]=a[j]-b[j];R[n+1]=a[j]-c[j];R[n+2+h]=a[j]-d[j];R[n+10]=a[j];U.push(R);
 }));
 return {U,n};
}
function filterMasks(i,p){
 const {U,n}=system(i), m=n+11,A=U.map(r=>Int16Array.from(r,x=>mod(x,p))), inv=Array(p).fill(0);for(let a=1;a<p;a++)for(let b=1;b<p;b++)if(a*b%p===1)inv[a]=b;
 let pos=0;
 for(let j=0;j<n;j++){
  let h=pos;while(h<A.length&&!A[h][j])h++;if(h===A.length)continue;
  [A[h],A[pos]]=[A[pos],A[h]];const R=A[pos],x=inv[R[j]];for(let k=j;k<m;k++)R[k]=R[k]*x%p;
  for(let a=pos+1;a<A.length;a++){const s=A[a][j];if(!s)continue;const V=A[a];V[j]=0;for(let k=j+1;k<m;k++)V[k]=(V[k]+(p-s)*R[k])%p;}
  pos++;
 }
 const B=A.slice(pos).map(x=>[...x.slice(n)]).filter(x=>x.some(Boolean));
 const masks=[];
 for(let mask=0;mask<256;mask++){
  const C=B.map(r=>[r[0],r[1],mod(r[10]-r.slice(2,10).reduce((s,x,i)=>s+x*(mask>>i&1),0))]);
  let good=false;
  outer:for(let t=0;t<p;t++)for(let k=0;k<p;k++)if(C.every(([a,b,c])=>(a*t+b*k-c)%p===0)){good=true;break outer;}
  if(good)masks.push(mask);
 }
 return {p,rank:pos,masks};
}

function rank53(w){
 const Q=singer(w),n=Q.length;
 const A=Array.from({length:1225},(_,j)=>Q.map(x=>x.v[j]%5));let k=0;
 for(let j=0;j<n;j++){
  let h=k;while(h<A.length&&!A[h][j])h++;if(h===A.length)continue;
  [A[h],A[k]]=[A[k],A[h]];const z=[0,1,3,2,4][A[k][j]];
  for(let i=k+1;i<A.length;i++)if(A[i][j]){const c=5-A[i][j]*z%5;for(let l=j;l<n;l++)A[i][l]=(A[i][l]+c*A[k][l])%5;}
  k++;
 }return [n,k];
}
const fbad=[1,2,3,5,6,9,10];
for(let i=0;i<2;i++){
 if(rank53(i?"1347256":"1347562").join()!=="56,53")throw Error("Singer rank");
 const get=compile(i), counts=fbad.map(f=>get(f).length);
 if(counts.join()!=="0,0,0,0,0,0,2048"||
 get(10).some(([z,u,t,h])=>z<49||z>56||u!==-126||h%21))throw Error("periodic orbit norm");
 const key=i?"1347256":"1347562";
 for(const [t,k,z] of [[0,0,49],[1,0,49],[0,1,49],[0,0,50]]){
  if(new Map(signature(i,t,k,z)).get(key)!==56*k)throw Error("common k");
  const m=value(i,t,10,z,-126,21*k),j=result[i].v.indexOf("1235476");
  if(m[j]/16!==21*t+63-z||result[i].sz[j]!==21)throw Error("z congruence");
 }
 const v=filterMasks(i,2);
 if(v.rank!==344||v.masks.length)throw Error("conjugate binary test");
}

```
