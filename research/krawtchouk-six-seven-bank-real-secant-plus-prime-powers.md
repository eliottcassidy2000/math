# A real obstruction removes the constant-agreement branch of the six/seven bank

The [fixed six/seven bank](https://github.com/eliottcassidy2000/math/blob/b6e8f433e4b11a0416ea1a257bbc09a421265f91/research/krawtchouk-universal-six-seven-bank-crt-coverage.md) had two possible ambiguity types, E (equal signed amplitudes) and P (equal signed first-order reports). **Type E has no nonreflected integral ambiguity at any integer dimension m≥10**, not just triangular dimensions. For m≥1024 it has no real distinct-square solution at all. Thus only P needs a local test. Combining this with prime-power refinement certifies more than **99.9999976%** of triangular orders for the single bank {0,1,6,7,m−1,m}. Direct exact replay finds no failure through m=28,680, the triangular dimension for t=240 in m=t(t−1)/2. This does not prove the single bank works on every order.

## A real sign certificate

Write H=u²+v² and Z=uv. Use h=H/m, b=Z/m, t=1/m and define
```
A=15−40t, B=45−210t+184t²,
D=21−70t, G=105−630t+784t², I=−105+840t−1764t²+720t³.
```
For u²≠v², the first divided difference in E gives b²=h²−Ah+B. Because U=u²,V=v² are nonnegative, 0≤b²≤h²/4. In the range 0≤t≤1/1024 one has A≤15 and B>0, so h≤20. Reduce the other divided difference modulo the first:
```
0 = c₀ + c₁ b
c₀ = −h³+2Ah²+(G−2B−DA)h+DB+I
c₁ = (A−D)h+G−B.
```
It would follow that c₀²−c₁²b²=0. The exact interval certificate below rules this out on the full feasible rectangle: of 81,920 rational boxes, 57,440 fail the b² bounds and the remaining 24,480 have strictly positive lower endpoints for c₀²−c₁²b². Intervals are integer multiples of 2^−40, with outward rounding performed by signed integer division. In the finite tail 10≤m<1024, hashing (P₆,P₇) within each shell parity finds no distinct-square repetition. Reflection and degenerate report cases in the triangular bank still use the original nonvanishing result.

## What remains on the arithmetic side

The prime-power test simply lifts each residue triple (m,u,v) one digit at a time and filters by the original **P** equations. The tuples (modulus, period of t, surviving t classes) at the refined places are (4096,8192,144), (729,729,342), (625,625,625), (343,343,294), (121,121,55), (169,169,52), (289,289,68), (361,361,80). Multiply their fractions and the old P fractions for 23,29,31,37,41,43,47. The fraction left undecided is about 2.35471664×10^−8, roughly 31 times smaller than the previous two-branch bound. This is a deterministic periodic certificate, not a claim about the frequency of real collisions.

The direct replay hashes the equal-linear pair (P₆/u,P₇/u) in exact rational form and the equal-amplitude pair (P₆,P₇) in integer form. This makes the replay linear in the number of marked shells rather than quadratic in their pair count. It handles 2,304,186 shells across 236 dimensions. A shared positive real geometry can delete an entire residue-consistent branch, just as in the [Mondrian contact uniqueness test](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md); here it is a strict secant inequality rather than a flow–potential pairing.

### Real cells

```js
console.log((()=>{
const S=1n<<40n;
const lo=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b), hi=(a,b)=>-lo(-a,b);
const c=x=>[BigInt(x)*S,BigInt(x)*S],rat=(i,j)=>[lo(BigInt(i)*S,BigInt(j)),hi(BigInt(i)*S,BigInt(j))];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
function mul(a,b){let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((x,y)=>x<y?-1:x>y?1:0);return [lo(x[0],S),hi(x[3],S)];}
const scale=(n,x)=>mul(c(n),x),sq=x=>x[0]>=0n?mul(x,x):x[1]<=0n?mul(neg(x),neg(x)):[0n,[hi(x[0]*x[0],S),hi(x[1]*x[1],S)].reduce((a,b)=>a>b?a:b)];
let fail=[],cut=0,proved=0;
for(let j=0;j<16;j++){
 const t=[rat(j,16384)[0],rat(j+1,16384)[1]], t2=sq(t),t3=mul(t2,t);
 const A=sub(c(15),scale(40,t)), B=add(sub(c(45),scale(210,t)),scale(184,t2)),
       D=sub(c(21),scale(70,t)), G=add(sub(c(105),scale(630,t)),scale(784,t2)),
       I=add(sub(add(c(-105),scale(840,t)),scale(1764,t2)),scale(720,t3));
 for(let k=0;k<20*256;k++){
  const h=[rat(k,256)[0],rat(k+1,256)[1]], h2=sq(h), b2=add(sub(h2,mul(A,h)),B);
  if(b2[1]<0n || b2[0]>scale(1,h2)[1]/4n){cut++;continue;}
  const c0=add(add(mul(h,add(mul(h,sub(scale(2,A),h)),sub(sub(G,scale(2,B)),mul(D,A)))),mul(D,B)),I),
        c1=add(mul(sub(A,D),h),sub(G,B));
  if(sub(sq(c0),mul(sq(c1),b2))[0]>0n)proved++;else fail.push([j,k]);
 }
}return {cut,proved,fail:fail.length,range:fail.slice(0,10)};
})());
```

### Small dimensions

```js
console.log((()=>{
const hits=[];
for(let m=10;m<1024;m++){const M=BigInt(m), A=15n*M-40n,B=45n*M*M-210n*M+184n,C=-15n*M*(M-2n)*(M-4n),D=21n*M-70n,G=105n*M*M-630n*M+784n,I=-105n*M**3n+840n*M*M-1764n*M+720n,seen=[new Map,new Map];for(let j=0;j<=m;j++){const u=M-2n*BigInt(j),U=u*u,e=((U-A)*U+B)*U+C,o=u*(((U-D)*U+G)*U+I),k=e+","+o,b=seen[j%2];if(b.has(k)){const v=b.get(k);if(v*v!==U)hits.push([m,Number(v),Number(u)]);}b.set(k,u);}}
return hits;
})());
```

### Prime-power obstruction counts

```js
console.log((()=>{
function F(m,u,v,q){
 const red=x=>(x%q+q)%q;
 const H=red(u*u+v*v),Z=red(u*v),A=red(15*m-40),B=red(45*m*m-210*m+184),C=red(-15*m*(m-2)*(m-4)),D=red(21*m-70),G=red(105*m*m-630*m+784),I=red(-105*m*m*m+840*m*m-1764*m+720);
 const h2=red(H+Z),h4=red(H*H+H*Z-Z*Z),h6=red(H*H*H+H*H*Z-2*H*Z*Z-Z*Z*Z);
 return [red(H*H-Z*Z-A*H+B),red(h6-D*h4+G*h2+I),red(Z*(h4-A*h2+B)-C),red(H*H-Z*Z-D*H+G)];
}
let rows=[];
for(const [p,q] of [[2,4096],[3,729],[5,625],[7,343],[11,121],[13,169],[17,289],[19,361]]){
 let old=1,bank=[[0,0,0]];
 while(old<q){let w=old*p,nb=[],L=p===2?2*w:w,ts=new Set(Array.from({length:L},(_,i)=>i*(i-1)/2%w));
 for(const [m,u,v] of bank)for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
  let M=m+a*old,U=u+b*old,V=v+c*old;if(!ts.has(M)||(p===2&&w>=4&&(U%2!==M%2||(U-V)%4!==0)))continue;
  let f=F(M,U,V,w);if(!f[2]&&!f[3])nb.push([M,U,V]);
 }bank=nb;old=w;
 }
 let L=p===2?2*q:q, T=new Set(bank.map(row=>row[0])),n=Array.from({length:L},(_,i)=>i*(i-1)/2%q).filter(m=>T.has(m)).length;rows.push([p,q,L,n]);
}return rows;
})());
```

### Direct shell replay

```js
console.log((()=>{
let pairs=0,classes=0,max=0;
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
for(let t=5;t<=240;t++){
 let m=t*(t-1)/2,M=BigInt(m); const e=[new Map,new Map],p=[new Map,new Map];
 const A=15n*M-40n,B=45n*M*M-210n*M+184n,C=-15n*M*(M-2n)*(M-4n),
       D=21n*M-70n,G=105n*M*M-630n*M+784n,I=-105n*M**3n+840n*M*M-1764n*M+720n;
 for(let j=0;j<=m;j++){
 let u=BigInt(m-2*j),U=u*u,E=((U-A)*U+B)*U+C,R=((U-D)*U+G)*U+I;
 let key=E+","+u*R, old=e[j%2].get(key);
 if(old!==undefined)throw Error(["E",m,old,j]);
 e[j%2].set(key,j);
 if(u!==0n){
  let g=gcd(u,E)*(u<0n?-1n:1n);
  key=E/g+","+u/g+","+R;old=p[j%2].get(key);
  if(old!==undefined)throw Error(["P",m,old,j]);
  p[j%2].set(key,j);
 }
 pairs++; } classes++;max=m;
}return {pairs,classes,max};
})());
```
