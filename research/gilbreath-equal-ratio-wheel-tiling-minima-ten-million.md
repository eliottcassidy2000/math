# Equal-ratio tiling-wheel minima through ten million

The [previous exact scan](https://github.com/eliottcassidy2000/math/blob/1cdbb3b32e024bd86e37e0dff3ca05dae8c3201c/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md) closes the minima up to one million. Extending to ten million finds **1,344 additional tiling primes**. Every one has exact minimum (p−1)/8−1 for the equal filler/scale prefix with full continuations. Five new primes evade every dyadic character test; four close with an auxiliary-field character and one needs the quotient-log carry test. No claim is made about all primes.

The tiling criterion and upper construction are unchanged: the mask {1,...,8} has three vanishing dyadic levels, and a full tiling can be arranged to contain the prefix tile −6{1,...,8}. Drop it. The only possible improvement uses exactly (p−1)/8−2 continuations and must partition the nonzero complement. A nontrivial character with zero tile sum and nonzero prefix sum forbids that partition, even in an auxiliary finite field.

| p | Generator | Auxiliary field order | Image of generator | Prefix sum | Minimum |
|---:|---:|---:|---:|---:|---:|
|1223897|3|709|422|567|152986|
|1374497|3|2593|892|2227|171811|
|2482553|3|149|4|33|310318|
|3771017|3|739|719|342|471376|
|4812713|3|quotient-log carry| | |601588|

The last wheel has n=(p−1)/8=601589 (prime), with all eight stem counts equal to two. The [quotient moment system](https://github.com/eliottcassidy2000/math/blob/cf8b02a146f073d978e74254d75750edfa3ebfe5/research/gilbreath-quotient-log-moments-close-two-equal-ratio-wheel-exceptions.md) forces the least nonnegative counts
```
591438 297594 465716 378860 415625 360801 397622 100287
```
Their integer sum is 3,007,943=5n−2, not n−2. The residue solution is unique, and any candidate count is at most n−2, so the partition is impossible. The lower-bound proof at this wheel does not require proving that no other auxiliary field can see it.

## Replay

The scan visits primes p≡1 mod 8 because the mask size is eight, and uses binary exponentiation with exact Number products below 2^53 in this range. The auxiliary routine uses baby-step giant-step only on the 24 named residues; it also allows a first-moment fallback, not used in the four listed certificates. The quotient check is the earlier nine-equation integer replay.

```js
function scan(N,from=1000000){
const comp=new Uint8Array(N+1);for(let d=2;d*d<=N;d++)if(!comp[d])for(let k=d*d;k<=N;k+=d)comp[k]=1;
function pw(a,n,p){let r=1;while(n){if(n%2)r=r*a%p;a=a*a%p;n=Math.floor(n/2);}return r;}
function van(ex,j){const m=2**j,h=m/2,A=new Map;for(const x of ex){const r=x%m,k=r%h;A.set(k,(A.get(k)||0)+(r<h?1:-1));}return [...A.values()].every(a=>!a);}
let total=0,odd=0,exceptions=[],split={};
const P=[60,58,57,55,54,52,51,49,48,42,36,30,24,18,12,6];
for(let p=1+8*Math.ceil((from-1)/8);p<=N;p+=8){
 if(comp[p])continue;
 let n=p-1,w=1,h=0;while(!(n%2)){n/=2;w*=2;h++;}
 let g=2;while(pw(g,(p-1)/2,p)!==p-1)g++;
 const R=pw(g,n,p),ix=new Map();let t=1;for(let j=0;j<w;j++){ix.set(t,j);t=t*R%p;}
 const E=Array.from({length:8},(_,i)=>ix.get(pw(i+1,n,p)));const L=[];for(let j=1;j<=h;j++)if(van(E,j))L.push(j);
 if(L.length!==3)continue;
 total++;let a=L.join(',');split[a]=(split[a]||0)+1;
 const F=P.map(x=>ix.get(pw(p-x,n,p)));if(L.every(j=>van(F,j))){exceptions.push(p);}
}
return {total,exceptions,split};}
function witness(p,limit=5000){
function pw(a,n,p){let r=1;while(n){if(n%2)r=r*a%p;a=a*a%p;n=Math.floor(n/2);}return r;}
function prime(q){for(let d=2;d*d<=q;d++)if(q%d===0)return false;return q>1;}
let n=p-1,fs=[];for(let d=2;d*d<=n;d++)if(n%d===0){fs.push(d);while(n%d===0)n/=d;}if(n>1)fs.push(n);
let g=2;while(fs.some(d=>pw(g,(p-1)/d,p)===1))g++;
const P=[60,58,57,55,54,52,51,49,48,42,36,30,24,18,12,6];
const vals=[1,2,3,4,5,6,7,8,...P.map(a=>p-a)];
const logs=Array(vals.length).fill(-1);const M=Math.ceil(Math.sqrt(p-1)),baby=new Map();let x=1;for(let i=0;i<M;i++){baby.set(x,i);x=x*g%p;}const h=pw(g,p-1-M,p);
for(let i=0;i<vals.length;i++){let y=vals[i];for(let j=0;logs[i]<0&&j<=M;j++){if(baby.has(y))logs[i]=((j*M)+baby.get(y))%(p-1);y=y*h%p;}if(pw(g,logs[i],p)!==vals[i])throw Error("log");}
function test(q,z){let A=0,B=0,derA=0,derB=0;for(let i=0;i<logs.length;i++){const y=pw(z,logs[i],q);if(i<8){A=(A+y)%q;derA=(derA+(logs[i]%q)*y)%q;}else{B=(B+y)%q;derB=(derB+(logs[i]%q)*y)%q;}}return [A,B,derA,derB];}
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let q=2;q<=limit;q++)if(prime(q)){
 const d=gcd(q-1,p-1),S=new Set;
 for(let b=1;b<q;b++){const z=pw(b,(q-1)/d,q);if(S.has(z))continue;S.add(z);const [A,B,Ad,Bd]=test(q,z);
 if(z!==1&&!A&&B)return {p,g,q,z,B,kind:"character"};
 if((p-1)%q===0&&!A&&!Ad&&!B&&Bd)return {p,g,q,z,Bd,kind:"first moment"};
 if(S.size===d)break;
 }
}
return {p,g,missing:true};
}

const prefix=[-60,-58,-57,-55,-54,-52,-51,-49,-48,-42,-36,-30,-24,-18,-12,-6];
function check(p,g){
 const n=(p-1)/8,L=new Int32Array(p);let x=1;
 for(let j=0;j<p-1;j++){if(j&&x===1)throw Error('not generator');L[x]=j;x=x*g%p;}
 if(x!==1)throw Error('bad order');
 const e=[];for(let i=1;i<=8;i++){let j=L[i];if(e[j%8]!==undefined)throw Error('not transversal');e[j%8]=j;}
 const stem=Array(8).fill(0),count=Array(8).fill(0);
 for(const a of prefix){let j=L[p+a];count[j%8]++;stem[j%8]+=Math.floor(j/8);}
 if(count.some(x=>x!==2))throw Error('unequal counts');
 const A=Array.from({length:8},(_,r)=>[...Array.from({length:8},(_,c)=>(c+e[(r-c+8)%8]-r)/8),1,n*(n-1)/2-stem[r]]);
 A.push([1,1,1,1,1,1,1,1,0,n-2]);
 function inv(x,m){let a=x,b=m,v=1,w=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[v,w]=[w,v-q*w];}return a===1?(v%m+m)%m:0;}
 let all=Array(9).fill(0),M=1,r=n;
 for(let q=2;r>1;q++){
  if(r%q)continue;
  let m=1;while(r%q===0){r/=q;m*=q;}
  const mod=x=>(x%m+m)%m,B=A.map(a=>a.map(mod));
  for(let j=0;j<9;j++){
   const i=B.findIndex((a,k)=>k>=j&&inv(a[j],m));if(i<0)throw Error('singular');
   [B[i],B[j]]=[B[j],B[i]];const v=inv(B[j][j],m);
   B[j]=B[j].map(a=>mod(a*v));
   for(let i=0;i<9;i++)if(i!==j){const f=B[i][j];B[i]=B[i].map((a,k)=>mod(a-f*B[j][k]));}
  }
  all=all.map((x,i)=>x+M*mod((B[i][9]-x)*inv(M%m,m)));M*=m;
 }
 return {p,n,counts:all.slice(0,8),sum:all.slice(0,8).reduce((a,b)=>a+b,0)};
}

const R=scan(10000000);
if(R.total!==1344||String(R.exceptions)!=="1223897,1374497,2482553,3771017,4812713")throw Error('scan');
const W=R.exceptions.slice(0,4).map(p=>witness(p,3000));
if(String(W.flatMap(({q,z,B})=>[q,z,B]))!=="709,422,567,2593,892,2227,149,4,33,739,719,342")throw Error('characters');
const Q=check(4812713,3);
if(Q.sum!==5*Q.n-2||Q.n!==601589)throw Error('carry');
console.log(R,W,Q);
```

This extends the finite census of a synthetic wheel model, not the consecutive-prime question.
