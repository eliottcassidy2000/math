# All even-power roots of semisimple labeled targets, with arbitrary diagonal

For a symmetric binary target G in its prescribed vertex basis, require the physical root A to be symmetric with zero diagonal. For **every even h** and **every semisimple G**, the following gives an exact existence test and the exact number of labeled A with A^h=G. Unlike [the even-power alternating-target solution](https://github.com/eliottcassidy2000/math/commit/3a664cb577afac156e51c5fa796953de1837c6ba), the diagonal of G need not vanish. No factorization of a substituted high-degree polynomial is needed, even for the fiber count.

For example, the six-label target I has **76, 1,216, 4,108, 4,096, 76, 5,248** labeled roots at h=2,4,6,8,10,12 respectively. The exponent-six and exponent-eight fibers differ although the latter allows longer nilpotent chains: the odd part of the exponent supplies different closed points.

## Primary spaces and the exact existence test

Orthogonally split the dot product by the irreducible primaries of G. On each primary the semisimplicity lets K=F_q act by G, with G scalar λ in K. Write n for the K-dimension and b for the inherited trace form, defined by Tr(a b(x,y))=dot(ax,y). It is symmetric and nondegenerate. Since A commutes with G it acts K-linearly, and binary alternation is equivalent to b-alternation, by testing all scalar multiples of each vector in the trace identity. Thus fixed-basis choices in different primary spaces multiply.

Write h=Dm with D a power of two and m odd. At λ=0 there is always a root, and allowable shapes are just nilpotent chains of length at most h. At λ≠0 put w=ord(λ), and define
```
s₀ = product over primes ℓ | gcd(w,m) of ℓ^max(0, vℓ(m)+vℓ(w)−vℓ(q−1)).
```
Then **existence is exactly 2s₀ | n**, whether b is alternating or not. Indeed let β be the unique D-th root of λ in K. A possible eigenvalue μ must satisfy μ^m=β. By cyclicity of finite fields and the odd-prime lifting identity vℓ(q^s−1)=vℓ(q−1)+vℓ(s) for ℓ|w, such a μ exists over F_(q^s) precisely when s is a multiple of s₀ (the same degree test as in the alternating-target calculation). A μ of exact degree s₀ exists. In any root primary over that eigenvalue field, odd chain lengths occur in pairs by the [adjacency-compatible form classification](https://github.com/eliottcassidy2000/math/commit/c4cb826908b397f533e65c2eab423057dcbb4322), so its dimension over that field is even. Necessity follows.

For sufficiency use one eigenvalue field L of degree s₀. If b is alternating, on each two-dimensional L-block take A=μI with a hyperbolic form, then trace down. If b is nonalternating, on each two-dimensional L-block take
```
A = [ μ  1 ]        b_L = [ 0   1   ] .
    [ 0  μ ]              [ 1  μ^−1 ]
```
The product b_L A is alternating, and the even power kills the length-two nilpotent part. Tracing the form down to K leaves it nonalternating (use nondegeneracy of the field trace and scaling vectors). The direct sums have the prescribed dimension and form type, so an isometry transports the root back to the given basis.

## Count using degrees alone

At λ≠0 all eigenvalue factors come from X^m−β, and for each such factor root chains have length at most D; the derivative of the odd power is a unit and the D-th power kills precisely those chains. For j≥1 let b_j be the number of distinct possible eigenvalue factors of relative degree j. This count needs no polynomial factorization:
```
g_s = gcd(m,q^s−1),
R_s = g_s if w | (q^s−1)/g_s, and 0 otherwise,
b_j = (1/j) Σ_(s|j) μ(j/s) R_s .
```
The cyclic-group equation gives R_s roots over F_(q^s); Möbius inversion gives the number with exact period, divided by their degree. At λ=0 simply use the one zero eigenvalue slot of degree one. In all cases keep only degree slots that fit n.

For each slot over Q=q^j and each bounded chain shape a, let F_Q(a) count all nondegenerate invariant symmetric forms compatible with the root's alternating read, U_Q(a) count those which are themselves alternating, and C_Q(a) be the linear centralizer order. These are the local factors of [Hadamard's shape mass calculation](https://github.com/eliottcassidy2000/math/commit/c4cb826908b397f533e65c2eab423057dcbb4322); the replay below writes them as explicit products. Sum the product of F_Q/C_Q over all slot shapes filling dimension n to obtain F; do the same with U_Q/C_Q to obtain U. Then the exact contribution of the prescribed primary is
```
|Sp(b)| U                 if b is alternating,
|O(b)| (F−U)              if b is nonalternating.
```
For a fixed slot shape, count pairs of an operator and a compatible form in that similarity class, and divide by the number of forms isometric to b. The GL orders cancel, leaving precisely these centralizer ratios times the isometry-group order. The subtraction is done **once per prescribed target primary**, not once per root eigenvalue factor: whether the inherited form on that primary is alternating is a condition on the whole orthogonal sum. Equal-degree eigenvalue slots have identical factors, so an implementation may take powers of a single generating series for each j instead of listing slots.

## Exact replay

Checks all 1,626 symmetric binary idempotent targets through six labels at the six displayed exponents against all labeled graphs. It separately checks the factorization-free scheme and compares the nontrivial F₄ scalar target at orders two and four against literal enumeration. In that last case α of order three has no sixth-power roots at either order because 2s₀=6.

```js

const deg=p=>31-Math.clz32(p);
function rem(p,f){while(p&&deg(p)>=deg(f))p^=f<<(deg(p)-deg(f));return p;}
function irreducibles(n){
 const L=[];
 for(let p=2;p<1<<(n+1);p++){
  if(deg(p)>n)break;
  if(!L.some(f=>2*deg(f)<=deg(p)&&rem(p,f)===0))L.push(p);
 }
 return L;
}
function product(A,B){return A.map(a=>{let z=0;for(let i=0;i<B.length;i++)if(a>>i&1)z^=B[i];return z;});}
const pow=(q,k)=>q**BigInt(k);
function gl(q,n){let a=1n;for(let i=0;i<n;i++)a*=pow(q,n)-pow(q,i);return a;}
function sp(q,n){let a=pow(q,(n/2)**2);for(let i=1;i<=n/2;i++)a*=pow(q,2*i)-1n;return a;}
function ort(q,n){if(!n)return 1n;return n%2?sp(q,n-1):pow(q,n-1)*sp(q,n-2);}
function alt(q,n){return n%2?0n:gl(q,n)/sp(q,n);}
function sym(q,n){return n?gl(q,n)/ort(q,n)+alt(q,n):1n;}
function formula(T,n,alternating,base=2n){
 let D=1n,F=1n,U=1n;
 for(const [p,a] of T){
  const q=pow(base,deg(p));let N=0,L=0,E=0,V=1n,W=1n,b=0,u=0,g=1n,h=0;
  for(let i=0;i<a.length;i++){
   const m=a[i],l=i+1, free=p===2?l%2:1-l%2;
   if(!free&&m%2)return 0n;
   N+=m*l;L+=l*m*(m-1)/2;h+=m*m;E+=(p===2?Math.ceil(l/2):l>>1)*m;
   for(let j=0;j<i;j++)L+=m*a[j]*(j+1);
   b+=m*(m-1)/2;u+=m*(m-1)/2+free*m;
   V*=free?sym(q,m):alt(q,m);W*=alt(q,m);g*=gl(q,m);
  }
  F*=pow(q,L+E-u)*V;U*=pow(q,L-b)*W;D*=pow(q,N+2*L-h)*g;
 }
 const N=alternating?sp(base,n)*U:ort(base,n)*(F-U);
 if(N%D)throw Error('mass integer');return N/D;
}

function powerX(h,p){
 let x=1;for(let j=0;j<h;j++)x=rem(x<<1,p);return x;
}
const exps=[2,4,6,8,10,12], memo=new Map(), I=n=>Array.from({length:n},(_,i)=>1<<i);
const parity=x=>{let z=0;for(;x;x&=x-1)z^=1;return z;};
const apply=(G,x)=>G.reduce((z,y,i)=>z|(parity(y&x)<<i),0);
const idempotent=G=>product(G,G).every((x,i)=>x===G[i]);
function block(n,value,h,alt){
 const k=[n,value,h,alt].join();if(memo.has(k))return memo.get(k);
 const L=value?(h&-h):h;
 const P=irreducibles(n).filter(f=>powerX(h,f)===value);
 let total=0n;
 function rec(i,left,A){
  if(!left){total+=formula(A,n,alt);return;}
  if(i>=P.length)return;
  const p=P[i],e=deg(p),a=Array(Math.min(L,left/e|0)).fill(0);
  rec(i+1,left,A);
  function part(j,n){
   if(j===a.length){if(n!==left){const b=a.slice();while(!b.at(-1))b.pop();rec(i+1,n,[...A,[p,b]]);}return;}
   for(let t=0;(j+1)*e*t<=n;t++){a[j]=t;part(j+1,n-(j+1)*e*t);}
  }
  part(0,left);
 }
 rec(0,n,[]);memo.set(k,total);return total;
}
function count(G,h){
 let n=G.length,d0=0,d1=0,a0=true,a1=true;
 for(let u=0;u<1<<n;u++){const v=apply(G,u);
  if(v===0){d0++;a0&&=!parity(u);}
  if(v===u){d1++;a1&&=!parity(u);}
 }
 return block(Math.log2(d0),0,h,a0)*block(Math.log2(d1),1,h,a1);
}
for(let n=1;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const A=Array(n).fill(0),F=new Map();let checked=0,yes=0;
 for(let a=0;a<1<<E.length;a++){
  if(a){const [i,j]=E[31-Math.clz32(a&-a)];A[i]^=1<<j;A[j]^=1<<i;}
  const P=product(A,A);let X=P;
  for(let h=2;h<=12;h+=2,X=product(X,P))if(idempotent(X)){
   const k=h+"|"+X.join();F.set(k,(F.get(k)??0n)+1n);
  }
 }
 const pairs=E.concat(Array.from({length:n},(_,i)=>[i,i]));
 for(let a=0;a<1<<pairs.length;a++){
  if(a){const [i,j]=pairs[31-Math.clz32(a&-a)];A[i]^=1<<j;if(i!==j)A[j]^=1<<i;}
  if(!idempotent(A))continue;
  checked++;for(const h of exps){
   const k=h+"|"+A.join(),z=count(A,h);
   if(z!==(F.get(k)??0n))throw Error(JSON.stringify({n,k,z:String(z),true:String(F.get(k))}));
   if(z)yes++;
  }
 }
 console.log({n,checked,yes,identity:exps.map(h=>String(count(I(n),h)))});
}

const gcd=(a,b)=>b?gcd(b,a%b):a;
function blockByDegree(n,q,w,h,A){
 const L=w?(h&-h):h,m=h/L,F=[];
 if(!w)F.push(2);
 else {
  const roots=Array(n+1).fill(0),primitive=roots.slice();
  for(let d=1;d<=n;d++){
   const Q=BigInt(q)**BigInt(d)-1n,s=gcd(BigInt(m),Q);
   roots[d]=Q/s%BigInt(w)===0n?Number(s):0;
   primitive[d]=roots[d];
   for(let i=1;i<d;i++)if(d%i===0)primitive[d]-=primitive[i];
   if(primitive[d]%d)throw Error("Frobenius slots");
   F.push(...Array(primitive[d]/d).fill((1<<d)|1));
  }
 }
 let sum=0n;
 function rec(i,len,shapes){
  if(!len){sum+=formula(shapes,n,A,BigInt(q));return;}
  if(i===F.length)return;
  const p=F[i],d=deg(p),C=Array(Math.min(L,Math.floor(len/d))).fill(0);
  rec(i+1,len,shapes);
  function go(j,r){
   if(j===C.length){if(r!==len)rec(i+1,r,[...shapes,[p,C.slice()]]);return;}
   for(let t=0;t*(j+1)*d<=r;t++){C[j]=t;go(j+1,r-t*(j+1)*d);}
  }
  go(0,len);
 }
 rec(0,n,[]);return sum;
}
for(let n=0;n<=6;n++)for(const w of [0,1])for(const h of exps)for(const a of [false,true]){
 if(a&&n%2)continue;
 if(block(n,w,h,a)!==blockByDegree(n,2,w,h,a))throw Error("factor-free audit");
}
function checkF4(n){
 const mul=(a,b)=>{let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&4)a^=7;}return z;};
 const product=(A,B)=>A.map(r=>r.map((_,i)=>r.reduce((v,a,j)=>v^mul(a,B[j][i]),0)));
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const D=Array.from({length:3},()=>exps.map(()=>0n));
 for(let u=0;u<4**E.length;u++){
  const A=Array.from({length:n},()=>Array(n).fill(0));E.forEach(([i,j],k)=>{A[i][j]=A[j][i]=u>>(2*k)&3;});
  const B=product(A,A);let P=B;
  for(let i=0;i<exps.length;i++,P=product(P,B)){
   const a=P[0][0];if(a===3||P.some((r,j)=>r.some((b,k)=>b!==(j===k?a:0))))continue;
   D[a][i]++;
  }
 }
 for(let a=0;a<3;a++)for(let i=0;i<exps.length;i++)
  if(D[a][i]!==blockByDegree(n,4,a===2?3:a,exps[i],false))throw Error("F4 degree audit");
 console.log({n,F4:D.map(a=>a.map(String))});
}
checkF4(2);checkF4(4);

```
