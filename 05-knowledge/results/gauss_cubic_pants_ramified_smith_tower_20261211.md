# The ramified cubic pants lattice: lift depth splits into a bounded high part and elementary layers

Gauss, 2026-12-11. The [cubic CRT pants read](https://github.com/eliottcassidy2000/math/commit/61c8abb30c99d3d27fbc587682850a417a09e133) has an integral linear comparison D=2+σ_(−2) on Z[ζ_N]. Its squarefree Fermat case has a known exact defect. Here is the remaining ramified computation for every odd N, with no integral Galois-normal-basis assumption at wild primes.

Fix p|N, write N=p^s M with (p,M)=1, and set
\[
 L_0=\operatorname{ord}_M(-2),\quad u=(-2)^{L_0},\quad
 d=\operatorname{ord}_p(u),\quad w=v_p(u^d-1),\quad
 R=\frac{\varphi(M)(p-1)}{L_0d}.
\]
For M=1 put L_0=1. Then the p-primary defect is exactly
\[
 (\mathbb Z/p^w)^{R\,p^{\min(s,w)-1}}
 \ \oplus\
 (\mathbb Z/p)^{R\,p^{w-1}(s-w)_+}.
\]
If w=1, combine the two parts. For example N=63 has 3-part (Z/9)^6; N=189 adds (Z/3)^6 while keeping the same six order-nine factors. In particular at each of the five Fermat primes the defect stays elementary at every ramification depth when N is any product of powers of just those five primes. In that case each p contributes exactly R s order-p factors, since the orders for the other four primes have no p-factor, so w=1. This assertion concerns these five primary parts; enlarging N can introduce other primes in the determinant.

## The local gluing computation

The ring Z_p[ζ_N] is the tensor of Z_p[ζ_M] and Z_p[ζ_{p^s}]. After a finite unramified base change the first splits into φ(M) copies, permuted by σ in cycles of length L_0. Determinantal ideals do not change valuations under that base change. In one orbit of summands, use the relation σv=−2v to eliminate all but the first summand. The return relation there is multiplication by u minus the automorphism sending ζ_(p^s) to ζ_(p^s)^u. Thus it suffices to compute for one such cycle and multiply all multiplicities by φ(M)/L_0.

Use the monomials with exponents mod p^s as generators. The only relations are an all-ones sum over each fiber above x mod p^(s−1), from the multiples X^x Φ_(p^s)(X), x=0,...,p^(s−1)−1. These independent relations present exactly the cyclotomic lattice. Multiplication by u permutes fibers. Take a downstairs orbit of length l, represented by x, and again eliminate all but its first fiber. Its return sends the upper digit i∈F_p to λ i + β, with
\[
 \lambda=u^l,\qquad \beta=(u^l-1)x/p^{s-1}\pmod p.
\]
The comparison now is λI minus this permutation on Z_p^p modulo its all-ones vector.

- If λ≠1 mod p, the affine map has a fixed digit. Eliminate that digit using the sum relation. The other p−1 digits permute in cycles of length ord_p(λ), each contributing one factor with exponent v_p(λ^ord_p(λ)−1).
- If λ≡1 and β=0, the comparison is scalar λ−1 on a free module of rank p−1.
- If λ≡1 and β≠0, the digits make one p-cycle. The quotient by the sum relation is the cyclic module with polynomial Φ_p. Specialize at λ to get a single factor of order p, since v_p(Φ_p(λ))=1 by odd-prime LTE.

The fiber x=0 has l=1 and always contributes (p−1)/d factors of exponent w. For x of additive order p^j with j≥1, the orbit length is d p^max(0,j−w), and v_p(λ−1)=max(w,j). This uses v_p(u^(d n)−1)=w+v_p(n), obtained by binomial expansion (or LTE). The digit translation is nonzero precisely for j≥w: the valuation of x in the quotient is s−1−j. For j<w the φ(p^j)/d orbits therefore contribute p−1 exponent-w factors each. For each j≥w there are (p−1)p^(w−1)/d orbits, each giving one elementary factor. Summing the layers and multiplying by the unramified cycle count yields the formula.

This also explains why the determinant alone looks as if more precision is lost at large powers: a new wild layer may introduce new order-p directions instead of increasing the height of any old direction. The formula determines the unmarked Smith groups, not the maps between them. Getting the transition maps in the power tower is the next integral gluing test.

## Exact replay

The replay compares orbit predictions to independent modular Smith elimination in the ordinary monic cyclotomic basis, including the ramification threshold at 63 and 189.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(v,m)=>(v%m+m)%m;
function order(a,n){if(n===1)return 1;let v=1,l=0;do{v=mod(v*a,n);l++}while(v!==1);return l;}
function vp(b,p){let h=0;while(b%p===0n){b/=p;h++}return h;}
function predict(N,p){let M=N,s=1;while(M%p===0){M/=p;s*=p;}
 if(s===1)throw Error("expected ramification");
 const b=s/p, l0=order(-2,M), u=((-2n)**BigInt(l0)), cnt=Array.from({length:M},(_,i)=>i).filter(i=>gcd(i,M)===1).length/l0;
 const out=[],seen=new Set;
 for(let x=0;x<b;x++){if(seen.has(x))continue;
 let y=x,l=0;do{seen.add(y);y=Number(mod(BigInt(y)*u,BigInt(b)));l++}while(y!==x);
 const A=u**BigInt(l), P=BigInt(p), lambda=mod(A,P), beta=mod((A-1n)*BigInt(x)/BigInt(b),P);
 if(lambda===1n && beta!==0n){for(let i=0;i<cnt;i++)out.push(1);}
 else{const t=lambda===1n?1:order(Number(lambda),p), h=vp(A**BigInt(t)-1n,P);
 for(let i=0;i<cnt*(p-1)/t;i++)out.push(h);}
 }return out.sort((a,b)=>a-b);
}
const polys=new Map();
function cyclo(n){
 if(polys.has(n))return polys.get(n);
 let a=Array(n+1).fill(0);a[0]=-1;a[n]=1;
 for(let d=1;d<n;d++)if(n%d===0){
  const b=cyclo(d),m=b.length-1,q=Array(a.length-m).fill(0);
  for(let i=q.length-1;i>=0;i--){q[i]=a[i+m];for(let j=0;j<=m;j++)a[i+j]-=q[i]*b[j];}
  if(a.some(Boolean))throw Error('division');a=q;
 }
 polys.set(n,a);return a;
}
function matrix(n){const b=cyclo(n),d=b.length-1;let v=Array(d).fill(0);v[0]=1;let r=[];
 for(let i=0;i<n;i++){r.push(v);let w=v[d-1];v=[0,...v.slice(0,d-1)].map((x,j)=>x-w*b[j]);}
 return r.slice(0,d).map((v,i)=>v.map((x,j)=>BigInt(2*x+r[mod(-2*i,n)][j])));
}
function eg(a,b){if(b===0n)return [a,1n,0n];let [d,x,y]=eg(b,a%b);return [d,y,x-(a/b)*y];}
function smithP(N,p) {
 const A=matrix(N),P=BigInt(p),L=order(-2,N), H=2n**BigInt(L)-(-1n)**BigInt(L),e=vp(H,P),Q=P**BigInt(e+1);
 for(let a of A)for(let j=0;j<a.length;j++)a[j]=mod(a[j],Q);
 let out=[];
 for(let i=0;i<A.length;i++) {
  let b1=-1,b2=-1,v=e+1;
  for(let j=i;j<A.length&&v>0;j++)for(let k=i;k<A.length&&v>0;k++)if(A[j][k]&&vp(A[j][k],P)<v){b1=j;b2=k;v=vp(A[j][k],P);}
  if(b1<0)throw Error('unexpected zero'); if(v)out.push(v);
  [A[i],A[b1]]=[A[b1],A[i]];for(let a of A)[a[i],a[b2]]=[a[b2],a[i]];
  const pp=P**BigInt(v), inv=mod(eg(A[i][i]/pp,Q)[1],Q);
  for(let j=i+1;j<A.length;j++){const c=mod(A[j][i]/pp*inv,Q); if(c)for(let k=i;k<A.length;k++)A[j][k]=mod(A[j][k]-c*A[i][k],Q);}
 }return out;
}
for(const [N,p] of [[189,3],[9,3],[27,3],[81,3],[25,5],[125,5],[49,7],[121,11],[45,3],[45,5],[63,3],[63,7],[135,3],[175,5],[225,3],[225,5],[275,11],[289,17],[31,31]]){
 const a=predict(N,p),b=smithP(N,p);if(a.join()!==b.join())throw Error(JSON.stringify({N,p,a,b}));console.log({N,p,a})
}
~~~
