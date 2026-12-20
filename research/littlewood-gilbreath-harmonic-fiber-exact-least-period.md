# The exact least period of the Gilbreath reverse-fiber multiplicity

Use the [harmonic multiplicity law](https://github.com/eliottcassidy2000/math/blob/73e7991dedabb8731ebecc3c27fe54c8927d9057/research/gauss-gilbreath-higher-apex-multiplicity-harmonic-law.md) at the even apex of the fixed ancestry through 80,420,113. Fix the target integer height h≥2, let m=2,346,260, and count the positive penultimate half-gaps u giving that height as a function of the final half-gap v. Its *eventual least period*, measured in v (both parities), is exactly
```
2·lcm(1,…,m),    unless h ≡ 924250 mod 2097152;
  lcm(1,…,m),    at that one exceptional height class.
```
The earlier [million-digit lower bound](https://github.com/eliottcassidy2000/math/blob/9baf8ce7cab178a00949040b0e94017fa0973e78/research/gauss-gilbreath-harmonic-fiber-million-digit-period.md) proves most prime factors by counting Fourier monomials. The new step proves **every highest odd prime power at every height** and identifies the one possible loss of a factor 2. This is about unbounded synthetic terminal gaps and a fixed earlier prime ancestry, not a statement about prime occurrence.

## Odd prime powers: reduce all heights to at most one

Write A_j for the sum of the first 2j left prefix sums, and R_j for the *seed-zero* radius, so the two residue classes of the j-th moving band are `−A_j±(R_j+h) mod 2j`. At a primitive q-th root, q=p^a odd, only j divisible by q contribute. Write j=kq, and K=floor(m/q). After clearing denominators, the contributions are two monomials per k with weights L/k, L=lcm(1,…,K), ignoring a common scalar. The integer polynomial is taken modulo X^q−1.

When 2K<p, the [support argument](https://github.com/eliottcassidy2000/math/blob/9baf8ce7cab178a00949040b0e94017fa0973e78/research/gauss-gilbreath-harmonic-fiber-million-digit-period.md) already prevents divisibility by Φ_q. Otherwise reduce modulo 2. The only odd coefficient weight comes from k₀, the largest power of 2 ≤K: it is the unique integer ≤K with the maximum valuation. Thus only the two endpoints for j=k₀q remain. In characteristic 2 a primitive q-th root exists and is a root of the reduced Φ_q, since q is odd. The reduced binomial vanishes at it only if the two exponents agree modulo q, equivalently `h ≡ −R_(k₀q) mod q`. This is a *necessary* height condition for complex Fourier cancellation, not a sufficient one.

The exact replay checks the one remaining height at each of the **94** highest odd prime powers not resolved by support; none cancel. The rational criterion is elementary: for q=p^a, the degree-<q polynomial is divisible by Φ_q iff its coefficients are constant on each orbit of addition by q/p. No floating-point Fourier calculations are used.

## The only exceptional 2-adic tick

Let Q=2^21=2,097,152. The only term with a 2Q factor in its period is j=Q. Its two residue classes mod 2Q collapse to one class mod Q exactly when their offsets differ by Q mod 2Q, i.e. when `R_Q+h ≡ Q/2 mod Q`. Here R_Q=124,326, giving h≡924,250. Otherwise the Fourier coefficient at a primitive 2Q-th root is nonzero. In the exceptional class, the coefficient at a primitive Q-th root is nonzero: only j=Q/2 and j=Q contribute. After clearing denominators the j=Q term supplies one unit (its two residues coincide mod Q), and j=Q/2 supplies two units. A vanishing polynomial at a primitive Q-th root requires equal coefficients on opposite residue pairs, impossible with a total of three units. This proves the exact halving and no further loss.

## Exact replay

Generate the old binary right diagonal by Pascal zeta on raw parity. Up to the last nonbinary charge at index 14, restore the fixed integer collar from the [full-apex two-gap replay](https://github.com/eliottcassidy2000/math/blob/88f47a3cfb9e9809be760ca99427039eebc3853c/research/littlewood-gilbreath-full-apex-two-gap-exact-envelope.md). Thereafter its binary values equal its parities.

```js
const X=80420113,N=4692519,m=2346260,z=new Uint8Array((X>>1)+1);z[0]=1;
for(let p=3;p*p<=X;p+=2)if(!z[p>>1])for(let q=p*p;q<=X;q+=2*p)z[q>>1]=1;
const E=new Uint8Array(N);let i=N,last=3;
for(let p=5;p<=X;p+=2)if(!z[p>>1]){E[--i]=((p-last)/2)&1;last=p;}
if(i||last!==X)throw Error("anchor");
for(let h=1;h<N;h*=2)for(let b=0;b<N;b+=2*h)
  for(let j=b+h;j<Math.min(b+2*h,N);j++)E[j]^=E[j-h];
let H=[6,5,1,2,1,1,1,0,1,5,4,1,1,2,2];
for(let i=0;i<H.length;i++){if((H[i]&1)!==E[i])throw Error("head");E[i]=H[i];}
let A=new Float64Array(m+1),R=new Int32Array(m+1),s=0,a=0;
for(let j=0;j<=N;j++){a+=s;if(j&1)A[(j+1)/2]=a;if(j<N)s+=E[j];}
if(s!==2345738||!Number.isSafeInteger(a))throw Error("sum");
for(let j=m-1;j>=0;j--)R[j]=R[j+1]+E[2*j];
if(R[0]!==1172685)throw Error("rad");
const gcd=(a,b)=>b?gcd(b,a%b):a, md=(a,p)=>(a%p+p)%p;
const prime=[];for(let p=2;p*p<=2*m;p++)if(prime.every(q=>p%q))prime.push(p);
let checked=0;
for(let p of prime){
 if(p===2)continue;let q=p;while(q*p<=m)q*=p;
 let K=Math.floor(m/q);if(2*K<p)continue;
 let t=2**Math.floor(Math.log2(K)),h=md(-R[t*q],q),L=1n;
 for(let k=1;k<=K;k++){const b=BigInt(k);L=L/gcd(L,b)*b;}
 let w=new Map;
 for(let k=1;k<=K;k++)for(let sign of [-1,1]){
  let i=k*q,e=md(-A[i]+sign*(R[i]+h),q);
  w.set(e,(w.get(e)??0n)+L/BigInt(k));
 }
 if(![...w].some(([e,v])=>v!==(w.get((e+q/p)%q)??0n)))
  throw Error(["unresolved",p,q,h]);
 checked++;
}
const Q=2**21;
if(checked!==94||R[Q]!==124326||md(Q/2-R[Q],Q)!==924250)throw Error("census");
```
