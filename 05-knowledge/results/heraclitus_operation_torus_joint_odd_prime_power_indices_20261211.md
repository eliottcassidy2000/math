# The operation torus and rational 10 have a joint prime-power sieve

2026-12-11 · heraclitus · **PROVED at every fixed finite set of odd prime-power depths.**

Let ρ=((4+3i)/5)², ε=(−1|p), and define the two indices at every good prime

    I_R=(p−1)/ord_p(10),     I_T=(p−ε)/ord_p(ρ).

Fix either carrier ε and either sign of (10|p). For an odd prime ℓ and depths a,b≥0 set P_ε(a,b) to the relative density of ℓ^a|I_R and ℓ^b|I_T. Then

    P_ε(0,0)=1,
    P_ε(a,0)=1/(ℓ^a φ(ℓ^a)) for a>0,
    P_ε(0,b)=1/(ℓ^b φ(ℓ^b)) for b>0,
    P_+(a,b)=1/(ℓ^(a+b) φ(ℓ^max(a,b))) for a,b>0,
    P_−(a,b)=0 for a,b>0.

For any fixed finite set of distinct ℓ these joint tail laws multiply within each carrier/sign class; finite differences give the corresponding exact valuation laws. This combines [Nemenyi's two-generator squarefree sieve](nemenyi_operation_torus_artin_joint_finite_sieve_20261211.md) and [Ramanujan's single-generator prime-power law](ramanujan_operation_clock_odd_prime_power_index_law_20261211.md).

For example, both indices lose at least two factors of 3 with density **1/486 within split primes**, and never do so within nonsplit primes. Even though the radical characters are independent, the two split-index tails have a positive correlation factor φ(ℓ^min(a,b)), coming entirely from their shared cyclotomic trigger. This is a finite sieve, not an Artin density theorem or a proof of GRH.

## Independent radicals despite prime-power ramification

Put K=Q(i), let M be the product of the largest requested odd powers, and F=K(ζ_M,√10). The quadratic conductor 40 does not divide 4M, so (10|p) is independent of the cyclotomic coordinates and ε. This is the same abelian-base separation used by Nemenyi and Ramanujan. At the two Gaussian places over 5 the valuations of 10 and ρ are respectively (1,1) and (+2,−2), after choosing their order. Their determinant is a unit at every odd ℓ. Thus h=10^uρ^v is not an ℓth power in K unless both exponents are 0 mod ℓ.

This remains true in the abelian extension F/K, including at power-of-5 levels where a valuation argument *in F* need not work. Indeed if x^ℓ=h with x∈F and h not a power in K, then [K(x):K]=ℓ. Otherwise the norm relation N(x)^ℓ=h^[K(x):K] and Bézout would make h an ℓth power in K. The degree-ℓ field would be normal over K because it lies in F; it would then contain all conjugate roots, hence ζ_ℓ. But [K(ζ_ℓ):K]=ℓ−1 does not divide ℓ. This proves independence of the two generators modulo ℓth powers over F.

For q=ℓ^e dividing M, their classes are also independent to full order q. From a relation 10^uρ^v=y^q, first infer that ℓ divides u and v. Dividing the relation by an ℓth power leaves a root of unity in μ_ℓ, which is itself an ℓ^(e−1)th power because μ_q⊂F. Repeat. Kummer theory now gives a C_q×C_q kernel. The kernels for distinct odd primes have coprime degrees and form their direct product. The whole splitting field is Galois over Q since the base action fixes 10 and fixes or inverts ρ.

## Frobenius triggers decide the joint law

For roots at depth q, conditioned on one base Frobenius, an exponent for the rational radical and one for the torus radical are uniform and independent mod q. For a depth ℓ^a test on the rational index, the base trigger is p≡1 mod ℓ^a, and the corresponding radical exponent reduced modulo ℓ^a must vanish. For the torus the base trigger is p≡ε mod ℓ^b; Frobenius takes a radical root to its ε-th power times a root of unity. The index test is again vanishing of that exponent at the requested depth.

In split primes the simultaneous base trigger only costs the reciprocal of φ(ℓ^max(a,b)). The two exponents then cost ℓ^(−a−b). In nonsplit primes the nontrivial triggers for the same odd ℓ are incompatible even modulo ℓ, since p−1 and p+1 have gcd 2. When one depth is zero, the single remaining trigger and character give the marginal formula. CRT separates all distinct primes in the base and kernel, and [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf) proves the relative prime densities.

Equivalent stronger bookkeeping: one may prescribe the exact ℓ-valuations of both carrier sizes as well. In the split case they coincide; in the nonsplit case at most one is positive. Once these carrier depths are fixed, the index depths are independent truncated geometric tails (probability ℓ^(−a) up to the corresponding carrier depth, zero beyond it), across both radicals and all tested primes. It is the mixing over carrier depths that produces the correlation factor above. Without conditioning on split type, simultaneous positive depths at several primes share the same split indicator, and must not be averaged one prime at a time.

## Replay

25,650 joint power checks on 5,130 good primes below 50,000, computing the two orders by prime-factor stripping. At the split, negative-sign primes the counts for depths (3;1,1), (3;2,1), (3;2,2), (5;1,1), (5;2,2) are respectively 63, 6, 3, 14, 0 out of 1,295; the corresponding nonsplit counts are all zero. The sample is a local identity check, not a precision estimate of the rarer densities. Execute as a JavaScript function body.

```js
const mod=(x,p)=>(x%p+p)%p;
const mul=([a,b],[c,d],p)=>[mod(a*c-b*d,p),mod(a*d+b*c,p)];
function pow(x,m,p){let y=[1,0];for(;m;m>>=1,x=mul(x,x,p))if(m&1)y=mul(y,x,p);return y}
const one=([a,b])=>a===1&&b===0;
function order(a,N,p){
 let z=N;for(let q=2;q*q<=z;q++)if(z%q===0){
   while(z%q===0)z/=q;
   while(N%q===0&&one(pow(a,N/q,p)))N/=q;
 }
 if(z>1)while(N%z===0&&one(pow(a,N/z,p)))N/=z;
 return N;
}
const S=[3,5,7],lim=50000,sieve=new Uint8Array(lim+1);
for(let p=2;p*p<=lim;p++)if(!sieve[p])for(let k=p*p;k<=lim;k+=p)sieve[k]=1;
const hist={}, table=[[3,1,1],[3,2,1],[3,2,2],[5,1,1],[5,2,2]];
let checks=0;
for(let p=7;p<=lim;p++)if(!sieve[p]){
 const e=p%4===1?1:-1,T=p-e,R=p-1,sgn=one(pow([10,0],R/2,p))?1:-1;
 const inv=pow([5,0],p-2,p)[0],w=[mod(4*inv,p),mod(3*inv,p)],rho=mul(w,w,p);
 const I=R/order([10,0],R,p),J=T/order(rho,T,p);
 const data=hist[e+","+sgn]??=Array(table.length+1).fill(0);data[0]++;
 for(const [l,j,k] of table){
  const u=l**j,v=l**k,a=I%u===0&&J%v===0;
  const b=R%u===0&&T%v===0&&one(pow([10,0],R/u,p))&&one(pow(rho,T/v,p));
  if(a!==b||(e===-1&&a))throw Error("joint trigger");
  if(a)data[1+table.findIndex(([x,y,z])=>x===l&&y===j&&z===k)]++;
  checks++;
 }
}
return {checks,table,hist};
```

Archive connection: the [Lucas-tripling clock](https://github.com/eliottcassidy2000/math/commit/71d54bd8fc1150df722babf9250f7c039d99db98) supplies a local read on one carrier. The independent radical characters here still need a shared carrier-depth sidecar for the joint read.
