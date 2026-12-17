# Periodic choices between the upper Gilbreath reset endpoints force composites

Always choosing the largest resetting endpoint gives the [Fermat rail](https://github.com/eliottcassidy2000/math/blob/b89f2d716ac9724100114a019500e7e29ade3f49/research/ramanujan-gilbreath-top-reset-pascal-fermat-rail.md). The same obstruction extends to **any ultimately periodic schedule** mixing the highest two candidates q=S+1 and q=S−1. If the resulting odd endpoints keep strictly increasing, a positive fraction of them must be composite. This is a statement about the prescribed upper-endpoint model, not a claim that actual primes follow such a schedule.

## Scalar endpoint formula

Use the [mixed reset update](https://github.com/eliottcassidy2000/math/blob/323c745f85295c4246d05111042bf3d74f791ba4/research/gilbreath-upper-reset-append-pascal-slack-dynamics.md) with the old half-edge x=(x₀,…,x_(m−1)) read from the wall outwards. At step r write b_r=1 for the highest endpoint and b_r=0 for the second highest. Each move preserves the wall height one even when the full reset interval fails. The new list is b_r plus the strict prefix sums, including the empty prefix, and the endpoint increment is 2(b_r+Σx). Consequently for t≥1,

    p_t = p₀ + 2 Σ_(0≤j<m) x_j binom(m+t−j−1,t−1)
              + 2 Σ_(0≤r<t) b_r binom(m+t,t−1−r).

Indeed each initial site j contributes binom(m+s−j−1,s) to the edge sum after s steps. Each time-r constant insert contributes binom(m+s,s−r) to the increment divided by two at time s≥r, including the direct b_r term at s=r. Sum with the hockey-stick identity. This involves no positivity hypothesis on slack.

## Why a later prime necessarily recurs as a divisor

Rebase after the schedule becomes periodic with period L. Fix a prime ℓ>L. To analyze the last sum above, write k=t−1−r and complete it to k=0,…,m+t using b extended periodically to all integer indices. Partitioning k mod L reads the coefficient vector of

    (1+X)^(m+t) in F_ℓ[X]/(X^L−1).

The tail added by this completion is only m+1 terms, with binomial indices m+t−k from 0 through m. Those binomial coefficients, and the initial-site terms (rewrite the binomial with lower index m−j), are periodic mod ℓ in t with any period ℓ^a>m by Lucas. At t=0 the same expression gives p₀ when the added tail is subtracted; the initial-site terms are interpreted as binom(m+t−j−1,m−j), zero at t=0.

An explicit common period follows directly from Frobenius. Choose a with ℓ^a>m and ℓ^a≡1 mod L; such an a exists since ℓ>L (for L=1 the congruence is automatic). In the quotient ring, write U=1+X. Then U^(ℓ^a)=1+X^(ℓ^a)=U. Hence U^n repeats with period ℓ^a−1 for every n≥1, even if U is not a unit. Since ℓ^a−1 is divisible by L, and the bounded-index binomial terms repeat with period ℓ^a, the explicit common period is Q=ℓ^a(ℓ^a−1). This proves that p_t mod ℓ is periodic on the whole tail m+t≥1, not merely periodic after an unknown exceptional point.

If the increasing rail has infinitely many prime terms, choose one prime term ℓ=p_t>L with m+t≥1. Every later term at the corresponding temporal phase is divisible by ℓ, and strictly larger, hence composite. This is an arithmetic progression of composite positions with density 1/Q. If only finitely many terms are prime, the conclusion is automatic. Thus no eventually periodic schedule of the two choices can model the future consecutive primes.

## Alternating end choices

For the seed (2,3), take the upper choice first and then alternate. Here m=0 and b_r=1 exactly when r is even. The selected binomial coefficients are one entire parity class in row t, not including the far endpoint k=t. Their sum is 2^(t−1), so p_t=2^t+3 for every t≥1. This gives 3,5,7,11,19,35,… after 2. Every t≡1 mod 4 after t=1 is a composite position because 2^t+3 is divisible by 5. The schedule agrees with more initial primes than the pure Fermat rail, but misses 13 and does not stay prime.

Archive inputs: [Fermat/Bott clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/README.md) motivate distinguishing an exponent period from primality; [cyclic Lucas erasure stabilizers](https://github.com/eliottcassidy2000/math/blob/b7a2396bf1ca8ae86cd7ad0789a4ec389720c764/research/gilbreath-cyclic-lucas-adaptive-subgroup-and-erasure-stabilizer.md) distinguish a complete phase chart from one sampled sum; [ring carriers and marked tame transport](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md) motivate separating a unit factor from a killed component. Here the CRT is internal to the finite group algebra, not a prime-gap wheel.

~~~js

const C=(a,k)=>{if(k<0||k>a)return 0n;let b=1n;for(let j=1;j<=k;j++)b=b*BigInt(a-j+1)/BigInt(j);return b;};
function calc(p,x,B,t){
 const m=x.length;
 return p+2n*x.reduce((s,a,j)=>s+a*C(m+t-j-1,t-1),0n)
         +2n*Array.from({length:t},(_,r)=>BigInt(B[r%B.length])*C(m+t,t-1-r)).reduce((s,a)=>s+a,0n);
}
for(const init of [[],[0n],[1n,2n],[0n,7n,1n]])for(const B of [[1],[0,1],[1,0],[1,1,0],[0,1,1,0,0,1]]){
 let p=3n,x=init;for(let t=1;t<=25;t++){
  let b=BigInt(B[(t-1)%B.length]);p+=2n*(b+x.reduce((s,v)=>s+v,0n));let u=b;x=[b,...x.map(v=>u+=v)];
  if(p!==calc(3n,init,B,t))throw Error("binomial formula");
 }
}
for(let t=1;t<=50;t++)if(calc(3n,[],[1,0],t)!==3n+(1n<<BigInt(t)))throw Error("alternating");
for(const ell of [3,5,7])for(const B of [[1,0],[1,1,0],[1,0,0,1],[1,0,1,1,0,0]]){
 let L=B.length;
 // Follow the full state (binomial coefficients grouped by residue class) mod ell.
 let R=Array(L).fill(0);R[0]=1;const seen=new Set;let n=0;
 while(!seen.has(R.join())){seen.add(R.join());R=R.map((x,j)=>(x+R[(j+L-1)%L])%ell);n++;}
 if(n>ell**L)throw Error("state count");
}

~~~
