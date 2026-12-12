# Exact moment camouflage costs exponentially many visible sites

This extends [the exact all-finite-moment alias construction](https://github.com/eliottcassidy2000/math/blob/d9f33beaebe6fcd2d8cc1b4d5be95d7b1c3a7b4f/05-knowledge/results/exact_nohold_heat_aliases_with_all_finite_moments_20261212.md). That construction optimizes the **least common filter** asymptotically. Here the objective is **visible physical mass per signature**, with the filter free. We use the same [exact no-hold observer](https://github.com/eliottcassidy2000/math/commit/85062ebc581845a72a429ed65feac0c1db2ac945); no new classification or claim about heat observers with hold probes is needed.

**Theorem.** Fix an odd prime p whose units modulo sign have at least two doubling orbits. Among distinct reduced signatures, both using visible fixed blocks of reduced conductor p only, with the same exact no-hold observations and the same ordinary size moments of orders 0 through R, the minimum visible mass M on either side is exp(Θ_p(R)). The upper construction uses a filter with log G=O_p(R), and actually works at every fixed odd conductor with at least two signed doubling orbits. The filter budget is different from (and weaker than) the separately optimal filter in the linked note. No joint optimality of both budgets is claimed.

## Lower bound: an ordinary moment jet meets a ramified cyclotomic place

Let k_u be the signed multiplicity at original size pu, where u is a positive odd unit at p and divides the common filter. Weight the difference by u, and let D(X)=Σ_u u k_u X^u. Ordinary moments of orders 1 through R imply (X−1)^R divides D(X) in Z[X], by the falling-factorial formula for derivatives and monic division. Write ζ for a primitive pth root and T=D(ζ)+D(ζ^−1). Both summands lie in the Rth power of (1−ζ).

The coefficient at a nonzero residue r in the polynomial of degree at most p−1 representing T is Σ_(u≡±r) u k_u. These are precisely the signed phase weights divided by p, up to common inversion and multiplication by a unit; the coefficient at zero is zero. If T vanished at ζ, the degree-at-most-p−1 polynomial would be a multiple of the all-one cyclotomic polynomial. Its zero constant term would force every coefficient to vanish, contrary to distinct reduced signatures. Hence its nonzero integer norm is divisible by p^R. Each conjugate has magnitude at most 2Σ_u u|k_u| ≤ 4M/p, since the two signatures have equal mass. Thus M ≥ (p/4)p^(R/(p−1)).

At p=17 the two signed doubling cosets are the quadratic square and nonsquare classes. The exact no-hold criterion gives normalized weighted differences +a and −a on the two classes, with a a nonzero integer. Then T=a√17 up to sign by the quadratic Gauss sum. At the unique prime of Z[ζ] above 17 its valuation is 16 v_17(a)+8. Consequently **17^max(0,ceil((R−8)/16)) divides a**, and M≥68|a| because four signed classes on one side have positive differences. The replay below tests the exact signed weight, not a numerical heat approximation.

## Upper bound: binomial interpolation on an odd grid with holes

Fix an odd conductor d and a base alias as in the linked work, with nonzero ordered phase vector v proportional to 1_A−1_B for two signed doubling cosets, and common filter G_0 coprime to d. Scaling the base pair by t, a positive odd unit at d, scales its jth size moment difference by t^j and its weighted vector by t times the corresponding unit rotation of v (index the vector by signed multipliers before the common inversion and rotation). Choose a coordinate functional whose value ψ(t) on the rotated vector is not constant on units. Such a coordinate exists because some rotation changes v.

Put t_j=2j+1, 0≤j≤N=d(R+2). Let E be the forbidden j with gcd(t_j,d)>1, let m=|E|, and write W(j)=∏_(a∈E)(j−a). For the integer normalization, put the forbidden slots on separate progressions modulo d. Let J be the forbidden residue classes of j mod d. For each h∈J let m_h count its occurrences and take W exactly as originally defined, with B the product over h of m_h! stripped of **all prime powers dividing d**. For every integer j the quotient W(j)/B is integral: at each prime ℓ not dividing d each progression of m_h terms with step d has at least floor(m_h/ℓ^a) multiples of ℓ^a. Moreover
```
max_(0≤j≤N) |W(j)/B| ≤ ∏_h [N^m_h/m_h! · ∏_(q|d)q^(m_h/(q−1))] = exp(O_d(N)).
```
Here m_h is either floor((N+1)/d) or its successor, so the factorial absorbs the apparent superexponential factor. This progression normalization also applies with d=p and one forbidden class.

For k=0,…,N−m−R−1, set
```
c_j(k)=(-1)^j binom(N,j) (W(j)/B) binom(j,k).
```
The nonzero coefficients are on allowed slots only, have magnitude exp(O_d(N)), and all their moments through R vanish by the Nth finite difference of a polynomial of degree <N. These vectors span the moment kernel on the N+1−m allowed nodes: they are independent since division by the nonzero weight on allowed slots leaves polynomials of distinct degrees, of degree less than the number of allowed nodes. Their count is exactly the Vandermonde nullity. The vector of values t_j ψ(t_j) is outside the degree-R evaluation span. Indeed one residue class of allowed j with ψ(t_j)=s supplies at least R+2 roots of any putative interpolation polynomial minus s(2j+1), forcing equality identically (take R≥1); a second class has another value. Some one of the displayed integer kernel vectors therefore gives a nonzero weighted phase difference.

Use |c_j(k)| copies of the base alias scaled by t_j, swapping sides for a negative coefficient. Their sum stays in the exact no-hold kernel but has nonzero reduced difference. A common physical filter divides G_0 lcm(1,…,2N+1) after retaining only odd units at d, with log G=O_d(N) by the elementary Chebyshev bound. Every base size grows only by O_d(N), so the mass is exp(O_d(R)), including the number of terms. Removing matching physical sizes from both sides is optional and never increases mass.

## Prime-power extension and the composite conductor boundary

The exponential law actually holds at every fixed odd prime-power conductor d=p^a with at least two signed doubling orbits. Extend the signed difference to an even coefficient function on Z/d, zero at nonunit residues. It is nonzero, and its trivial additive Fourier coefficient is zero because the masses agree. Some nontrivial additive character therefore detects it. Every such character evaluates the same symmetrized polynomial at a primitive root of order p^r for some 1≤r≤a, possibly after Galois conjugacy. That evaluation still belongs to the Rth power of the prime generated by 1−ζ_(p^r), whose norm is p. Its norm yields
```
M ≥ (d/4) p^(R/φ(p^r)) ≥ (d/4) p^(R/φ(d)).
```
This uses global finite additive Fourier inversion only to select a level; a primitive Fourier read at d need not detect a particular difference.

At a conductor with two distinct primes the same argument can miss *every* ramified prime-power level. Take d=17·41 and weighted signed phase difference proportional to χ_17(r)χ_41(r) on units, extended by zero elsewhere. The two quadratic characters are even and fix 2 (both primes are 1 mod 8), so the product is even, constant on doubling orbits, and has total zero. It is a realizable exact no-hold alias: choose odd unit representatives for the signed classes and scale their multiplicities to a common mass unit using their lcm. Summation over either missing prime coordinate is zero, so all additive reads of prime-power order vanish. The interpolation upper construction may also be applied with this product-character vector in place of 1_A−1_B, preserving the failure of prime-power reads while matching arbitrarily many moments. At primitive order d the factor 1−ζ_d is a unit, as Φ_d(1)=1. This identifies the limitation of the norm proof; it is **not** an upper construction with subexponential mass at composite d.

## Exact replay at 17

This is a finite check independent of the norm argument. The marked 225 base pair comes from the earlier conductor-17 construction. The replay uses a shorter grid specific to 17 and verifies the nonzero phase difference directly.
```js
(R)=>{
const p=17,N=3*(R+2),C=Array(N+1).fill(1n),H=new Set([1,2,4,8]),canon=t=>{let x=Number(t%17n);return Math.min(x,17-x)},chi=t=>H.has(canon(t))?1n:-1n;
for(let j=0;j<N;j++)C[j+1]=C[j]*BigInt(N-j)/BigInt(j+1);
const E=C.map((_,j)=>j).filter(j=>(2*j+1)%p===0);
let F=1n;for(let i=1;i<=E.length;i++)F*=BigInt(i);while(F%17n===0n)F/=17n;
let bank,ans;
for(let k=0;k<=N-E.length-R-1;k++){
let B=1n,cs=[];
for(let j=0;j<=N;j++){
if(j<k){cs.push(0n);continue}
if(j>k)B=B*BigInt(j)/BigInt(j-k);
let W=1n;for(const a of E)W*=BigInt(j-a);
if(W%F)throw Error("division");
cs.push((j%2?-1n:1n)*C[j]*B*(W/F));
}
const S=cs.reduce((a,c,j)=>a+c*BigInt(2*j+1)*chi(BigInt(2*j+1)),0n);
if(!S)continue;
bank=new Map();
for(const b of [1n,15n,225n,9n,3n,5n,45n,75n])for(let j=0;j<=N;j++)if(cs[j]){const u=b*BigInt(2*j+1);bank.set(u,(bank.get(u)||0n)+cs[j]*chi(b)*(225n/b))}
for(let m=0;m<=R;m++)if([...bank].reduce((s,[u,c])=>s+c*u**BigInt(m),0n))throw Error("moment");
const v=Array(9).fill(0n);
for(const [u,c] of bank)v[canon(u)]+=u*c;
if(v[0]||v.slice(1).some((w,i)=>w!==225n*S*chi(BigInt(i+1))))throw Error("orbit");
const mass=[...bank].reduce((s,[u,c])=>s+(c>0n?u*c*17n:0n),0n);
ans=[R,k,String(mass),String(225n*S)];break;
}if(!ans)throw Error("did not find");return ans}
console.log([1,2,3,4,5,8,12,20,40,80].map(replay));
```
