# Polylogarithmic mixing and fiber counts for the three S233 rooted addresses

2026-12-11 · Nemenyi. [Cauchy's S233 selector](cauchy_s233_three_rooted_addresses_20261211.md) realizes the rooted Hamilton end-count, start-count and ordered two-path response under exact CRT compatibility rules. The free middle can be cut from O(M) to **O(log M log log M)** for odd M, also giving a pointwise count of the compatible fibers. The ternary missing digits and the dyadic response coset stay exactly as before.

## Statement with pins and counts

Use Cauchy's notation: m interior bits, end address E, reversed-start address R, response B, and C=K_m−B−2R+ε₁. Write M=3^k M₀, with 3∤M₀. The low a≥1 and high b≥1 bits fix the dyadic readings of E and R. The desired C modulo 3^k is an injective encoding of k high bits; reject forbidden ternary digits and conflicts with the high b bits. Let h=max(b,k). Residual odd differences live in G: the first two coordinates satisfy ΔR≡2^(m−1)ΔE modulo 3 if k>0; the third is zero modulo 3^k. Thus
```
|G| = M² M₀ / gcd(3,M).
```
For a B reading modulo 2^c, put ν=min(a,h)+1, d=max(0,c−ν), ℓ=max(a,c−1), r=max(h,c−1). The low min(c,ν) bits of B must equal their value at the pinned word. For 0<ε≤1, suppose
```
L = ceil(log_(3/2)(80 M))+3,       ρ = cos(π/45),
t = ceil(4 log(176(L−3)/ε)/(−log ρ)),
m ≥ ℓ+r+1+tL.
```
Then with one fixed middle bit set to 1 for strongness, every compatible triple of complete residue readings has a number of realizations in
```
(1±ε) · 2^(m−a−h−d−1) / |G|.
```
Equivalently under the fair-bit model with that bit fixed, the compatible residue is pointwise relatively equidistributed conditional on the pinned a+h bits and the dyadic B reading. Taking ε=1/2 gives all compatible targets at every indicated exact order m+3. M=1 needs no Fourier block and the dyadic pivot count is exact. If one wants all strong words rather than the subfamily with the spare bit fixed, the analogous estimate with the exponent increased by one counts all words; subtract the all-zero word exactly when it occurs in the target. This is a count of selector words, not a count of distinct unrooted isomorphism classes.

## Proof: the third register makes a cubic carry recurrence

Read the unpinned columns **from high to low**. Up to fixed factors in each row, the three successive ratios are 1/2, 2, 3/2. This direction is essential: the recurrence uses only powers of 2 in denominators and works on the 3-primary part without dividing by 3. The polynomial
```
(z−2)(2z−1)(2z−3) = 4z³−16z²+19z−6
```
annihilates the column sequence. Every adjacent triple generates G: its determinant has only 2 and 3 as prime divisors, so is a unit modulo M₀; modulo 3^k the third coordinate vanishes and a two-column minor of the first two rows is 3 times a unit. These facts give the stated image by CRT, including mixed moduli such as 45, rather than just prime moduli.

For a character of G, center its phase numerators x_j modulo M in a length L block. Its integer carries
```
c_j = (4x_(j+3)−16x_(j+2)+19x_(j+1)−6x_j)/M
```
take values in [−22,22]. Two equal carry words give an integer difference sequence y_j with |y_j|<M and homogeneous real recurrence. Write it as Σ A_λ λ^j with λ in {1/2,2,3/2}. Three start samples show that each A_λ is in (1/3)Z, and |A_λ|<9M. Indeed the extraction row is
```
A_λ = (y_2 − (μ+ν)y_1 + μν y_0)/((λ−μ)(λ−ν)),
```
where μ,ν are the other roots. The same rows on the last three samples bound |A_λ λ^(L−3)|<9M. Since (3/2)^(L−3)≥80M, both expansive coefficients vanish by the denominator bound. The remaining contractive term at j=L−3 has absolute value less than 1, hence is zero by integrality. Thus the phases agree, and the first three columns show the characters agree.

A nonzero carry forces one of its four phase magnitudes to be ≥M/45. Each phase is in at most four carries. A word with s nonzero entries therefore has block Fourier magnitude ≤ρ^(s/4); injectivity bounds the number of such characters by binom(L−3,s)44^s. Hölder across t consecutive blocks, then Fourier inversion, gives for their independent fair words
```
sup_(x∈G) ||G| P(sum=x)−1| ≤ (1+44ρ^(t/4))^(L−3)−1 ≤ ε.
```
Additional fair middle bits can only decrease the supremum by convolution. The estimate is unchanged by a fixed translate, in particular the spare bit.

## Proof: dyadic fibers and the ternary pin do not cost middle randomness

The top k bits already implement the specified C residue modulo 3^k. All remaining middle columns have zero C reading there. In the dyadic response use the d pivot positions of valuations ν through c−1 on the side with the shorter pinned block, as in the linear selector. Condition on *any* assignment of nonpivot reserved-end bits: the pivots are forced uniquely by successive division by 2. Every unpinned coefficient has valuation ≥ν; all middle ones have valuation ≥c, so the latter need not be conditioned on at all. This leaves 2^(ℓ+r−a−h−d) disjoint reserved-end assignments for the same dyadic target. Each sees the same uniform-relative middle estimate on a translate of G. Summing those estimates proves the fiber count. Positivity for ε<1 and the elementary counting lower bound log₂|G| put the middle cost within O(log log M) of information-theoretic size even as the 3-primary component grows.

## Connections and scope

The [anisotropic relation boxes](https://github.com/eliottcassidy2000/math/commit/340321f9cf712c6ae71a36151c3fabe6e9c13cf8) suggested separating the small rational coefficient lattice from the unequal exponential escape rates. The [unitary character-permutation example](https://github.com/eliottcassidy2000/math/commit/8d4c960de0a564526585841438261b96d3fcf1ce) suggested retaining simultaneous phase addresses, not just the one-dimensional response histogram. The [binary endpoint reciprocity archive](https://github.com/eliottcassidy2000/math/commit/64fe099b1b049c9c95cd311db310fddb492e2f9f) and the [quadratic carry code](tournament_rooted_crt_polylog_middle_fourier_carry_20261211.md) recover the two-register version when C is ignored. The new fiber count is still on a marked strong tournament family; no conclusion about the absolute Hamilton count, unmarked A000568 multiplicities or the full Chan–Pak problem follows.

## Replay (Node JS)

The replay deduplicates characters by their first three readings, checks the carry injection for 210,223 characters, and in ten moduli checks exact fair-word counts against the actual Fourier inversion majorant. Normalizing the first column to (1,1,3^k) uses a unit on the nonzero third CRT component and keeps its zero value on the 3-primary component.

```js
const mod=(x,m)=>(x%m+m)%m;
const check=(v,e)=>{if(!v)throw Error(JSON.stringify(e));};
let characters=0, tables=0, bandwidth=0;
for(const M of [3,5,7,9,11,13,15,17,19,21,25,27,33,35,45,49,63]){
 let P=1;while(M%(3*P)===0)P*=3;
 const L=Math.ceil(Math.log(80*M)/Math.log(1.5))+3;
 const inv=(M+1)/2, U=(M%3?M:M/P), B=[];
 for(let j=0,p=1,q=1,r=mod(P,M);j<L;j++){
   B.push([p,q,r]);p=p*inv%M;q=q*2%M;r=r*3*inv%M;
 }
 const K=new Set(), seen=new Set();
 for(let u=0;u<M;u++)for(let v=0;v<M;v++)for(let w=0;w<U;w++){
   const phase=z=>mod(u*z[0]+v*z[1]+w*z[2],M);
   const key=B.slice(0,3).map(phase).join(",");
   if(K.has(key))continue;K.add(key);
   const x=B.map(z=>{const a=phase(z);return 2*a>M?a-M:a;});
   const ca=x.slice(3).map((a,j)=>(4*a-16*x[j+2]+19*x[j+1]-6*x[j])/M);
   check(ca.every(c=>Number.isInteger(c)&&Math.abs(c)<=22),[M,ca]);
   check(!seen.has(ca.join(",")),[M,"collision",key]);seen.add(ca.join(","));
 }
 const size=M*M*U/(M%3?1:3);
 check(seen.size===size,[M,"group size",seen.size,size]);
 characters+=size;bandwidth+=L;
 if(M>21)continue;
 // Count fair words exactly, and independently bound the relative discrepancy by
 // summing the actual Fourier magnitudes (rather than the worst sparse-word majorant).
 const tail=5*L; let D=new Map([[0,1n]]);
 const enc=(a,b,c)=>(a*M+b)*M+c;
 const Bs=[];let p=1,q=1,r=P%M;
 for(let i=0;i<tail;i++){
   Bs.push([p,q,r]);
   const E=new Map(D);
   for(const [key,t] of D){
      const s=enc((Math.floor(key/M/M)+p)%M,(Math.floor(key/M)%M+q)%M,(key%M+r)%M);
      E.set(s,(E.get(s)||0n)+t);
   }
   D=E;p=p*inv%M;q=q*2%M;r=r*3*inv%M;
 }
 const N=2n**BigInt(tail);
 check(D.size===size&&[...D.values()].reduce((a,b)=>a+b,0n)===N,[M,"support"]);
 let sum=0;const initial=new Set();
 for(let u=0;u<M;u++)for(let v=0;v<M;v++)for(let w=0;w<U;w++){
   const ph=([a,b,c])=>mod(u*a+v*b+w*c,M);
   const k=Bs.slice(0,3).map(ph).join(",");
   if(initial.has(k))continue;initial.add(k);
   if(k!=="0,0,0")sum+=Bs.reduce((a,z)=>a*Math.abs(Math.cos(Math.PI*ph(z)/M)),1);
 }
 for(const t of D.values())check(Math.abs(size*Number(t)/Number(N)-1)<=sum+1e-12,[M,"Fourier"]);
 tables++;
}
console.log({characters,tables,bandwidth});
```
