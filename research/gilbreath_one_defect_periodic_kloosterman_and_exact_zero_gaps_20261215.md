# A Kloosterman bound for sparse periodic sign defects in a Gilbreath packet

Under the [mixed q-periodic sign model](https://github.com/eliottcassidy2000/math/blob/38822fed9d8858ff752229e6019fd49965111af2/research/gilbreath_periodic_sign_flat_residue_discriminant_test.md), let q be an odd prime, primes in the packet be >q, and the first absolute half-gap differences have constant nonzero residue modulo q. A sign template with **one minority sign per period** then forces a packet length
```
                          O(q^(3/2) log q),
```
not q² minus a small saving. The same conclusion holds if all minority signs are in a cyclic arc of bounded length. A general run-sensitive inequality and an exact O(q² log q) residue replay follow below. This is not a restriction on unrestricted prime sign patterns.

## A constant-sign run as a quadratic in the phase

In the normalization Δ²r_j=σ_j, write r_(j+kq)=D_j+A_j k with A_j=B_q+Cj, C≠0 in F_q. At the q−1 phases other than j_* with A_(j_*)=0, zero-block times K_j all belong to the same interval I=[floor(t/q),q−1] of size n+1, where t counts nonzero residues before the first zero and n=q−1−floor(t/q).

On any interval of phases starting at a constant-sign run, D_j is a quadratic in j with leading coefficient σ/2: increments are constant in its second-difference recurrence. A run of L successive signs supplies a polynomial for L+2 successive phase values, capped at the range of phases being used. Complete the square after shifting j to j_*. For a phase w=j−j_* to have zero at block k, it must solve
```
                 (σ/2) w² + (β+Ck) w + γ = 0,   w≠0.
```
If γ=0, there is at most one nonexceptional solution per k. Otherwise the number of roots in the entire field, hence an upper bound on the number in the run, is 1+χ((β+Ck)²−2σγ). This includes discriminant zero correctly.

**Interval bound.** For any d≠0 and β,C with C≠0, uniformly over an interval of block indices I,
```
|Σ_(k∈I) χ((β+Ck)²−d)| ≤ 1+2sqrt(q)(1+log q).
```
Here is the Fourier calculation. For x∈F_q, 1+χ(x²−d) counts y with (x−y)(x+y)=d. Set u=x−y; each u≠0 fixes x=(u+d/u)/2. The nonzero Fourier coefficients of χ(x²−d) are therefore Kloosterman sums with both coefficients nonzero. Use [Weil's bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) of 2sqrt(q) for them; the constant Fourier coefficient is −1. Affine substitution x=β+Ck permutes nonzero frequencies and changes only their phases. For the interval Fourier transform use |sum_(k∈I) exp(2π i h k/q)|≤q/(2 min(h,q−h)) for h≠0 and sum the harmonic series. Dividing by q proves the display.

Put E=1+2sqrt(q)(1+log q). Any one quadratic stretch can thus contain at most n+1+E nonexceptional zero phases, **even though individual blocks can each carry two**. If the q cyclic signs have exactly R constant-sign runs, rotate to a run boundary (discarding at most q−1 initial primes), then partition the q phases at the sign-run boundaries. The q−1 nonexceptional phases give
```
q−1 ≤ R(n+1+E).
```
Separately, a longest run of L signs, placed first, gives m=min(q,L+2) quadratic phases and m−1≤n+1+E. Using t≤q²−qn−1 and restoring the discarded initial part gives the two packet bounds
```
  q² − q(q−1)/R + O(q^(3/2) log q),
  q(q−m)         + O(q^(3/2) log q).
```
Use the smaller bound, together with the [template-uniform projective-turn bound](https://github.com/eliottcassidy2000/math/blob/b45e19d4d3587cbaeac501eff0cac04d48dcbd5e/research/gilbreath-periodic-phase-projective-turn-bound.md) when the template has many short runs. A single minority sign gives L=q−1, and an arc of ℓ containing all minority signs gives L≥q−ℓ and hence a bound O(qℓ+q^(3/2) log q).

## Exact one-defect residue replay without enumerating sign words

After rotating the unique minus sign to position q−1 (global sign reversal handles a unique plus), C=−2, B_q=0 and j_*=0. Put r_0=x and r_1=x+v. Then the complete phase equation at j≠0 is
```
     j² +(2v−1−4k)j+2x=0.
```
The slope v can be set to zero when finding a maximal *cyclic* clean interval: varying v simply shifts all block indices by the same amount modulo q, since C=−2 is invertible. For each x enumerate one time j+qK_j at every j=1,…,q−1; for x=0 also include the q times in phase 0. Sort these times modulo q² and maximize the cyclic gap minus one. This covers all rotations of the sign word and all seeds, because the signed second-order recurrence can also be run backwards. It is an exact residue-model ceiling, not a claim that the maximizing seed occurs on consecutive primes.

The exact input ceilings for q=3,5,7,11,13,17,19,23 are 7,16,35,58,83,115,125,221. At q=509,1009,2003 they are 8240,19444,44207. The latter q=2003 maximum occurs at x=114,v=0 between zero times 981399 and 1025607; the q=23 value is independently checked below by looping over all seeds and simulating the recurrence. These numbers count input residues, not first-fold signs.

```js
const mod=(x,q)=>(x%q+q)%q;
function exact(q){
 const inv=[0,1];for(let j=2;j<q;j++)inv[j]=mod(-Math.floor(q/j)*inv[q%j],q);
 let best=0;
 for(let x=0;x<q;x++){
  let z=[];
  if(!x)for(let k=0;k<q;k++)z.push(q*k);
  for(let j=1;j<q;j++){
   const d=mod(x+j*(j-1)*inv[2],q), k=mod(d*inv[mod(2*j,q)],q);
   z.push(q*k+j);
  }
  z.sort((a,b)=>a-b);
  for(let i=0;i<z.length;i++)best=Math.max(best,(z[i+1]??(z[0]+q*q))-z[i]-1);
 }
 return best;
}
function brute(q){
 let best=0;
 for(let x=0;x<q;x++)for(let y=0;y<q;y++){
  let a=x,b=y,t=0;
  for(let i=0;i<2*q*q;i++){
   t=a?t+1:0;best=Math.max(best,t);
   [a,b]=[b,mod(2*b-a+(i%q===q-1?-1:1),q)];
  }
 }
 return best;
}
for(const [q,want] of [[3,7],[5,16],[7,35],[11,58],[13,83],[17,115],[19,125],[23,221],[509,8240],[1009,19444],[2003,44207]]){
 if(exact(q)!==want||(q<=23&&brute(q)!==want))throw Error(q);
}
```

## A lower bound, only at residue level

The one-defect model also permits Ω(q log q) clean input residues as q grows. Choose v so that the first m block parameters 2v−1−4k have distinct squares (for example 4(m−1),…,0 with 2(m−1)<q). A block has no zero at all if χ((2v−1−4k)²−8x)=−1; this condition also excludes x=0. As x varies, the m distinct linear polynomials give at least q/2^m−O(m sqrt(q)+m) simultaneous nonresidue choices, by character-product expansion and Weil's squarefree bound. This is positive for m=floor((1/2−ε) log₂ q) and each fixed ε>0 at sufficiently large q. These mq residues have the required mixed periodic signs and nonvanishing recurrence, but they are not a prime existence result.

The mechanism is a longitudinal phase cut: an integer interval constrains k while the same sign controls a polynomial in the transverse phase j. Quotienting away the phase would lose the quadratic root count. The remaining factor between the logarithmic lower bound and the Kloosterman upper bound is open here.
