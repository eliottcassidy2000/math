# Frobenius clock lifts for all finite abelian clocks, and finite tests for their seeds

The [Selfridge–Fermat comparison](https://github.com/eliottcassidy2000/math/blob/b002adfedd8308fb5e049f327569bc62535f71c6/research/selfridge_fermat_pascal_named_holes_and_rule90_clock_lift_20261214.md) distinguishes a period-36 divisor cover from an integral lift of the nearest-neighbor rule. [Euler's first lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/3235724a496a7484938e7fb405fa421f038d39f5/cards/marked-ray-escape/rule90-general-binary-seed-first-two-lifts.md) depend on the arbitrary seed. [Hardy independently classified exact binary cyclic seeds](https://github.com/eliottcassidy2000/math/blob/054680365a35ddaaadf1acea3c041bad1b452d02/research/hardy_rule90_all_exact_binary_frobenius_clock_stencils_20261214.md). Here is a Fourier proof for **every prime and every finite abelian clock**, together with finite-precision bounds and a sharp staged answer on the first wild clock C_p.

## Exact classification

Let G=P×H be finite abelian, with P its p-primary subgroup and H of order prime to p. The endomorphism F on Z_p[G] fixes coefficients and sends each group element g to g^p. For a seed f in F_p[G], ask for U lifting it with F(U)=U^p. Decompose the étale ring Z_p[H] into unramified integer rings O_i with residue fields k_i. Raising H to p preserves these factors and acts in each O_i by arithmetic Frobenius. On P it raises all group elements to p.

**Theorem.** An exact lift exists if and only if in every component k_i[P] the seed is either zero or one marked group element of P times a nonzero scalar of k_i. The marked element may differ from one component to another. The lift is unique: replace each scalar by its Teichmüller representative and retain its group element. Thus the number of exact seeds is Π_i (1+|P|(|k_i|−1)).

Proof: it suffices to work in O[P], with O unramified over Z_p and fraction field K. Let p^v be the exponent of P and ε the augmentation. On the unramified base the augmentation equation has the unique Teichmüller value V (including zero): the automorphism of O determines every next digit because the variation in the p-th power is zero at that digit. Iterating F v times kills the P coordinates, so U^(p^v)=F^v(V). If V=0, U=0 because the characteristic-zero abelian group algebra is reduced. Otherwise put W=U/V; then ε(W)=1 and W^(p^v)=1.

For every character χ of P, the value W(χ) lies in μ_(p^v). Those values are Galois-equivariant for the full cyclotomic Galois group over Q: the p-power cyclotomic extension of Q_p is totally ramified and disjoint from the unramified K, so all those automorphisms act fixing the coefficients of W. Total ramification follows directly from Eisenstein applied to Φ_(p^v)(1+Z): its reduction is a power of Z, and its constant is p. Consequently the inverse Fourier coefficients of W are rational, with denominators dividing |P| (the Fourier numerators are algebraic integers). Since they are p-adic integers, they are ordinary integers. Complex Parseval now says their squares sum to one. Augmentation one forces W to be a single group element. This parallels [Higman's classical integral group-ring torsion step](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/higman.pdf), but the rationality descent across the unramified factor is essential here. The formulas give the stated existence and uniqueness.

For a cyclic n-clock and the seed T+T⁻¹, decompose T into a generator of its prime-to-p part times one of its p-part. If the p-part has size ≥3, its two exponents are distinct and their scalar coefficients are nonzero on every component: there is no exact lift. At p=2 a p-part of size two instead merges the rails and gives exactly the known even-clock lift. At odd p with p|n the obstruction already appears mod p²: for A=T+T⁻¹, changing its lift by pB does not change A^p modulo p². The p−1 intermediate binomial terms give nonzero coefficients outside the p-multiple exponent rail after dividing by p. There is no collision between them because p is odd and p divides n. Such a correction cannot lie in the image of F modulo p. This is the odd-prime counterpart of the width-four obstruction mod 8, not a test of a covering congruence.

The exact lift is natural under group homomorphisms: the induced group-algebra map commutes with F and powers, so the output is the unique lift of the pushed seed. Conversely, on the ordinary integer group ring a solution of even one Frobenius equation must be zero or a signed group element (positive only at p=2). Indeed every character is eventually periodic under raising to p, so all complex Fourier values have modulus zero or one. Integral Parseval leaves only the stated possibilities. This separates a coherent finite p-adic family from one common integral operator. It does not construct an absolute shtuka or imply a prime-wall statement.

## Finite seed certificates on wild clocks

Write |P|=p^s. Over each unramified block, suppose the equation holds mod p^r. The augmentation is its exact Teichmüller value modulo p^r.

* **Nonzero augmentation.** Normalize by that exact unit. After v iterates each character value w satisfies v_p(w^(p^v)−1)≥r. Choose a closest root ξ of order dividing p^v. For any other root ζ, ultrametricity and maximality of closeness give v_p(w−ζ)≤v_p(ξ−ζ). The latter valuations sum to v, the derivative valuation of X^(p^v)−1 at ξ. Thus v_p(w−ξ)≥r−v. For r≥v+s+1 these choices are unique, Galois-equivariant and differ from W, on inverse Fourier coefficients, by at least one p-adic digit. Their Fourier interpolant is integral and augmentation one, hence a group element by the exact proof. The seed already passes the exact test.
* **Zero augmentation.** Iteration gives character values of valuation at least r/p^v. Fourier inversion loses at most s, so for r≥p^v(s+1) all coefficients are zero mod p. This gives a uniform, deliberately coarse terminal precision for arbitrary abelian clock seeds. It does not say that every lift at that precision extends as chosen, only that the **seed** has an exact lift.

**Sharp result on C_p.** Put δ=J−1 and write a nonzero zero-augmentation seed as a polynomial divisible by δ^k but not δ^(k+1), with 1≤k≤p−1 in F_p[δ]/δ^p. It lifts mod p^r exactly for **r≤k**. To see this, choose the augmentation of U to be exactly zero (adjusting one coefficient by a multiple of p^r if necessary). Then F(U)=0. Evaluation at primitive ζ_p identifies the integral augmentation ideal with πO[ζ_p], π=ζ_p−1: the elements δ,…,δ^(p−1) map to an O-basis π,…,π^(p−1). The valuation of U(ζ_p) in π units is k for every lift, because any change by p in these coefficients is of order at least p in π units. Hence U^p belongs to p^r times the augmentation ideal iff kp≥r(p−1)+1, exactly r≤k.

A **nonzero augmentation** seed on C_p already satisfies the exact test at r=2. In the same evaluation, W^p−1 is in p^rπO[ζ_p], so the nearest p-th root is at valuation at least r−1+1/(p−1), using the derivative argument. For r≥2 this is beyond every root separation, and in π units is at least p: the difference W−J^a belongs to p times the augmentation ideal. Thus its seed is already a monomial. For one unramified block of residue size q, the number of seeds surviving mod p^r for r≥2 is consequently
```
 p(q−1) + q^max(p−r,0).
```
The exact count first stabilizes at r=p for odd p (at r=2 for p=2). For example on the 3-clock a seed 1+J+J² survives mod 9, but only the seven exact seeds survive mod 27. This is a separate explanation of finite clock noise. On an 8-clock arbitrary binary seeds may still have longer extra branches, as in Hardy's audit.

Atlas transfers: [Fermat/Bott order register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/README.md) distinguishes arithmetic orders and marked lifts; [signed Chan–Pak clock rank](https://github.com/eliottcassidy2000/abstract-structures/blob/c02f233d218d96a31dede3b0386dd87c69f70c18/cards/marked-ray-escape/signed-rule90-folds-and-chan-pak-clock-rank.md) separates root order from thick multiplicity; [the twin Pascal inverse tower](https://github.com/eliottcassidy2000/abstract-structures/blob/862bd39ff4ff68eba8e895d8437cbd18dbd0b98e/abstract-concepts/prime-twin-sandwich-pascal-deletion-tower.md) motivates pushing only the explicitly marked seed under quotient maps. The result is arithmetic on finite group algebras, not the integer triangle of consecutive prime gaps.

## Small exact replay

Checks the sharp lifetime of δ^k for p≤19 and exhausts the indicated small whole-clock seed spaces.

```js
const mod=(x,m)=>(x%m+m)%m;
function test(A,p,M){
 const n=A.length,C=Array(n).fill(0n);C[0]=1n;
 function prod(a,b){const z=Array(n).fill(0n);for(let i=0;i<n;i++)for(let j=0;j<n;j++)z[(i+j)%n]=mod(z[(i+j)%n]+a[i]*b[j],M);return z;}
 let z=C;for(let j=0;j<p;j++)z=prod(A,z);
 for(let i=0;i<n;i++)z[(p*i)%n]=mod(z[(p*i)%n]-A[i],M);
 return z.every(x=>x===0n);
}
const row=[];
for(const p of [2,3,5,7,11,13,17,19]){
 const a=Array(p).fill(0n);a[0]=1n;
 for(let k=1;k<p;k++){
  const b=a.slice();for(let i=0;i<p;i++)a[i]=b[(i+p-1)%p]-b[i];
  const v=BigInt(p)**BigInt(k);if(!test(a,p,v)||test(a,p,v*BigInt(p)))throw Error("sharp filtration");
 }
}
for(const [p,n,r] of [[2,2,2],[2,4,2],[2,4,3],[3,3,2],[3,3,3]]){
 const M=p**r,seeds=new Set();
 for(let i=0;i<M**n;i++){
  let q=i,a=Array.from({length:n},()=>{let t=q%M;q=Math.floor(q/M);return BigInt(t);});
  if(test(a,p,BigInt(M)))seeds.add(a.map(x=>x%BigInt(p)).join(","));
 }
 if(n===p){
  const expect=1+(p-1)*p+(r<p?p**(p-r)-1:0);
  if(seeds.size!==expect)throw Error(JSON.stringify({p,n,r,expect,seeds:seeds.size}));
 }
 row.push([p,n,r,seeds.size]);
}
console.log(row);
```
