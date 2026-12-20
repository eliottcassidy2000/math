# Period 24: the marked Riesel–obstinate symmetry space

The [wheel archive](https://github.com/eliottcassidy2000/math/blob/9564c746c187d2a84f5e98da0ae8251d6b076536/05-knowledge/results/wheels_spine14_shield_20261116/WHEELS2.md) identifies Erdős’s cover with the Riesel wheel. Keep the prime labels (3,5,7,13,17,241), whose orders for base 2 are (2,4,3,12,8,24). Here are its exact symmetry space and exception-free arithmetic lift.

On Z/24 = Z/8 × Z/3 the dyadic labels 3,5,17 cover at most seven left residues. For every remaining left coordinate all of 7,13,241 must reach it, each with a different right coordinate. Since 241 reaches one left coordinate only, there is exactly one hole h. The three dyadic classes must be disjoint: they are precisely the three siblings along the branch to h in the binary residue tree. Thus the complete marked profile is (h, bijection from {7,13,241} to Z/3). There are 8·6=48 profiles. Exponent translation divides them into two free 24-orbits, distinguished by right-coordinate orientation; reflection swaps them. The dihedral action is free and transitive. The full affine group is Aff(Z/8) × Aff(Z/3); its point stabilizer is the group of units mod 8, a Klein four. This affine group is the normalizer of the regular translations of the exponent cycle: after removing a translation, a normalizing permutation must be multiplication by a unit.

For any given k, a label p divides k·2^n−1 precisely when it divides k−2^(−n) modulo p. Hence reflecting the exponent transports a Riesel cover to the additive residual k−2^n *with the same coefficient k*. CRT gives 48 odd classes modulo 11,184,810; the smallest positive odd representatives in the two rotational orbits are 509203 and 992077. For additive obstinacy we must exclude residuals equal to the dividing prime. The accompanying replay checks p+2^n modulo 5,592,405 for every one of the six labels and all 24 exponent residues, including zero, against all 48 coefficient classes: none coincides. Every positive coefficient in the 48 classes is obstinate, not merely composite for large residuals. For the negative Riesel cover all dividing primes are proper since all coefficients in these classes exceed every label. Negation transports to the plus-sign cover; its smallest odd representative in this palette is 271129. No coefficient is covered on both signs *by this palette*: every cover needs label 7, and its cyclic multiplier group has odd order three and does not contain −1. None of these minima is an unrestricted Riesel or Sierpiński minimum proof.

## How the other sources connect

The [automorphism-tower preprint](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf) gives a metabelian seed, of order 9,461,760, with strictly growing finite automorphism iterates. Its induction relies on an automorphism calculation of semidirect products involving a normal subgroup of order four in the UT4(2) calculation. Our finite marked clock uses the same *local affine factor* as part of its seed: for odd prime p, Aut(D_(2p)) = F_p ⋊ F_p^×, from the choices r↦r^a, s↦r^b s. Doubling generates the cyclic subgroup in the multiplier part. The paper's seed has these dihedral factors for p=3,5,7 (and p=11). The finite clock is not its divergent tower; divergence also does not exhibit an eventual cycle of least period >1 or a Collatz equivalence. Compare the archive's [marked rather than unmarked height counts](https://github.com/eliottcassidy2000/math/blob/3fb0f215b9642285ae4451242e67a9c52e78ef15/research/fermat-marked-automorphism-tower-height-spine-independence-polynomial.md).

The [elliptic symmetric-power preprint](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf) uses an arithmetic analogue of Frobenius-graph intersections. A global height lower bound and local intersection upper bounds are the claimed mechanism for cancellation in weighted prime-power sums. There is a literal local symmetry: at good p with normalized Frobenius eigenvalues z,z^(-1), the mth symmetric-power trace on the nth iterate is Σ_(j=0)^m z^((m−2j)n). Inversion preserves that trace and a sign twist multiplies it by (−1)^(mn). Even m therefore forgets the sign entirely. The marked wheel has a parallel information loss: an unlabelled odd-coordinate fibre cannot distinguish the two orientations. This local transfer supplies no global height inequality, analytic cancellation, or verification of the paper’s critical-line claim.

## Finite replay (JavaScript)

```js
const p=[3,5,7,13,17,241],d=[2,4,3,12,8,24], F=(1<<24)-1;
const M=p.reduce((a,b)=>a*b,1);
const mod=(x,m)=>(x%m+m)%m, odd=x=>x%2?x:x+M;
function pow(e,m){let x=1;while(e--)x=2*x%m;return x;}
const hits=[];
function visit(i,k,b){
 if(i===p.length){if(b===F)hits.push(k);return;}
 const q=M/p[i];let inv=1;while(q*inv%p[i]!==1)inv++;
 for(let a=0;a<d[i];a++){
   let m=0;for(let t=mod(-a,d[i]);t<24;t+=d[i])m|=1<<t;
   visit(i+1,(k+pow(a,p[i])*q*inv)%M,b|m);
 }
}
for(let i=0;i<p.length;i++){
 if(pow(d[i],p[i])!==1)throw Error("order");
 for(let j=1;j<d[i];j++)if(pow(j,p[i])===1)throw Error("order");
}
visit(0,0,0);
const seen=new Set(),mins=[];
for(const a of hits.sort((a,b)=>odd(a)-odd(b))){
 if(seen.has(a))continue;
 mins.push(odd(a));let x=a,j=0;
 do{seen.add(x);x=2*x%M;j++;}while(x!==a);
 if(j!==24)throw Error(j);
}
for(const k of hits)for(const q of p)for(let n=0;n<24;n++)
 if((q+pow(n,M))%M===k)throw Error([k,q,n]);
if(M!==5592405||hits.length!==48||String(mins)!=="509203,992077"||
 Math.min(...hits.map(x=>odd(mod(-x,M))))!==271129)throw Error("census");
```

## The trace of the profile representation

There is a second exact representation-theoretic transfer. Over C, the permutation module on the 48 profiles is the tensor product C[Z/8] ⊗ C[S3], with the right factor acted on regularly. On the left, the eight Fourier modes split by the *order of the character*, into four irreducibles of dimensions 1,1,2,4. Indeed a translation has distinct eigenvalues on those modes and the units act transitively within each exact-order class. A submodule is a span of some modes and would have to be unit-invariant, which proves irreducibility of each class. On the right the regular character gives trivial ⊕ sign ⊕ two copies of the 2-dimensional standard module. The orientation difference lies precisely in the sign summand; forgetting the marked right-hand assignment projects onto the trivial summand. In particular the affine permutation character at (u,a) is zero unless its right affine component is the identity. If the right component is the identity the character is six times the number of h mod 8 solving (u−1)h=−a mod 8, an exact gcd test. This is an actual character identity for the finite wheel, not an estimate for the elliptic Euler product.
