# A finite precision test for exact Frobenius lifts on a cyclic clock

**Proved.** Let p be any prime, let n=p^s m with p∤m, and let R=Z_p[C_n] with the endomorphism σ(T)=T^p. The reductions mod p of exact solutions to σ(U)=U^p are exactly the stencils that are either zero or one wild monomial on each tame spectral factor. Each has a unique exact lift. Moreover one finite test suffices for exact *seed* liftability: if s≥1, solvability mod p^(2p^s) is equivalent to exact liftability of the given seed. For a spectral component with nonzero augmentation, the much shorter bound p^(s+2) suffices, and there is a specific precision estimate. These bounds are sufficient, not asserted minimal.

This extends [Gauss's nearest-neighbor clock test](https://github.com/eliottcassidy2000/math/blob/b002adfedd8308fb5e049f327569bc62535f71c6/research/selfridge_fermat_pascal_named_holes_and_rule90_clock_lift_20261214.md) and [Euler's first two arbitrary-binary-seed equations](https://github.com/eliottcassidy2000/abstract-structures/blob/3235724a496a7484938e7fb405fa421f038d39f5/cards/marked-ray-escape/rule90-general-binary-seed-first-two-lifts.md). [Hardy independently classified exact binary seeds](https://github.com/eliottcassidy2000/math/blob/054680365a35ddaaadf1acea3c041bad1b452d02/research/hardy_rule90_all_exact_binary_frobenius_clock_stencils_20261214.md). The effective precision bound and the arbitrary-p formulation are the additional conclusions here.

## Split the tame base, not the wild lattice

Write C_n=C_m×C_D, D=p^s, and denote a generator of the wild factor by J. Hensel lifting the distinct irreducible factors of S^m−1 mod p decomposes the tame algebra into unramified rings of integers O_i, of degrees d_i. The tame substitution S↦S^p preserves each factor and acts as its Frobenius φ_i. On O_i[C_D], σ acts by φ_i on coefficients and J↦J^p. The augmentation ε sets J=1.

If σ(U)≡U^p mod p^r, then a=ε(U) is congruent mod p^r to the Teichmüller lift of a mod p: it solves φ_i(a)=a^p mod p^r, and the next digit is forced because a p-th power gains one p-adic digit on changing its base by a multiple of p. For a nonzero residue, divide by this exact Teichmüller unit. Iterating σ exactly s times then gives V^D≡1 mod p^r for the normalized V. For a zero residue, it gives U^D≡0 mod p^r instead. Both assertions use σ^s(J)=1 and the tame automorphism on coefficients.

## The gluing loss at each wild step

For s≥1, put f=J^(D/p)−1 and g=Φ_D(J). In O_i[J], (f,g)=(f,p) since g≡p mod f. The two quotients O_i[C_(D/p)] and O_i[ζ_D] glue over (O_i/p)[C_(D/p)]. The map from O_i[C_D] is injective: f and g are coprime over the fraction field, and monic division proves (f)∩(g)=(fg) over O_i. The image consists of pairs equal in the common quotient, by the usual two-ideal gluing sequence. In particular, if both images of an element are divisible by p^(e+1), the element itself is divisible by p^e: after division by p^e the pair is still zero in the common quotient. This one-digit loss must be budgeted; reducing the two images separately mod p is not an injective test on the integral lattice.

The primitive cyclotomic quotient is a domain (g(1+X) is Eisenstein). If v_p(V(ζ_D)^D−1)≥r, choose the nearest D-th root of unity ξ=ζ_D^b. For every other root ξ', maximality of v_p(V(ζ_D)−ξ) and the ultrametric inequality give
```
v_p(V(ζ_D)−ξ') ≤ v_p(ξ−ξ').
```
The sum on the right over the other roots is s, the valuation of the derivative D ξ^(D−1). Factoring x^D−1 therefore gives v_p(V(ζ_D)−ξ)≥r−s. If V(ζ_D) is itself a root the conclusion is immediate.

**Unit branch.** By induction for r≥s+2, the lower-clock image of V is a monomial modulo p^(r−s), while its primitive image is ζ_D^b modulo the same precision. The base s=0 is augmentation, and the induction at s−1 gives at least r−s digits. The two monomials agree in their common residue quotient, so their exponents are congruent modulo D/p. Subtract J^b and use the one-digit gluing estimate. Thus V≡J^b mod p^(r−s−1). Restoring the Teichmüller unit gives the claimed approximation.

**Zero branch.** For any integer e≥1, r≥(e+1)D forces U≡0 mod p^e. Indeed the primitive image has valuation at least r/D≥e+1 by its D-th power. The lower image is divisible by p^(e+1) by induction, since (e+2)(D/p)≤(e+1)D. Glue and spend one digit. The base s=0 follows from the forced augmentation. In particular r=2D detects the zero branch mod p; for s≥1 this also exceeds or equals the unit threshold s+2.

At arbitrarily high r these approximations give exactly U=0 or U=[a] J^b on each factor. Conversely those formulas solve σ(U)=U^p, and their residue uniquely determines a and b when a≠0. The theorem therefore recognizes **whether the seed has an exact lift**. It does not say that every finite approximate solution extends with its full higher-digit data.

## Counts and the Rule 90 bridge

The exact number of liftable seeds is
```
∏_i (1 + p^s(p^d_i−1)).
```
At p=2 and n=36 the tame factor degrees are 1,2,6, hence the count is (1+4)(1+12)(1+252)=16,445. The nearest-neighbor stencil T+T⁻¹ has two distinct wild powers, with two nonzero tame coefficients, so it fails in every tame factor when 4 divides n. A stencil on a single common wild rail always lifts, and different tame factors may pick different rails. This contrasts with the all-covered arithmetic clock of Selfridge and with any purely linear Rule 90 read in characteristic two.

The [sevenfold seam](https://github.com/eliottcassidy2000/math/blob/8d930f3dec93fa3ec178f14d6101ff3c4cdd088d/research/rule90_chanpak_sevenfold_frobenius_integral_seam_20261214.md) has a separate mod-49 obstruction in an isolated fine chart, and [physical tournament feasibility](https://github.com/eliottcassidy2000/math/blob/af1ec02231873f8b5c0feab6cd3d3e9aa4ec77b1/research/chanpak_rule90_positive_bank_gluing_not_tournament_20261214.md) can fail even when linear comparisons agree. None of these local statements constructs an absolute shtuka or proves Gilbreath.

## Historical draws and replay

- [August anti-invariant vertical residue gate](https://github.com/eliottcassidy2000/math/blob/c91aaf7cd5b220d3d013a723de58e28a111d3732/01-canon/theorems/THM-3775-quadratic-anti-invariant-vertical-residue-gate.md) separates one component from the shared diagonal in a provisional Jacobian model. Here the tame factors are actual ring factors, while the wild pieces need a congruence. No Jacobian assertion is used.
- [October ramified tournament recurrence](https://github.com/eliottcassidy2000/math/blob/5b210080cb0ae1d466639cc54b71a2c7faa6cbe4/05-knowledge/results/session111_scale_connections_20261030/README.md) loses independent block action if a shared residue is dropped. Here the shared group-ring residue is the exact source of the one-digit loss.
- [December quintic Kummer interpolation](https://github.com/eliottcassidy2000/math/blob/f94b778eae56e8e0cbb8fa6a6e1ddb25bf179990/05-knowledge/results/paley21_quintic_ports_20261203/KUMMER.md) distinguishes selectable local Frobenius patterns from the much smaller fixed norm-one unit family. Here all finite stencils are equally valid base data but only a specific set can arise from exact Frobenius-fixed lifts.

The independent small-clock replay enumerates finite lifts and recognizes the predicted exact seeds using primitive tame idempotents over F_p. At width 8 mod 8, 16 binary seeds survive but just 9 lift exactly; 15 still survive mod 16, illustrating that one more test need not suffice. At p=3, n=3, seven seeds are exact. The replay is not the proof of the sufficient precision bound.

```js

const md=(x,p)=>(x%p+p)%p;
function conv(a,b,p){const n=a.length,z=Array(n).fill(0);for(let i=0;i<n;i++)if(a[i])for(let j=0;j<n;j++)if(b[j])z[(i+j)%n]=md(z[(i+j)%n]+a[i]*b[j],p);return z;}
function mul(a,b,p){let d=a,z=Array(a.length).fill(0);z[0]=1;for(let k=b;k--; )z=conv(z,d,p);return z;}
const eq=(a,b)=>a.every((x,i)=>x===b[i]), nonzero=a=>a.some(Boolean);
const digits=(x,b,n)=>Array.from({length:n},()=>{const y=x%b;x=Math.floor(x/b);return y;});
function pred(a,p){
 const n=a.length;let m=n,s=0,d=1;while(m%p===0){m/=p;s++;d*=p;}
 const ids=[];
 for(let j=1;j<p**m;j++){const e=digits(j,p,m);if(eq(conv(e,e,p),e))ids.push(e);}
 const atom=ids.filter(e=>!ids.some(f=>!eq(e,f)&&eq(conv(e,f,p),f)));
 const J=Array.from({length:d},()=>Array(m).fill(0));
 for(let i=0;i<n;i++){const x=i%d,y=i%m;J[x][y]=a[i];}
 return atom.every(e=>J.filter(z=>nonzero(conv(z,e,p))).length<=1);
}
function ok(a,p,M){
 const v=Array(a.length).fill(0);a.forEach((x,i)=>v[(p*i)%a.length]=md(v[(p*i)%a.length]+x,M));
 return eq(v,mul(a,p,M));
}
function run(p,n,R){
 const pow=p**n, rows=Array.from({length:pow},(_,i)=>digits(i,p,n));
 const predicts=new Set(rows.filter(a=>pred(a,p)).map(a=>a.join()));
 let states=rows,out=[rows.length],survive=[];
 for(let r=2;r<=R;r++){
  const h=p**(r-1),next=[];
  for(const a of states)for(const d of rows){const z=a.map((x,i)=>x+h*d[i]);if(ok(z,p,p*h))next.push(z);}
  states=next;out.push(states.length);
  const seed=new Set(states.map(a=>a.map(x=>x%p).join()));
  if([...predicts].some(x=>!seed.has(x)))throw Error("necessary");
  survive.push(seed.size);
 }
 console.log({p,n,R,out,survive,exact:predicts.size}); 
}
for(const d of [[2,1,5],[2,2,5],[2,3,4],[2,4,5],[2,6,5],[2,8,4],[3,2,3],[3,3,4]])run(...d);

```
