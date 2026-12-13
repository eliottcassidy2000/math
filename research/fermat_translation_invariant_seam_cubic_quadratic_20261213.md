# Translation-invariant covector seams: binary cubics, odd-prime quadratics

Here is a complementary structural result to [the unrestricted binary all-rank seam theorem](https://github.com/eliottcassidy2000/math/blob/6966bb0372208cef3291c9da204542fc7a703689/research/hardy_additive_seam_all_ranks_after_gap_seed_20261213.md). It classifies the *entire* translation-invariant sector and has a different answer for an odd prime. It does not replace the unrestricted theorem, nor imply an unrestricted result at odd p.

Let V=F_p^r. Choose a covector z(x) at each address and put E_z(x,y)=(z(y)−z(x))·(y−x). The condition here is translation invariance of the full scalar value: E_z(x,x+d)=F(d) for all x,d, and F(0)=0. At p=2 this is exactly translation invariance of the binary good/bad mask. At odd p a mask testing only zero versus nonzero is a weaker condition, not assumed equivalent.

## Classification over every prime field

First the kernel of z↦E_z consists of constants plus linear skew maps, with the extra diagonal-zero convention (automatic for odd p). To see that, subtract z(0), write f(x)=z(x)−z(0), and compare (0,x) to get f(x)·x=0. Expanding the general pair gives f(x)·y+f(y)·x=0. Taking y to run through a basis forces every coordinate of f to be linear, and the displayed identities impose alternation.

For an invariant scalar seam, every finite difference Δ_t z belongs to this kernel. Write Δ_t z(x)=b(t)+A_t x. The difference identity gives A_(t+s)=A_t+A_s; the prime field makes this linear in t. Also A_t u=A_u t by commutation of differences. Thus the trilinear form T(v,t,u)=v·A_t u is symmetric in the last two slots and alternating in the first and third slots. Cycling these transpositions gives T=−T. Consequently:

- **Odd p.** T=0, so Δ_t z is constant for all t. Then z is affine and F(d)=dᵗLd for some matrix L. Every homogeneous quadratic occurs (choose an upper triangular L).
- **p=2.** T is alternating in every pair. There is a unique squarefree homogeneous cubic P₃ whose distinct-index coefficients are those of T, and Δ_t(∇P₃)(x) has exactly this linear part. Subtracting ∇P₃ leaves an affine map. Conversely z(x)=b+Lx+∇P₃(x) gives F(d)=dᵗLd+P₃(d). On a cubic term x_i x_j x_k, all x-dependent cross terms cancel and the three copies of d_i d_j d_k sum to one. Linear squarefree terms come from the diagonal of L and quadratic terms from its off-diagonal entries. Hence the exact direction-function image is all Boolean polynomials of degree ≤3 with F(0)=0. Each direction function has exactly 2^(r+binom(r,2)) distinct covector lifts, by the kernel description.

## Minima within the invariant sector

Every nonzero d contributes q/2 unordered pairs for q=p^r, and F is even. Thus the number of zero-labelled edges is (q/2)(#{d:F(d)=0}−1).

At p=2, put B=1+F. This is a Boolean polynomial of degree at most three with B(0)=1. Its weight is at least 2^(r−3) for r≥3. Here is a short proof of the binary [Reed–Muller minimum-weight fact](https://doi.org/10.1016/j.ffa.2011.12.003). For a nonconstant degree-d function, some derivative is nonzero, has degree at most d−1, and has support at most twice the original support, giving the bound by induction. At equality a translate of the support is either identical (derivative zero) or disjoint (derivative has maximum possible size). The support is thus a coset of its translation stabilizer. Since it contains zero, it is a codimension-three linear subspace. This proves the eight-flat mask and the exact invariant minimum q(q−8)/16 at every r≥3. It gives a small proof *inside* the invariant sector, not a claim that all extremizers are invariant without the unrestricted proof.

At odd p and r≥2, if a homogeneous quadratic form has rank k, diagonalize and average additive characters over the values. A nonzero t contributes p^(r−k) χ(t)^k times the product of the k one-variable Gauss sums. Summing over t≠0 cancels for odd k and gives the number of zeros p^(r−1) ± (p−1)p^(r−k/2−1) for even k≥2, using the quadratic Gauss-sum square. Rank zero contributes q. The smallest zero count is p^(r−2), attained exactly by rank two with anisotropic nondegenerate quotient (e.g. x₁²−c x₂² for a nonsquare c). Thus the invariant zero-edge minimum is (q/2)(q/p²−1). The minimizing zero-edge masks consist of p² parallel codimension-two affine flats, with zero edges precisely within them. This uses scalar labels in F_p, not arbitrary palettes.

## A second-cost contrast

For binary r≥5 the [Kasami–Tokura low-weight restriction](https://doi.org/10.1016/S0019-9958(69)90150-8) gives the next Reed–Muller weight 3·2^(r−4), attained by x₁(x₂x₃+x₄x₅). Translate a support point to zero to retain B(0)=1. Hence the exact next invariant cost exceeds the minimum by q²/32. This is quadratic in q, versus the unrestricted linear gap 3q/8 for r≥15. The two notions of stability are different; an edit at one row need not preserve translation invariance. For odd p and r≥4 the same signed zero-count formula gives the second invariant gap q·p^(r−3)(p−1)²/2, attained at a rank-four form with the negative sign. At r=2 or 3 the second smallest zero count instead comes from odd rank and equals p^(r−1).

## What plane parity forgets

Every direction-only binary edge assignment satisfies affine two-plane parity, since each of the three directions appears twice. But for r≥4, the direction function d₁d₂d₃d₄ is unliftable: the classification forbids degree four. Thus already in the invariant sector the space of parity-legal good flags modulo covector-liftable flags has dimension Σ_{j≥4} binom(r,j), with the squarefree monomials of degree ≥4 as a basis. Fourfold direction differences recover precisely the missing degree test (test all basepoints). This yields an exact example of a local plane check that fails to recover a global scalar lift. It is a finite equivariance comparison, not a construction of an absolute shtuka.

## Example replay

```js

const w=(a)=>a.toString(2).replaceAll("0","").length;
const mon=Array.from({length:15},(_,i)=>i+1).filter(x=>w(x)<=3);
let min=16, binary=0;
for(let c=0;c<2**mon.length;c++){
 let z=0;for(let d=0;d<16;d++){let g=0;for(let j=0;j<mon.length;j++)if((c>>j&1)&&(d&mon[j])===mon[j])g^=1;z+=1-g;}
 if(z<min){min=z;binary=0;}if(z===min)binary++;
}
if(min!==2||binary!==15)throw Error("binary");
for(const [p,r,expected] of [[3,2,1],[3,3,3],[5,3,5]]){
 const terms=[];for(let a=0;a<r;a++)for(let b=a;b<r;b++)terms.push([a,b]);
 const digits=(n,k)=>Array.from({length:k},()=>{const d=n%p;n=(n-d)/p;return d});
 const pts=Array.from({length:p**r},(_,j)=>digits(j,r));
 let m=pts.length;for(let j=0;j<p**terms.length;j++){const c=digits(j,terms.length);let z=0;
  for(const d of pts)z+=terms.reduce((f,[a,b],i)=>f+c[i]*d[a]*d[b],0)%p===0;
  m=Math.min(z,m);
 }
 if(m!==expected)throw Error([p,r,m]);
}

```
