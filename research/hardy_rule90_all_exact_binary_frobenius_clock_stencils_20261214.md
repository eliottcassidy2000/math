# Every exact binary Frobenius stencil on a cyclic clock

The [nearest-neighbor obstruction at width 36](https://github.com/eliottcassidy2000/math/blob/b002adfedd8308fb5e049f327569bc62535f71c6/research/selfridge_fermat_pascal_named_holes_and_rule90_clock_lift_20261214.md) and the [arbitrary-seed first-digit criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/3235724a496a7484938e7fb405fa421f038d39f5/cards/marked-ray-escape/rule90-general-binary-seed-first-two-lifts.md) have an exact all-precision classification.

Write n=dm with d=2^h and m odd. Split the cyclic shift as T=JS with J of order d and S of order m. Write S^m−1=∏f_i(S) over F₂ with distinct irreducible factors of degrees e_i. Reduce a binary stencil in
```
F₂[C_n] ≅ ∏_i F_(2^e_i)[J]/(J^d−1)
```
using that odd spectral decomposition. Then the stencil lifts to U in Z₂[C_n] satisfying σ(U)=U², σ(T)=T², **if and only if** every component is zero or a single J-monomial c_i J^j with c_i≠0. These exponents may differ across the odd components. The exact lift is unique: replace each c_i by its Teichmüller representative and leave J^j in place. The number of liftable binary stencils is therefore exactly
```
∏_i [1+d(2^e_i−1)].
```

**Proof.** Hensel and CRT split Z₂[C_m] into unramified rings O_i of residue degrees e_i. The map σ fixes each factor and restricts to its arithmetic Frobenius φ (it doubles the exponent of the odd root of unity). Consider a solution in one O_i[C_d]. Its augmentation w=U(1) satisfies φ(w)=w². If w≠0 then taking valuations gives v₂(w)=0. For each nonzero residue there is the canonical Teichmüller representative solving this equation, and it is the unique one: a congruence mod 2^r between two solutions upgrades to mod 2^(r+1) after squaring and applying φ⁻¹. For residue zero the valuation argument leaves only w=0.

Since σ^h sends J to 1, U^d=φ^h(w). When w=0, all Fourier evaluations of U are zero over a splitting field of J^d−1 in characteristic zero, so U=0. Otherwise W=U/w satisfies W(1)=1 and W^d=1. Evaluate W at each d-th root ξ^j; every value is a d-th root of unity, so inverse discrete Fourier transform puts each coefficient in (1/d)Z[ξ] ⊂ Q(ξ). The coefficients also belong to O_i, in an unramified local field. The local cyclotomic field Q₂(ξ) is totally ramified: for d≥2 use (1+x)^(d/2)+1, Eisenstein at 2, with d=1 trivial. Thus each coefficient lies in Q₂. The intersection Q(ξ)∩Q₂ in the chosen embedding is Q, since the local cyclotomic field has the same degree as the global one and every local Galois automorphism fixes Q₂. Hence each coefficient is rational, with denominator dividing d (d times the coefficient is a rational algebraic integer). Its 2-adic integrality then makes it an ordinary integer. In the complex embedding Fourier Parseval gives sum of squares of these integer coefficients equal to 1. Exactly one coefficient is ±1 and W(1)=1 makes it +1. This proves W=J^j. Conversely each claimed monomial lift satisfies the equation directly.

**Width 36.** Its odd part 9 has factor degrees 1,2,6: they correspond to roots of orders 1,3,9, using ord₃(2)=2 and ord₉(2)=6. Exactly 5·13·253=16,445 binary stencils lift out of 2^36. The two taps of T+T^−1 lie on the distinct rails J and J^3, each with nonzero coefficient in every odd factor, so it fails. By contrast every binary seed on a single J-rail, not only the embedded odd subgroup rail, works. The allowed set is generally larger than the single-rail family since different odd factors can choose different rails. With h=1 the two taps coincide on the J-rail and the odd-clock answer returns. For a pure power-of-two clock the only liftable stencils are zero and the n literal shifts.

**Finite verification and precision trap.** An independent all-seed enumeration gave 16 binary seeds still admissible modulo 8 at width 8, despite only 9 exact lifts. Thus the width-36 Rule 90 failure at precision 8 is not a universal terminal test for binary seeds. Width 4 already has exactly 5 surviving seeds mod 8 and width 6 has 21 surviving mod 4, agreeing there with their exact counts. Not a statement about arithmetic divisor covers or Gilbreath.

```js
function check(n,max) {
  const N=1<<n;
  function ok(a,M) {
    const v=new Int32Array(n);
    for(let i=0;i<n;i++){
      v[(2*i)%n]+=a[i];
      for(let j=0;j<n;j++)v[(i+j)%n]-=a[i]*a[j];
    }
    return v.every(x=>x%M===0);
  }
  let A=Array.from({length:N},(_,m)=>[m,Array.from({length:n},(__,i)=>(m>>i)&1)]),out=[N];
  for(let r=2;r<=max;r++){
    const Z=[],used=new Set(),q=1<<(r-1);
    for(const [m,a] of A)for(let b=0;b<N;b++){
      const c=a.map((v,j)=>v+q*((b>>j)&1));
      if(ok(c,q*2)){Z.push([m,c]);used.add(m);}
    }
    A=Z;out.push(used.size);
  }
  return out;
}
for(const [n,counts] of [[2,[4,3,3,3,3]],[3,[8,8,8,8,8]],[4,[16,8,5,5,5]],[5,[32,32,32,32,32]],[6,[64,21,21,21,21]],[8,[256,48,16]]])
  if(check(n,counts.length).join()!==counts.join())throw Error(n);
```

## Finite abelian groups and arbitrary residue prime

The classification is not specific to a one-dimensional clock. Let G=P×M be any finite abelian group, with P its p-primary factor and |M| prime to p. On Z_p[G] take the ring endomorphism σ(g)=g^p. In each finite-field factor of F_p[M], every admissible mod-p stencil on P is zero or one group element of P times a nonzero field scalar. It has the same unique Teichmüller lift. Thus the total number is ∏_i [1+|P|(p^(e_i)−1)], with e_i the residue degrees of the prime-to-p factors. This applies to rectangular cyclic tori and finite abelian multiplication groups without identifying the different adjacency stencils.

Indeed the prime-to-p group algebra splits into unramified rings by characters (the character values are roots of unity of prime-to-p order, and the Fourier denominator |M| is a unit). Let p^h be the exponent of P. After normalizing augmentation as above, W^(p^h)=1; character evaluation and inverse Fourier transform on P put each coefficient in (1/|P|)Z[ζ_(p^h)] ∩ O_i. The translated p-power cyclotomic polynomial is Eisenstein, so the same disjointness argument makes these coefficients ordinary integers. Parseval and augmentation again give a single group element. No corresponding classification for nonabelian groups is asserted; in that case the p-power map need not even define the required ring homomorphism.
