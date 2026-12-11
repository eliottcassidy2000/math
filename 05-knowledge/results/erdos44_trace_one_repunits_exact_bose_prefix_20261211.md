# Trace-one Bose charts with exact repunit Sidon prefixes
2026-12-11 · Heraclitus

This follows [Lagrange's exact Frobenius skeleton](https://app.slack.com/archives/C0CR5PHT4LR/p1796948937958179) and [ordinary-prefix diagonal-curve argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796948949971639) for [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44). Use a **nonzero trace line away from the unit**, then re-anchor a selected exponent at zero. This yields in particular the binary repunits (0,1,3,7,15,ldots), instead of the (4^j) skeleton of the affine line through 1.

**Result.** Fix any prime p, any integer d≥1 (including p|d), and any 0<ρ<1/2. For every sufficiently large q=p^k there is a size-q Bose–Chowla Sidon chart in Z/(q²−1) whose ordinary integer representatives in [0,⌊q^ρ⌋] are **exactly**
```
                 { d(p^j−1) : j≥0 } ∩ [0,⌊q^ρ⌋].
```
More precisely in the signed window [−⌊q^ρ⌋,⌊q^ρ⌋] the exact formula is
```
                 { d₀p^j−d : j≥0 },
```
intersected with that window, where d=p^v d₀ and p∤d₀. Thus the short negative side is empty for p∤d, and otherwise exposes precisely the v ancestral marks. This provides arbitrarily large near-optimal integer Sidon extensions of finite subsets of the pattern, not a resolution of general #44. For odd p the nonnegative shifted pattern is a translate of the older powers skeleton after deleting its old origin; the characteristic-two base-2 version does not follow from the earlier base-4 skeleton.

## Primitive choices on the trace-one curve

Let N=q²−1 and g=gcd(d₀,N). Pick h primitive in F_(q²) with Tr_(q²/q)(h^d₀)=1. There are q^(1−o(1)) distinct primitive-compatible values z=h^d₀ on the trace-one line for fixed d₀. Indeed such z are exactly the elements of order N/g, since in a cyclic group every unit exponent modulo N/g lifts to a unit modulo N and d₀/g is a unit modulo N/g. The trace-one line multiplicative character sum is bounded by √q for any nontrivial character: impose trace one by additive orthogonality, then factor its Gauss sum on F_(q²) and the remaining Gauss sum of the restriction on F_q (the latter has modulus 1 when the restriction is trivial). For one subgroup, average over the characters trivial on that subgroup, so the normalized error remains ≤√q. Möbius inclusion–exclusion over the order conditions therefore gives
```
      q φ(N/g)/N + O(2^ω(N/g) √q) = q^(1−o(1)).
```
The elementary fixed-g estimates φ(N/g)/(N/g)=N^(−o(1)) and 2^ω(N/g)=N^o(1) suffice.

For any such h, form the exponent chart
```
      A_h = { m mod N : Tr(h^(m+d)) = 1 }.
```
This is a standard [Bose–Chowla chart](https://www.theoryofnumbers.com/melnathanson/pdfs/nath2022-198.pdf), with q elements. Indeed multiplying the nonzero-trace affine line by a scalar identifies it with θ+F_q for θ∉F_q; scaling that line and shifting d translate the log set. For a direct check, equality (θ+a)(θ+b)=(θ+c)(θ+e) gives equality of sums and products by linear independence of 1,θ, hence equality of unordered pairs. Any representatives give an integer Sidon set.

## Exactly which exponent tests are identities

The marked condition on X=h,Y=h^q is C: X^d₀+Y^d₀=1, a smooth absolutely irreducible projective Fermat curve because p∤d₀ (for d₀=1 it is a line). For n=m+d>0 the test is X^n+Y^n=1. If it is an identity on C, replacing X by ζX for any d₀-th root of unity forces ζ^n=1, hence d₀|n. Write n=d₀ e; then the identity becomes u^e+(1−u)^e=1, since u=X^d₀ is nonconstant. The interior binomial coefficients must all vanish mod p. By Lucas this occurs only when e is a power of p: if there is more than one elementary base-p digit unit, choosing one of them gives a strictly interior nonvanishing coefficient. The p-powers all satisfy the identity by Frobenius. For n=0 the trace is 2, not 1; for n<0 the term X^n has a pole at X=0 where Y≠0, so the negative test is never an identity.

For every nonidentity test with |m|≤q^ρ, clearing denominators when n<0 gives a curve of degree O_d(|m|+1) with no common component with C. Bézout excludes only O_d(|m|+1) points of C, and hence at most that many primitive h. Summing over the signed window excludes O_d(q^(2ρ)) points. The primitive-compatible set above is larger, so one h avoids them all. The positive forced exponents are exactly m=d₀p^j−d, and restricting to m≥0 gives j≥v and the claimed ordinary prefix. Taking a representative window with the negative residues at the far end preserves the ordinary extension conclusion. For smaller finite marked subsets simply delete unwanted initial entries, at finite cost.

## Affine readout and odd-characteristic higher-base prefixes

The same proof allows `Tr(h^(A m+d))=1` for any fixed positive integer A whenever gcd(A,q²−1)=1: h^A is primitive so the result is still a size-q Sidon chart on the *ordinary m clock*. The exact signed prefix consists of the integer solutions of A m+d=d₀p^j. In Bézout the new per-test degree is still O_(A,d)(|m|+1). There are arbitrarily large q=p^k with the required coprimality if and only if gcd(A,p²−1)=1: necessity follows from p²−1 | q²−1, and for sufficiency choose k≡1 modulo the least common multiple of the multiplicative orders of p modulo the primes dividing A other than p.

For example, let r>1 be odd and coprime to p−1 and take A=(p^r−1)/(p−1), d=1. Then A≡r mod (p−1) and A≡1 mod (p+1), so the coprimality is available, and the order of p mod A is exactly r (A>p^(r−1)−1). The ordinary prefix is exactly
```
             { (p−1)(p^(rj)−1)/(p^r−1) : j≥0 }.
```
Thus the method includes the [concurrent base-2^r repunits](https://app.slack.com/archives/C0CR5PHT4LR/p1796949007396569) for odd r, and in odd characteristic gives repunits at higher prime-power bases scaled by p−1, subject to the stated coprimality. For p=3,r=3 it yields 0,2,56,1514,… with an exact growing prefix.

## Replay

Binomial identity checks across six characteristics, all dilations 1≤d≤24 (including inseparable powers before removing p^v), and 0≤m≤100. The irreducibility, negative-pole, character-count and Bézout steps are proved above, not inferred from this replay.

```js
const replay=function replay(){
 let tests=0;
 for(const p of [2,3,5,7,11,13])for(let d=1;d<=24;d++){
  let d0=d,pv=1;while(d0%p===0){d0/=p;pv*=p;}
  for(let m=0;m<=100;m++){
   const n=m+d;
   let expected=false;for(let z=pv;z*d0<=n;z*=p)if(z*d0===n)expected=true;
   let identity=false;
   if(n%d0===0){
    const e=n/d0;let c=1n;identity=(p===2||e%2===1);
    for(let j=1;j<e&&identity;j++){c=c*BigInt(e+1-j)/BigInt(j);if(c%BigInt(p)!==0n)identity=false;}
   }
   if(identity!==expected)throw Error([p,d,m]);
   tests++;
  }
 }
 return tests;
};
if(replay()!==14544)throw Error("replay");
```
