# Two mixed rounds measure projective alignment to exact p-adic precision

Let R be the unramified cubic order over Z_p with residue field F_(p³), and let ℓ:R→Z_p be a linear read nonzero modulo p. Use a repeating list of m adjusted unit seeds u_j (each includes its first-round time shift), with λ the unit shift across one round. Assume λ is nonscalar modulo p. The observation matrix on a variable state X∈R has rows
```
ℓ(u_j X), ℓ(λ u_j X),   j=0,…,m−1.
```
Let h be the largest precision at which all u_j/u_0 are scalar modulo p^h, with h=0 for already distinct projective reductions and h=∞ for exact alignment.

**Exact Smith factors:** 1, 1, p^h, interpreting the last as zero when h=∞. In particular a primitive state cannot have two full zero rounds beyond precision h. Every finite h is attained if the state can be chosen freely, not necessarily if the state must lie in a prescribed clock orbit. This lifts the [first-digit alignment test](https://github.com/eliottcassidy2000/math/blob/ed2b16c3f3dc43e5e4181e754b49420422b3356d/research/riemann-chan-pak-periodic-mixed-clock-zero-runs.md).

**Proof:** absorb u_0 into X. The first two rows, ℓ and ℓ∘λ, are independent modulo p: a nonzero linear combination would compose ℓ with multiplication by a nonzero field element. Every further pair reduces to their scalar multiples modulo p^h. So eliminating the first two columns by unimodular operations leaves entries divisible by p^h. If h is finite, choose j with u_j/u_0=a+p^hβ, β nonscalar mod p. The third-column direction is the one-dimensional common kernel K of ℓ and ℓ∘λ modulo p. If both reduced remainder rows vanished on K, multiplication by β would preserve K. That would give an eigenline over F_p for a nonscalar field multiplier, impossible. Hence the final Smith factor is exactly p^h. This differs from the [one-clock equal-step factors](https://github.com/eliottcassidy2000/math/blob/612cfc986d1bfe8d83b778ded3158da93e252a9d/research/chan-pak-cubic-clock-equal-step-smith-defect.md) 1,p^h,p^(2h): the loss here is in the alignment of labels, not in the across-round shift.

## Why the six-read word dies at 25

For the II/IP/PP word at five, the first-digit stride is d≡3 mod 31. Here λ uses stride 3d and is nonscalar mod 5. The first two adjusted seeds cannot align mod 25 at *any* lift of d, independent of the starting phase. Using the projective states from the [three-skew clock notes](https://github.com/eliottcassidy2000/math/blob/62a8ca0ac3df9e8982195b01f43ac339101e46ba/research/chan-pak-tribonacci-cubic-norm-one-factor-three.md) in companion coordinates, set x=v_II, w=C³v_IP. Mod 25, x=(6,6,12), w=(22,2,19), so w≡2x mod 5. The next-digit mismatch e=(w−2x)/5 mod 5 is (2,3,4). The stride correction z=(C³¹w−w)/5 mod 5 is (3,0,0). All possible lifts change e by a multiple of z; changing the scalar makes an additional multiple of x. But det(x,z,e)=1 mod 5. Thus h=1 for every such stride. The six-read failure comes from label misalignment; a different start cannot repair it.

For an aligned base phase at any prime with full matrix clock C^M=I mod p, this same determinant is a one-test obstruction to a mod-p² alignment. It depends on the two fixed seeds, not the orbit point of the zero pair.
