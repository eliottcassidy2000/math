# One raw prime reads any prescribed Pell exponent modulus

The [single-prime branch and multi-digit theorem](https://github.com/eliottcassidy2000/math/blob/7ec3d0deb99a4abe327d0cae6dcd9feace1dee35/research/collatz-pell-chebotarev-single-prime-all-marked-digits.md) and [high-layer recovery](https://github.com/eliottcassidy2000/math/blob/2330bc718294e4c2ade2dd82c0f20363be55df2a/research/collatz-pell-same-layer-reflection-center-diversity.md) can be strengthened together. For any finite modulus M, a positive-density set of **individual residue-field primes** reads e mod M from the raw seed B of the fixed sharp Pell pair. No branch, dyadic mark, prime-power query, or prime ceiling is required. This includes higher powers of the target primes, not only their first phase digits.

Write M=2^b Q with Q odd. Take b≥1 by enlarging M if required. Let ℓ≥7 be a prime not dividing Q. Put D=lcm(3,Q) and
`
                     F = Q(ζ_(2^(b+2) · ℓ · D)).
`
The notation Q in the field expression denotes the rationals. Prescribe Frobenius at the base to be the identity. It fixes √2 and √3 and gives v₂(p−1)≥b+2; requiring equality would needlessly halve the set. Over F prescribe three independent Kummer actions:

1. Negate the positive fourth root γ=U^(1/4), so η=γ²=√3+√2 is a nonsquare while U=η² is a square.
2. Fix the ℓ-th root of U but move the ℓ-th root of R=(7−2√6)/5.
3. Move the q-th root of U for every prime q|Q.

At such primes the unit order o has v₂(o)≥b+1, because U is a square but not a fourth power. Also q^(v_q(Q))|o for each q|Q: p≡1 mod Q and U is not a q-th power. Hence M divides o/2. The reflection is excluded because R and −R are not ℓ-th powers, whereas every U-power is. An identical raw square read can therefore only differ by the common sign, the shift o/2, which changes no digit modulo M. This reads the whole requested exponent projection regardless of how few raw offsets the particular rung permits.

## Why these root actions are independent

The new quadratic extension F(γ)/F is nontrivial. If γ lay in any abelian field, the real subfield Q(γ) would be Galois over Q. It contains Q(√2,√3), since γ²=√2+√3 and the reciprocal is √3−√2. The automorphism negating both square roots changes γ² to a negative real number, so it cannot extend to that real Galois field. This contradicts normality. The base Frobenius fixes η, so the nontrivial quadratic action is exactly γ↦−γ.

For any odd prime r in the Kummer list, U is not an r-th power in an abelian extension of Q, by the real nonnormal radical argument in the first relay theorem. At primes over 5, the valuation of R in F is ±e_5 with e_5 dividing 4·5^(v_5(Q)−1) if 5|Q, and 1 otherwise. In either case it is prime to ℓ, while U has valuation zero, so U and R remain independent in F×/(F×)^ℓ. Thus the odd factors over F have degrees ℓ² and the distinct odd primes q|Q, coprime to one another and to the degree-2 factor for γ. Each group can supply its prescribed action independently.

The full compositum is Galois over Q: conjugation of the real quadratic field inverts U and R, the necessary roots of unity are present, and all fourth-root conjugates are present (including iγ and γ^(-1)). The desired Frobenius conditions are conjugacy-invariant. One can see this directly at the level of fixed-root tests: the base automorphism fixes all the fourth, ℓ-th, and q-th roots **of unity**, and fixes η,U,R, so fixing or moving their specified roots is unchanged under conjugation. [Chebotarev](https://live.ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec28.pdf#page=6) supplies a positive-density set of rational primes, excluding the usual finite bad set.

In the particular construction the density is
`
       1 / [ 2^(b+2) · ℓ² · Q · δ ],
       δ = 2 if 3 does not divide Q, and 1 otherwise.
`
To count, the base degree is 2^(b+1)(ℓ−1)φ(D). The extension above it has degree 2ℓ² rad(Q). There are (ℓ−1)Π_(q|Q)(q−1) desired lifts of the specified base automorphism. Dividing yields the displayed density.

## A uniform cubic optimization

[Euler's cubic relay](https://github.com/eliottcassidy2000/math/blob/ecfeefc198419adab69e5d6f9b276be5b4db40d2/research/collatz-pell-cubic-chebotarev-relay-density.md) improves the auxiliary seventh-power condition when 3 is not a target. The same optimization works even when it is a target, by separating the first and second cubic layers. Write Q=3^a Q_0 with 3∤Q_0.

* If a=0, use base conductor 2^(b+2)·3·Q_0. Let U be a cube and R a noncube; the two cube-root actions are independent as above (the valuations at 5 are nonzero mod 3). The density is 1/(2^(b+2)·9Q), recovering Euler's 1/(72Q) at b=1.
* If a≥1, use base conductor 2^(b+2)·3^(a+1)·Q_0. It contains the ninth roots of unity. On U^(1/9) choose multiplication by ζ_9^3 or ζ_9^6, so U is a cube but not a ninth power. On R^(1/3) choose a nontrivial action. The cyclic degree-nine extension for U exists because U is not a cube in the abelian base. It is unramified above 5, so R, whose valuation there is prime to 3, is still not a cube after that extension. The two actions can therefore be chosen independently. The order of U now has 3-adic depth at least a, as required, while the reflection is still excluded. Keeping the same fourth-root condition and the other prime conditions gives density 1/(2^(b+1)·27Q): there are four favorable cubic lifts out of the degree-27 extension, and the base contains the extra factor of 3.

Thus the branch and arbitrary finite dyadic and odd prime-power digits can be read from one seed residue even with the cubic fold guard. These densities describe the displayed sufficient sets, not the density of every possible reader.

## Example and exact unrestricted budget

For M=16·37643 and ℓ=7, the prime **53071209409** meets the conditions. It is 65 mod 128, is 1 mod 21·37643, and the Pell unit order is 3790800672, with half-period 1895400336 divisible by M. In coefficient-pair arithmetic the seventh-power check on U is (1,0), the corresponding check on R is (51934747567,28232787088), the 37643-th power check on U is (17766080307,6525510755), and U^((p−1)/4)=(−1,0). Trial division proves primality at this size. The example is not a least-prime assertion.

Since every chosen prime independently supplies the full requested target, 2t+s+1 distinct raw reads correct t wrong whole replies and s flagged erasures with no supplied dyadic bits or branch. The two-state alternating-transcript lower bound applies even adaptively, whenever the target has at least two possible values. This is the unrestricted optimum rather than a claim to match any small-prime ceiling. It reads the same actual square-join seed and does not prove Collatz descent.
