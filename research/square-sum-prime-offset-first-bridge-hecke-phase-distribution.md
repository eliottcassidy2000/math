# The first marked bridge at prime offsets: a two-slope distribution

The [all-offset split/sign rule](https://github.com/eliottcassidy2000/math/commit/9b8dac1d25b3bdc08cacf481f8cf4c4e0cb8d20e), [unit ray count](https://github.com/eliottcassidy2000/math/commit/f76893185a15d963b397fdb605988bcf77aecd28) and [fixed-aspect count](https://github.com/eliottcassidy2000/math/commit/11b259f3511a8f108018318f2021fbbe969ef114) leave a different question: how early is the *first* bridge when the offset itself is prime? The four choices on the signed Pell clock are correlated, not four independent samples.

For each admissible prime offset p>13 let g_min(p) be its first positive scale for the same 5-to-18 marked channel. Set

    eta=24+5sqrt(23),   R=log eta,
    A=6+sqrt(23),      d=log(A²/eta)=log(36-7sqrt(23)),
    B(s)=((A exp(s)+13/(A exp(s)))/2-6)/23.

Then for every such prime p,

    0 < g_min(p)/p ≤ B(R/2-d) = 0.4175248269... .

The upper bound is the exact supremum. Averaged over the admissible primes, the limiting CDF at B(s), s≥0, is

    4s/R             for 0≤s≤d,
    2(d+s)/R         for d≤s≤R/2-d,
    1                for s≥R/2-d.

The break is at g/p=B(d)=0.3200156708..., with cumulative proportion about 91.72%. This concerns the first *marked* 5-to-18 bridge, not the earliest bridge to either target.

## Derive the four correlated phases

For p>13 admissible, choose a totally positive generator pi of one ideal over p of norm p. The primitive elements alpha=X+y sqrt(23) of norm 13p² are, up to totally positive units, A pi², A conjugate(pi)², conjugate(A) pi², conjugate(A) conjugate(pi)². In particular if theta=log(pi/conjugate(pi)) mod R, the four possible phases of log(alpha/p)-log A are

    theta, -theta, -d+theta, -d-theta    (mod R).

The positive scale with positive y requires alpha/p>A, since Norm(alpha/p)=13 and X/p=6+23g/p. Above that boundary g/p=B(s) for s=log(alpha/p)-log A, with B strictly increasing. Thus the first positive scale is read from the first positive phase among these four. No phase is exactly zero at p>13, for that would represent g=0,y=p on a primitive ray.

On the phase circle the event that some phase lies in (0,s] is the union of arcs [-s,s] and [d,d+s] and [-d-s,-d]. Endpoints do not affect measure. Direct comparison gives 0<d<R/4 (equivalently 1<36-7sqrt(23)<eta^(1/4)). For s≤d the three pieces are disjoint in their interiors and have total length 4s. For d≤s≤R/2-d they join into a single arc of length 2(d+s). At s=R/2-d they fill the circle. The covering alone proves the universal bound.

## Why uniform phase is valid here

For each nonzero integer k, exp(2 pi i k log|pi/conjugate(pi)| / R) is a well-defined unitary Hecke character on ideals: changing the generator by a unit adds a multiple of 2R to the log ratio. Its archimedean exponents have nonzero opposite components, and twisting by the finite norm-character chi_4 does not change them. The [prime ideal theorem for Hecke characters, Lemma 4.5](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/7D104EEB4C57022750BB614A0FBCD73C/S2050508619000088a.pdf/primes-represented-by-incomplete-norm-forms.pdf#page=11) makes the nonzero Fourier averages vanish, also after the indicator (1+chi_4(N ideal))/2. Prime ideals of degree two are negligible and the degree-one ideals of selected norm are precisely the admissible p, up to finitely many exceptions. The event above is unchanged by conjugation, so counting two prime ideals per p is exact for the rational-prime distribution. Weyl's criterion gives the stated CDF and its strictly positive mass arbitrarily close to the upper bound. This is classical fixed-sector equidistribution; no GRH or shrinking-sector estimate is assumed.

The offset p=13 has just two rays because the split prime was already present in the fixed endpoint gap. It is correctly excluded from the four-ray law. The old {2,3,11} bracket and the exceptional scale g=11 mark the *scale* axis, while these phase arcs describe the separate prime-*offset* axis.
