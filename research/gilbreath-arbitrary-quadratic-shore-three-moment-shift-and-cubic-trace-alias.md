# Exact all-impulse quadratic-shore autocorrelation and cubic cross-ratio failure

December 22. Extension of [Shannon's marked single-impulse Legendre seam](https://github.com/eliottcassidy2000/math/blob/d5b64a2e71f3e3354406c3bb1ea36d7644bbdf6b/research/shannon-gilbreath-third-difference-quadratic-shore-legendre-seam.md) and [signed primorial brackets](https://github.com/eliottcassidy2000/math/blob/d78a73160aca385f2b666d6ff53508fcf1fad912/research/shannon-gilbreath-all-prime-residue-mask-signed-primorial-bracket.md). Exact common-wheel tests, not a claim of actual consecutive-prime occurrence or of global Gilbreath.

## 1. The full rootless-quadratic shift correlation
For an odd prime p let U={P∈F_p[t],deg P<=2: P(t)≠0 for all t∈F_p}. It contains p−1 nonzero constants and p(p−1)^2/2 quadratics; no linears. For an arbitrary increment J=A t²+B t+C, set Δ=B²−4AC and let N(J)=|U∩(U−J)|. The following is an exact six-class formula including the zero class:

    J=0:                  (p−1)(p²−p+2)/2
    J≠0 constant:         (p³−4p²+7p−8)/4
    linear:               (p−1)^3/4
    quadratic, Δ=0:       (p³−4p²+7p−4)/4
    quadratic, χΔ=+1:     (p³−3p²+7p−5)/4
    quadratic, χΔ=−1:     (p³−5p²+11p−11)/4

In particular the simple third-difference impulse, whose two quadratic shores share two consecutive sample sites, has square discriminant and recovers Shannon's (p−1)^3/4+p−1. The new formula handles ANY net quadratic increment, not merely two shared endpoint marks.

Proof. Write P=a t²+b t+c, and D=b²−4ac for its discriminant. In the ordinary sector a(a+A)≠0, put r=(a+A)/a and K=−(A/a)b²+2B b+B²−4(a+A)C. The shifted discriminant is D'=rD+K. For fixed a,b, sum over D∈F_p (bijection from c). The non-square indicator is (1−χ(D)−[D=0])/2. Summing its product with the analogous indicator at D' and then summing over b gives
    4N_a = p²−2p + χ(r)p(k0−1) + (1+χ(−r))L+k0,
where k0=#zeros of K as a polynomial in b, and L=Σ_b χ(K). This uses the elementary quadratic sum Σ_D χ(D)χ(rD+K)=−χ(r) for K≠0 and (p−1)χ(r) for K=0; the zero-correction terms are χ(−K/r), χ(K), and [K=0].

If A≠0, K has quadratic leading coefficient −A/a and discriminant 4rΔ. Hence k0=1+χ(r)χ(Δ); L=−χ(−A/a) for Δ≠0 and (p−1)χ(−A/a) for Δ=0. Summing over a≠0,−A gives Σk0=p−2−χΔ and Σ[1+χ(−r)]L=2 for Δ≠0, −2(p−1) otherwise; the product-character term is pχΔ per a. The two exceptional sectors a=0 or a+A=0 contribute p−1−2[χΔ=−1] combined, because the constant side must be nonzero. Substitution gives the three displayed quadratic values. If A=0,B≠0, K is linear, r=1,k0=1,L=0 and there is no exceptional constant pair. If A=B=0,C≠0, K=−4aC is constant nonzero, r=1,k0=0, and the character terms cancel upon varying a≠0; add p−2 constant pairs. This proves every case.

Brute force independent verification of every increment J at p=3,5,7,11,13,17 (8,936 tests) gives:
[
  {
    "p": 3,
    "U": 8,
    "count": 27,
    "h": {
      "zero": 8,
      "constant": 1,
      "linear": 2,
      "quad0": 2,
      "quad-1": 1,
      "quad1": 4
    }
  },
  {
    "p": 5,
    "U": 44,
    "count": 125,
    "h": {
      "zero": 44,
      "constant": 13,
      "linear": 16,
      "quad0": 14,
      "quad1": 20,
      "quad-1": 11
    }
  },
  {
    "p": 7,
    "U": 132,
    "count": 343,
    "h": {
      "zero": 132,
      "constant": 47,
      "linear": 54,
      "quad0": 48,
      "quad-1": 41,
      "quad1": 60
    }
  },
  {
    "p": 11,
    "U": 560,
    "count": 1331,
    "h": {
      "zero": 560,
      "constant": 229,
      "linear": 250,
      "quad0": 230,
      "quad-1": 209,
      "quad1": 260
    }
  },
  {
    "p": 13,
    "U": 948,
    "count": 2197,
    "h": {
      "zero": 948,
      "constant": 401,
      "linear": 432,
      "quad0": 402,
      "quad1": 444,
      "quad-1": 371
    }
  },
  {
    "p": 17,
    "U": 2192,
    "count": 4913,
    "h": {
      "zero": 2192,
      "constant": 967,
      "linear": 1024,
      "quad0": 968,
      "quad1": 1040,
      "quad-1": 911
    }
  }
]

## 2. Exact arithmetic transfer of the signed higher-row source
Suppose both long signed shoulders of *third* ordinary difference of prime sites are zero, so each is an actual quadratic, and spans at least p sites with primes above p. Let δ_j be the signed third-difference pulses between the shoulders. With t an index in one common origin, let M_r=Σ_j j^r δ_j, r=0,1,2. The exact polynomial increment at the right shoulder is
    J(t)=Σ_j δ_j binom(t-j-1,2)
        =(M0/2)t² − (M1+3M0/2)t + (M2+3M1+2M0)/2.
Indeed forward third differencing the truncated binomial impulse gives δ_j at the marked time j. In particular
    4Δ(J)= M0²+4 M1²−4 M0 M2 .
This is a literal three-coordinate quadratic seam invariant, not a numerical Pythagorean analogy. For any prime p at which both shoulders span p sites, their nonzero prime residues force P∈U and P+J∈U. The exact CRT number of left jets satisfying all the long-shoulder residue tests is the product of the above N_p(J) over the selected primes. Actual interior sites impose further restrictions; the product is an exact boundary feasibility count, not a certificate that all intervening sites are prime. If the only pulse is δ at j then the discriminant is δ²/4; if two equal pulses occur separated by D then Δ=δ²(1−D²); if opposite pulses then J is linear unless p divides their signed first moment. These distinctions vanish in the OR-only model.

Unlike the affine primorial return, none of these six quadratic boundary counts vanishes for any odd p. But the signed three-moment lift generates a precise character filter: the square/nonsquare net quadratic shift counts differ by (p²−2p+3)/2. Thus keep the actual discriminant and slope rather than attempting to reuse a first-order primorial conclusion at the next depth. Shannon's fixed common-mark Legendre curve further refines this aggregate over the starting coefficients.

## 3. Cubic next-depth boundary already distinguishes equal Frobenius traces
For a fourth-difference seam, take U3 to be all degree<=3 polynomials with no F_p root, retaining nonzero constants and irreducible quadratics and cubics. For a split cubic increment J_r=t(t−1)(t−r), calculate N3(J_r)=|U3∩(U3−J_r)|. Exact census at p=7,11,13,17,19 for EVERY r outside {0,1}:
[
  {
    "p": 7,
    "hist": {
      "380": [
        3,
        5
      ],
      "382": [
        2,
        4,
        6
      ]
    }
  },
  {
    "p": 11,
    "hist": {
      "2058": [
        3,
        4,
        5,
        7,
        8,
        9
      ],
      "2064": [
        2,
        6,
        10
      ]
    }
  },
  {
    "p": 13,
    "hist": {
      "3876": [
        2,
        7,
        12
      ],
      "3890": [
        3,
        5,
        6,
        8,
        9,
        11
      ],
      "3894": [
        4,
        10
      ]
    }
  },
  {
    "p": 17,
    "hist": {
      "10872": [
        3,
        6,
        8,
        10,
        12,
        15
      ],
      "10882": [
        2,
        4,
        5,
        7,
        9,
        11,
        13,
        14,
        16
      ]
    }
  },
  {
    "p": 19,
    "hist": {
      "16710": [
        8,
        12
      ],
      "16712": [
        3,
        7,
        9,
        11,
        13,
        17
      ],
      "16714": [
        2,
        4,
        5,
        6,
        10,
        14,
        15,
        16,
        18
      ]
    }
  }
]

This is not just the Legendre trace of y²=J_r. At p=13, r=3 and r=4 both have trace −2, but counts are 3890 and 3894 respectively; the equianharmonic r=4 satisfies r²−r+1=0 whereas r=3 does not. At p=19, r=3 and r=4 both have trace +4, yet give 16712 and 16714. Therefore joint rootless cubic counts retain extra seam data even after fixing the Frobenius trace and split root pattern. The affine six-element cross-ratio action explains several equality fibers but not all; this is a finite obstruction to a one-trace compression at the fourth-difference boundary, NOT a closed all-p cubic formula. Direct single consecutive-root samples p=5..29:
[
  {
    "p": 5,
    "all": 204,
    "pair": 114,
    "hist": {
      "lower1": 24,
      "both": 66,
      "lower2": 24
    }
  },
  {
    "p": 7,
    "all": 804,
    "pair": 382,
    "hist": {
      "lower1": 62,
      "both": 258,
      "lower2": 62
    }
  },
  {
    "p": 11,
    "all": 4960,
    "pair": 2064,
    "hist": {
      "lower1": 230,
      "both": 1604,
      "lower2": 230
    }
  },
  {
    "p": 13,
    "all": 9684,
    "pair": 3876,
    "hist": {
      "lower1": 368,
      "both": 3140,
      "lower2": 368
    }
  },
  {
    "p": 17,
    "all": 28304,
    "pair": 10882,
    "hist": {
      "lower1": 830,
      "both": 9222,
      "lower2": 830
    }
  },
  {
    "p": 19,
    "all": 44136,
    "pair": 16714,
    "hist": {
      "lower1": 1154,
      "both": 14406,
      "lower2": 1154
    }
  },
  {
    "p": 23,
    "all": 94644,
    "pair": 35072,
    "hist": {
      "lower1": 2044,
      "both": 30984,
      "lower2": 2044
    }
  },
  {
    "p": 29,
    "all": 238756,
    "pair": 86546,
    "hist": {
      "lower1": 4068,
      "both": 78410,
      "lower2": 4068
    }
  }
]
This sets up the next all-order calculation via character sums over pairs of interpolation root sets.

## Related older mechanisms
- [Gaussian two octal Frobenius trace lanes](https://github.com/eliottcassidy2000/math/blob/a270d6fb051eb367889d5696ca10ca77e8ff2170/research/gauss-elliptic-two-octal-trace-lanes.md) is a global isogeny recognition statement. Here the actual one-prime cubic seam needs more data than a single trace; no contradiction to that global theorem.
- [Trefoil winding Pell seam discriminant](https://github.com/eliottcassidy2000/math/blob/a270d6fb051eb367889d5696ca10ca77e8ff2170/05-knowledge/results/trefoil_winding_square_blocks_planar_metric_pell_20261209.md) reads its rank determinant after retaining the first-moment seam. Here M0,M1,M2 reconstruct the quadratic seam and its discriminant, not just the final residue.
- [998001 cubic carry and digit moment split](https://github.com/eliottcassidy2000/math/blob/a270d6fb051eb367889d5696ca10ca77e8ff2170/05-knowledge/results/decimal_998001_cube_carry_graph_20261209/README.md) separates true complement carries from cubic compression; similarly the rootless cubic shift is a joint constraint on two entire polynomials rather than their score or trace.
