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

## 4. Exact projective second-moment compiler at every polynomial degree
For any finite field F_p and any nonzero increment J of degree<=d, let U_d be the rootless subset of the coefficient space of degree<=d polynomials. It is invariant under multiplication by nonzero scalars. Choose a linear complement W to the span of J. For each Q∈W let S_Q={a∈F_p: Q+aJ∈U_d}, m_Q=|S_Q|, so S_{cQ}=c S_Q for each c≠0. Sum over c for every nonzero projective representative Q:
    Σ_{c≠0} |S_{cQ}∩(S_{cQ}−1)| = Σ_{h≠0}|S_Q∩(S_Q−h)| = m_Q(m_Q−1).
Thus N_d(J) is the sum of m_Q(m_Q−1) over the projective marks, plus p−2 if J itself is rootless (the Q=0 line) and zero otherwise. This is an exact arithmetic-tensor second moment, not an independent completion heuristic. For split J with d distinct roots, take Q the degree<d interpolating polynomial at those roots, and projectivize the nonzero values. The fiber m_Q is p minus the image size of −Q/J on the non-pole affine sites. This reduces cubic computation from p^4 coefficient candidates to (p−1)^2 projective marks, each with p−3 evaluations. The full cubic tests above independently replay in this new basis; extension through p29:
[
  {
    "p": 5,
    "tests": 3,
    "hist": {
      "114": [
        2,
        3,
        4
      ]
    },
    "exampleFibers": {
      "3": 13,
      "4": 3
    }
  },
  {
    "p": 7,
    "tests": 5,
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
    },
    "exampleFibers": {
      "3": 15,
      "4": 16,
      "5": 5
    }
  },
  {
    "p": 11,
    "tests": 9,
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
    },
    "exampleFibers": {
      "3": 7,
      "4": 25,
      "5": 38,
      "6": 26,
      "7": 3,
      "8": 1
    }
  },
  {
    "p": 13,
    "tests": 11,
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
    },
    "exampleFibers": {
      "4": 24,
      "5": 45,
      "6": 42,
      "7": 30,
      "8": 3
    }
  },
  {
    "p": 17,
    "tests": 15,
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
    },
    "exampleFibers": {
      "4": 7,
      "5": 30,
      "6": 58,
      "7": 75,
      "8": 59,
      "9": 26,
      "12": 1
    }
  },
  {
    "p": 19,
    "tests": 17,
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
    },
    "exampleFibers": {
      "4": 5,
      "5": 13,
      "6": 58,
      "7": 81,
      "8": 70,
      "9": 80,
      "10": 16,
      "12": 1
    }
  },
  {
    "p": 23,
    "tests": 21,
    "hist": {
      "35050": [
        4,
        6,
        9,
        15,
        18,
        20
      ],
      "35066": [
        5,
        7,
        10,
        14,
        17,
        19
      ],
      "35072": [
        2,
        3,
        8,
        11,
        12,
        13,
        16,
        21,
        22
      ]
    },
    "exampleFibers": {
      "5": 6,
      "6": 14,
      "7": 78,
      "8": 103,
      "9": 106,
      "10": 96,
      "11": 72,
      "12": 8,
      "16": 1
    }
  },
  {
    "p": 29,
    "tests": 27,
    "hist": {
      "86546": [
        2,
        15,
        28
      ],
      "86568": [
        4,
        8,
        9,
        11,
        12,
        13,
        17,
        18,
        19,
        21,
        22,
        26
      ],
      "86578": [
        3,
        5,
        6,
        7,
        10,
        14,
        16,
        20,
        23,
        24,
        25,
        27
      ]
    },
    "exampleFibers": {
      "7": 12,
      "8": 58,
      "9": 122,
      "10": 136,
      "11": 153,
      "12": 128,
      "13": 154,
      "14": 20,
      "20": 1
    }
  }
]

## 5. Sharp cubic fiber maximum and the unique cyclic mark for large p
Here J=t(t−1)(t−r) has three distinct F_p roots, p>3, and Q degree≤2 with nonzero values at all poles. Let m(Q)=p−#image(Q/J on affine nonpoles). Then the exact maximum is:
- p≡2 mod3: 2(p+1)/3 for all p, attained by an actual cyclic deck quotient.
- p≡1 mod3 and r²−r+1=0 (equianharmonic): (2p+1)/3.
- p≡1 mod3 and r²−r+1≠0: 2(p−1)/3 for p>=13, with p=7 exceptional maximum5.
For p≡2 and p>=23, and p≡1 and p>=31, the maximizing projective mark Q is UNIQUE. Thus at large p the extremal fiber is literally the cyclic symmetry the three pole positions enforce; the cross-ratio controls whether infinity is fixed. In particular this is not merely a polynomial trace proxy.

Proof of existence: the order-3 Möbius transformation τ cycling the three poles is defined over F_p. The invariant rational function R(t)=Σ_{i=0}² 1/(τ^i(t)−0)− its value at ∞ has exactly three simple poles (each has exactly one singular summand). It is Q/J with deg Q<3 and nonzero residues. It is a degree-three cyclic quotient, so each geometric fiber is one orbit. For p≡2 the action on P¹(F_p) has no fixed points; for p≡1 it has two. The removed pole orbit has size3. Removing the ordinary infinity point does not remove a fiber's image unless infinity is fixed. For τ(0)=1,τ(1)=r,τ(r)=0, fixing infinity means it is the affine map (r−1)t+1 with r²−r+1=0. Orbit count gives the stated maxima as attainable.

For optimality, any degree-three rational map has at most three nonpole affine points per image value, so the theoretical cap is p−ceil((p−3)/3). This settles p≡2 and equianharmonic upper bounds. For a non-cyclic degree-three map (separable since p>3), the off-diagonal fiber product curve R(x)=R(y), x≠y, after removing the diagonal, is geometrically irreducible of bidegree (2,2): its geometric monodromy is the transitive subgroup S3 rather than C3, whose point stabilizer interchanges the other two sheets. Its normalization has genus≤1 by the arithmetic-genus formula; at most one singular geometric point can add a rational point. Hasse–Weil therefore bounds the ordered distinct collision pairs by p+2+2sqrt(p). If p=3k+2 and image size is k (the theoretical minimum), there are at least 6k−4=2p−8 ordered collisions; for p>=23 this exceeds the bound. If p=3k+1 and image size≤k+1 (as good as the cyclic chart), there are at least 6k−14=2p−16 ordered collisions when k>=4: distribute p−3 points across fibers of cap3 to minimize Σν(ν−1), using all k+1 fibers and balancing them. For p>=31 this exceeds the bound. Thus every such optimum is cyclic geometrically. The pole fibers are rational, so any deck generator is determined by its permutation of three distinct rational poles and is defined over F_p. The cyclic order-three subgroup is the unique one cycling the poles. Two invariant degree-three functions with exactly that polar divisor are related by an affine transformation of the image coordinate; imposing value 0 at infinity removes the additive freedom, leaving one projective numerator. This proves uniqueness in the claimed range. For p=7,13,19 the finite exact projective enumeration above establishes the maximum claims; p≡2 small cases already attain the universal bound. 
Exact independent checks p7,13,19,31,37:
[
  {
    "p": 7,
    "h": {
      "5:5": [
        {
          "r": 2,
          "equi": false
        },
        {
          "r": 4,
          "equi": false
        },
        {
          "r": 6,
          "equi": false
        }
      ],
      "5:4": [
        {
          "r": 3,
          "equi": true
        },
        {
          "r": 5,
          "equi": true
        }
      ]
    }
  },
  {
    "p": 13,
    "h": {
      "8:3": [
        {
          "r": 2,
          "equi": false
        },
        {
          "r": 3,
          "equi": false
        },
        {
          "r": 5,
          "equi": false
        },
        {
          "r": 6,
          "equi": false
        },
        {
          "r": 7,
          "equi": false
        },
        {
          "r": 8,
          "equi": false
        },
        {
          "r": 9,
          "equi": false
        },
        {
          "r": 11,
          "equi": false
        },
        {
          "r": 12,
          "equi": false
        }
      ],
      "9:1": [
        {
          "r": 4,
          "equi": true
        },
        {
          "r": 10,
          "equi": true
        }
      ]
    }
  },
  {
    "p": 19,
    "h": {
      "12:1": [
        {
          "r": 2,
          "equi": false
        },
        {
          "r": 3,
          "equi": false
        },
        {
          "r": 4,
          "equi": false
        },
        {
          "r": 5,
          "equi": false
        },
        {
          "r": 6,
          "equi": false
        },
        {
          "r": 7,
          "equi": false
        },
        {
          "r": 9,
          "equi": false
        },
        {
          "r": 10,
          "equi": false
        },
        {
          "r": 11,
          "equi": false
        },
        {
          "r": 13,
          "equi": false
        },
        {
          "r": 14,
          "equi": false
        },
        {
          "r": 15,
          "equi": false
        },
        {
          "r": 16,
          "equi": false
        },
        {
          "r": 17,
          "equi": false
        },
        {
          "r": 18,
          "equi": false
        }
      ],
      "13:1": [
        {
          "r": 8,
          "equi": true
        },
        {
          "r": 12,
          "equi": true
        }
      ]
    }
  },
  {
    "p": 31,
    "h": {
      "20:1": [
        {
          "r": 2,
          "equi": false
        },
        {
          "r": 3,
          "equi": false
        },
        {
          "r": 4,
          "equi": false
        },
        {
          "r": 5,
          "equi": false
        },
        {
          "r": 7,
          "equi": false
        },
        {
          "r": 8,
          "equi": false
        },
        {
          "r": 9,
          "equi": false
        },
        {
          "r": 10,
          "equi": false
        },
        {
          "r": 11,
          "equi": false
        },
        {
          "r": 12,
          "equi": false
        },
        {
          "r": 13,
          "equi": false
        },
        {
          "r": 14,
          "equi": false
        },
        {
          "r": 15,
          "equi": false
        },
        {
          "r": 16,
          "equi": false
        },
        {
          "r": 17,
          "equi": false
        },
        {
          "r": 18,
          "equi": false
        },
        {
          "r": 19,
          "equi": false
        },
        {
          "r": 20,
          "equi": false
        },
        {
          "r": 21,
          "equi": false
        },
        {
          "r": 22,
          "equi": false
        },
        {
          "r": 23,
          "equi": false
        },
        {
          "r": 24,
          "equi": false
        },
        {
          "r": 25,
          "equi": false
        },
        {
          "r": 27,
          "equi": false
        },
        {
          "r": 28,
          "equi": false
        },
        {
          "r": 29,
          "equi": false
        },
        {
          "r": 30,
          "equi": false
        }
      ],
      "21:1": [
        {
          "r": 6,
          "equi": true
        },
        {
          "r": 26,
          "equi": true
        }
      ]
    }
  },
  {
    "p": 37,
    "h": {
      "24:1": [
        {
          "r": 2,
          "equi": false
        },
        {
          "r": 3,
          "equi": false
        },
        {
          "r": 4,
          "equi": false
        },
        {
          "r": 5,
          "equi": false
        },
        {
          "r": 6,
          "equi": false
        },
        {
          "r": 7,
          "equi": false
        },
        {
          "r": 8,
          "equi": false
        },
        {
          "r": 9,
          "equi": false
        },
        {
          "r": 10,
          "equi": false
        },
        {
          "r": 12,
          "equi": false
        },
        {
          "r": 13,
          "equi": false
        },
        {
          "r": 14,
          "equi": false
        },
        {
          "r": 15,
          "equi": false
        },
        {
          "r": 16,
          "equi": false
        },
        {
          "r": 17,
          "equi": false
        },
        {
          "r": 18,
          "equi": false
        },
        {
          "r": 19,
          "equi": false
        },
        {
          "r": 20,
          "equi": false
        },
        {
          "r": 21,
          "equi": false
        },
        {
          "r": 22,
          "equi": false
        },
        {
          "r": 23,
          "equi": false
        },
        {
          "r": 24,
          "equi": false
        },
        {
          "r": 25,
          "equi": false
        },
        {
          "r": 26,
          "equi": false
        },
        {
          "r": 28,
          "equi": false
        },
        {
          "r": 29,
          "equi": false
        },
        {
          "r": 30,
          "equi": false
        },
        {
          "r": 31,
          "equi": false
        },
        {
          "r": 32,
          "equi": false
        },
        {
          "r": 33,
          "equi": false
        },
        {
          "r": 34,
          "equi": false
        },
        {
          "r": 35,
          "equi": false
        },
        {
          "r": 36,
          "equi": false
        }
      ],
      "25:1": [
        {
          "r": 11,
          "equi": true
        },
        {
          "r": 27,
          "equi": true
        }
      ]
    }
  }
]
This converts the cubic trace alias into a precise cyclic-only geometric rigidity theorem on the maximizing residue fiber. The proof is about actual rational-function maps and prime residue constraints, not general cubic Gilbreath or a global maximal-shore theorem.

## 6. General near-maximal residue compression forces a Platonic deck group
For a fixed degree d>=3 and prime p>d, let J be squarefree, split with d distinct poles, and let R=Q/J with deg Q<d and Q nonzero at every pole. Write n=p−d and r=#image of R on affine nonpoles. Then there is an exact asymptotic dichotomy:
- If R is not geometrically Galois, necessarily
    r >= n² / [(d−1)p−2+(2sqrt(p)+2)(d−1)²].
  Thus r >= p/(d−1)−O_d(sqrt p).
- If the pole set is a free orbit of a size-d group H<=PGL2(F_p), there is a degree-d quotient R with those exact poles and R(∞)=0. It has r=p/d+O_d(1). Its exact image size is
    r=(p+1+Σ_(h≠1) #Fix_Fp(h))/d − 1 − ε,
  where ε=1 iff infinity is a singleton H-orbit, otherwise zero.

In particular for fixed d and C, whenever
    p > d(d−1)+d²(C+1)+(d−2)+(2sqrt(p)+2)(d−1)²,
any chart with r≤ceil(n/d)+C is necessarily geometric Galois. Since its d poles are simple and rational, all deck maps are defined over F_p: each permutes the rational poles and is determined uniquely by the images of three distinct ones. Its pole register is a genuine free group orbit. This includes all C≤d−1 once p≥16 d⁴.

Proof of the lower bound: the ordered distinct collision pairs among n sites number Σ ν(y)(ν(y)−1) >= n²/r−n. The off-diagonal fiber product R(x)=R(y) has bidegree (d−1,d−1); irreducible geometric components correspond to the orbits of a geometric monodromy point stabilizer on the remaining d−1 sheets. If the map is not Galois, the stabilizer is nontrivial and has an orbit of size≥2 (the action is faithful), so there are at most d−2 such components. A component of bidegree (a,b) has arithmetic genus (a−1)(b−1), and all component genera sum to at most (d−1)². For each defined-over-F_p component, Hasse–Weil for its normalization plus at most arithmetic-genus-many singular points bounds rational points by p+1+(2sqrt(p)+1)g_arith. A component not defined over F_p can have rational points only at intersections with its Frobenius conjugates; total pairwise intersection number is at most (Σ a)(Σ b)=(d−1)². This bounds collision pairs by (d−2)(p+1)+(2sqrt(p)+2)(d−1)². Insert in Cauchy–Schwarz. For the near-maximal criterion use n²/r−n >=(d−1)n−d²(C+1) from 1/(1+x)>=1−x. Conversely for a free pole orbit use the H-invariant function Σ_(h∈H) 1/(h(t)−a) for one marked pole a, with one and only one simple singular term at each pole; subtract its value at infinity. Its degree equals d, so its extension is exactly the quotient by H. Fibers are H-orbits, Burnside gives the formula.

This forces the *tame genus-zero finite-group particularities* from finite information compression. Since p>d the group is tame, and its quotient has genus zero. Stabilizers are cyclic. Riemann–Hurwitz gives Σ_j(1−1/e_j)=2−2/d for the branch stabilizer orders. The two-branch case is cyclic; otherwise three branch orders are (2,2,n), (2,3,3),(2,3,4),(2,3,5), with group sizes 2n,12,24,60. By [Dickson's classification, e.g. Romagny](https://imag.umontpellier.fr/~romagny/articles/potts.pdf) these are dihedral, tetrahedral A4, octahedral S4, icosahedral A5. Thus the exceptional geometric groups arise naturally as the only extreme compression mechanisms in this exact family, and non-Galois charts suffer a linear-in-p loss. It is not a proof that every natural number problem or every finite simple group originates in this family, but it is a precise instance of the requested discrete-to-continuous and 3→5 symmetry dictionary.

### The second moment reads monodromy rank
In the same setting let r_* be the number of geometrically irreducible off-diagonal collision components defined over F_p (Frobenius-fixed suborbits). The same proof, now using both sides of Hasse–Weil and deleting only O_d(1) boundary points, gives exactly
    Σ_y ν(y)(ν(y)−1) = r_* p + O_d(sqrt p),
    Σ_y ν(y)^2 / (p−d) = 1+r_*+O_d(p^{-1/2}).
Thus the size-biased collision second moment reads the arithmetic-visible permutation rank of the monodromy action, not merely its degree. If every geometric suborbit is defined over F_p it reads the full group-theoretic rank (number of point-stabilizer orbits). For a regular deck group r_*=d−1; for two-transitive monodromy there is just one geometric off-diagonal component and the second moment is asymptotically 2, however large d may be. This is a literal reason the maximal compressor forces a regular group and a concrete realization of the user's relational second-moment viewpoint. At finite p the normalization genera and seam intersection points furnish explicit errors, rather than pretending that the second moment determines the entire group.
