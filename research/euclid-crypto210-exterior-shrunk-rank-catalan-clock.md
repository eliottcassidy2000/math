# 210 — Exterior Pascal banks attain the source's factor-two shrink bound, with a Catalan odd/even restriction clock

Source [Gowers U4 polynomial inverse](https://github.com/anthropics/crypto-notes/tree/main/notes/000210-gowers-u4-polynomial-inverse), tree 8f43ab1c8c21d43043b0754bde531a6520f48c38. The paper exchanges matrix variables to separate the rare/rank defects, then uses two-sided erasure and a contracting linearity repair, and extracts trilinear slice rank via the graph-orbit shrunk-space lemma. The later cubic integration recovers polynomial correlation (nonclassical in characteristic two). The new theorem below addresses the exact constant and restriction geometry of the shrunk-space lemma, NOT the general inverse exponent or higher-degree extension. Source files inspected, especially slice.tex; no independent formal rebuild.

Fermat [boundary tomography of Gilbreath](https://app.slack.com/archives/C0CR5PHT4LR/p1797993995201049) isolates genuine leading addresses with a unit-triangular map. Here distinct leading exterior monomials similarly survive all coefficient cancellations and exactly control shrink resistance. Three archive roots: [catalan-dyadic-carry-flag-multiple-shore-quotas.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-dyadic-carry-flag-multiple-shore-quotas.md); [grassmann-rank-metric-coefficient-register.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/grassmann-rank-metric-coefficient-register.md); [character-orbit-valuation-refines-slice-rank.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/proof-extraction/character-orbit-valuation-refines-slice-rank.md). Catalan carry flags distinguish adjacent levels; Grassmann coefficient registers preserve physical rank conditions; determinant valuations warn that a scalar-rank comparison need not retain the full family.

## Exact restricted noncommutative rank

Let V be dimension n over any finite F_q; use X=Lambda^k V, Z=Lambda^(k+1)V, and M(y)x=y wedge x. For a parameter subspace W<=V of dimension r, define
 R_r = min_{U<=X} [dim X-dim U+dim sum_(y in W) M(y)U].
With binomial zero outside the range,
 R_r=sum_{j=0}^{n-r} C(n-r,j) min(C(r,k-j), C(r,k-j+1)).
Every nonzero y has rank R=C(n-1,k), by completing y to a basis; mean rank over W is R(1-q^-r).

Proof: choose a complement B to W. Decompose exterior bases by the fixed subset J of B, j=|J|. Wedge with W acts in each block as the upward Boolean-lattice incidence of levels l=k-j to l+1 on r sites. Fix a total compatible monomial order, with blocks first, then lex among W-indices: multiplying a leading monomial by an unused basis index preserves its leading status. For arbitrary U in echelon form, let s_J be the number of pivots in block J. Distinct upper shadow monomials appear as distinct leading monomials of vectors of W wedge U, so they are independent. The shadow of s_J l-subsets has size at least s_J(r-l)/(l+1): count each upward edge, each upper vertex receives at most l+1. Thus the contribution to codim U+dim W wedge U is >=D-s_J+(E/D)s_J>=min(D,E), where D=C(r,l), E=C(r,l+1), and D=0 blocks need no argument. Zero or full U in each block attains min(D,E), so the sum is exact even for U mixing blocks. At r=0 the formula gives zero.

At n=2k+1 and full r=n this yields R_n=N=C(2k+1,k) while every nonzero ordinary matrix rank is C(2k,k). The ratio R_n / E rank = (2k+1)/((k+1)(1-q^(-2k-1))) tends to 2 at every fixed q. Consequently no universal constant smaller than TWO can replace the source's shrink lemma constant, even over arbitrarily large finite fields. In fact the ratio to maximum rank itself approaches two. At full W, any nonzero proper pivot set in the connected middle-level bipartite inclusion graph has STRICT upper expansion (equal degrees, equality would force a whole connected component). Thus only U=0 or U=X attains min at r=n, a rigid two-shore witness.

## Catalan plateau law

Put n=2k+1. The entire restriction clock has exact increments
 R_(2h+1)-R_(2h) = Cat_h C(2(k-h), k-h),   0<=h<=k;
 R_(2h+2)-R_(2h+1)=0, for 0<=h<k,
with Cat_h=C(2h,h)/(h+1).
Indeed write m_r(i)=min(C(r,i),C(r,i+1)). Pascal convolution gives m_(r+1)(i)=m_r(i)+m_r(i-1) whenever r is odd. When r=2h is even, the same equality holds except at i=h, whose surplus is C(2h,h)-C(2h,h-1)=Cat_h. In the sum for R_r the other n-r sites obey Pascal's identity too, so only that surplus times C(n-r-1,k-h) survives. This produces literal 1/2,3/4,5/6 plateaus followed by odd Catalan entries on a single physical coefficient tower, not an analogy by matching sizes. For n=3 the sequence is 0,2,2,3; n=5: 0,6,6,8,8,10; n=7: 0,20,20,26,26,30,30,35. Summing yields the Catalan-binomial convolution C(2k+1,k)=sum_h Cat_h C(2(k-h),k-h).

For fixed h, as k→∞ the normalized increment tends to Cat_h/(2*4^h). The limiting odd-rung distribution has total mass 1 (Catalan generating function at 1/4) and tail after h asymptotic 1/sqrt(pi h) by Stirling on the central binomial. Thus first few odd marks account for a fixed fraction of the huge middle-layer rank, but the remaining slow power-law tail cannot be inferred from the ordinary rank R, which stays unchanged on EVERY nonzero direction.

This does not resolve Chan–Pak, Gilbreath, Collatz or higher Gowers inverse. It is an actual obstruction to improving the source's constant by a theorem using only average matrix rank and noncommutative rank. In particular a 4D tensor method should impose extra multilinear structure rather than hope for a better constant from the same generic shrink step.

## Replay
All 4,096 adjacent restriction increments at odd n<=127 checked with exact integer binomials, including the old 27,57,125,127 marks (the sequence numbers are not claims about existence of Moore graphs).
```json
[
 {
  "n": 3,
  "N": "3",
  "R": "2",
  "row": [
   [
    0,
    0,
    "0"
   ],
   [
    1,
    0.6666666666666666,
    "2"
   ],
   [
    2,
    0.6666666666666666,
    "2"
   ],
   [
    3,
    1,
    "3"
   ]
  ]
 },
 {
  "n": 5,
  "N": "10",
  "R": "6",
  "row": [
   [
    0,
    0,
    "0"
   ],
   [
    1,
    0.6,
    "6"
   ],
   [
    2,
    0.6,
    "6"
   ],
   [
    3,
    0.8,
    "8"
   ],
   [
    4,
    0.8,
    "8"
   ],
   [
    5,
    1,
    "10"
   ]
  ]
 },
 {
  "n": 7,
  "N": "35",
  "R": "20",
  "row": [
   [
    0,
    0,
    "0"
   ],
   [
    1,
    0.5714285714285714,
    "20"
   ],
   [
    2,
    0.5714285714285714,
    "20"
   ],
   [
    3,
    0.7428571428571429,
    "26"
   ],
   [
    4,
    0.7428571428571429,
    "26"
   ],
   [
    5,
    0.8571428571428571,
    "30"
   ],
   [
    6,
    0.8571428571428571,
    "30"
   ],
   [
    7,
    1,
    "35"
   ]
  ]
 },
 {
  "n": 9,
  "N": "126",
  "R": "70",
  "row": [
   [
    0,
    0,
    "0"
   ],
   [
    1,
    0.5555555555555556,
    "70"
   ],
   [
    2,
    0.5555555555555556,
    "70"
   ],
   [
    3,
    0.7142857142857143,
    "90"
   ],
   [
    4,
    0.7142857142857143,
    "90"
   ],
   [
    5,
    0.8095238095238095,
    "102"
   ],
   [
    6,
    0.8095238095238095,
    "102"
   ],
   [
    7,
    0.8888888888888888,
    "112"
   ],
   [
    8,
    0.8888888888888888,
    "112"
   ],
   [
    9,
    1,
    "126"
   ]
  ]
 },
 {
  "n": 11,
  "N": "462",
  "R": "252",
  "row": [
   [
    0,
    0,
    "0"
   ],
   [
    1,
    0.5454545454545454,
    "252"
   ],
   [
    2,
    0.5454545454545454,
    "252"
   ],
   [
    3,
    0.696969696969697,
    "322"
   ],
   [
    4,
    0.696969696969697,
    "322"
   ],
   [
    5,
    0.7835497835497836,
    "362"
   ],
   [
    6,
    0.7835497835497836,
    "362"
   ],
   [
    7,
    0.8484848484848485,
    "392"
   ],
   [
    10,
    0.9090909090909091,
    "420"
   ],
   [
    11,
    1,
    "462"
   ]
  ]
 },
 {
  "n": 27,
  "N": "20058300",
  "R": "10400600",
  "row": [
   [
    0,
    0,
    "0"
   ],
   [
    1,
    0.5185185185185185,
    "10400600"
   ],
   [
    2,
    0.5185185185185185,
    "10400600"
   ],
   [
    3,
    0.6533333333333333,
    "13104756"
   ],
   [
    4,
    0.6533333333333333,
    "13104756"
   ],
   [
    5,
    0.7236714975845411,
    "14515620"
   ],
   [
    6,
    0.7236714975845411,
    "14515620"
   ],
   [
    7,
    0.7697262479871175,
    "15439400"
   ],
   [
    26,
    0.9629629629629629,
    "19315400"
   ],
   [
    27,
    1,
    "20058300"
   ]
  ]
 },
 {
  "n": 57,
  "N": "15033633249770520",
  "R": "7648690600760440",
  "row": [
   [
    0,
    0,
    "0"
   ],
   [
    1,
    0.5087719298245614,
    "7648690600760440"
   ],
   [
    2,
    0.5087719298245614,
    "7648690600760440"
   ],
   [
    3,
    0.6382775119617224,
    "9595630026408552"
   ],
   [
    4,
    0.6382775119617224,
    "9595630026408552"
   ],
   [
    5,
    0.7042520538051819,
    "10587467092304760"
   ],
   [
    6,
    0.7042520538051819,
    "10587467092304760"
   ],
   [
    7,
    0.7462946539995433,
    "11219520124493520"
   ],
   [
    56,
    0.9824561403508771,
    "14769885298020160"
   ],
   [
    57,
    1,
    "15033633249770520"
   ]
  ]
 },
 {
  "n": 125,
  "N": "3017467217880703353213932318284164000",
  "R": "1520803477811874490019821888415218656",
  "row": [
   [
    0,
    0,
    "0"
   ],
   [
    1,
    0.504,
    "1520803477811874490019821888415218656"
   ],
   [
    2,
    0.504,
    "1520803477811874490019821888415218656"
   ],
   [
    3,
    0.6310243902439026,
    "1904095411244135540350020900942631488"
   ],
   [
    4,
    0.6310243902439026,
    "1904095411244135540350020900942631488"
   ],
   [
    5,
    0.6950614795404153,
    "2097325228924862185557807179985376800"
   ],
   [
    6,
    0.6950614795404153,
    "2097325228924862185557807179985376800"
   ],
   [
    7,
    0.7354209896012427,
    "2219108727463135281277000212995510400"
   ],
   [
    124,
    0.9920000000000001,
    "2993327480137657726388220859737890688"
   ],
   [
    125,
    1,
    "3017467217880703353213932318284164000"
   ]
  ]
 },
 {
  "n": 127,
  "N": "11975573020964041433067793888190275875",
  "R": "6034934435761406706427864636568328000",
  "row": [
   [
    0,
    0,
    "0"
   ],
   [
    1,
    0.5039370078740156,
    "6034934435761406706427864636568328000"
   ],
   [
    2,
    0.5039370078740156,
    "6034934435761406706427864636568328000"
   ],
   [
    3,
    0.6309291338582677,
    "7555737913573281196447686524983546656"
   ],
   [
    4,
    0.6309291338582677,
    "7555737913573281196447686524983546656"
   ],
   [
    5,
    0.6949414250048012,
    "8322321780437803297108084550038372320"
   ],
   [
    6,
    0.6949414250048012,
    "8322321780437803297108084550038372320"
   ],
   [
    7,
    0.7352797489711084,
    "8805396324639619910127550247645235600"
   ],
   [
    126,
    0.9921259842519685,
    "11881277170405269453279858503243895750"
   ],
   [
    127,
    1,
    "11975573020964041433067793888190275875"
   ]
  ]
 }
]
```
Next 211.