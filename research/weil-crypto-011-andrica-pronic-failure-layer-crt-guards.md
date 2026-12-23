# Andrica failure norm layers: exact pronic seams and finite guard obstruction

Session 115/223, [pinned 000011 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000011-bitcoin-upgrade/README.md). Read the overview only; no cryptocurrency design, exploitation or security analysis. Independent integer geometry and CRT argument for Eliott's Andrica, Sierpiński and square/pronic themes.

Let p<q be consecutive odd primes, g=q-p=2a+2 with a>=0. Andrica is equivalent to (g-1)²<4p, i.e. p>a(a+1). A failure therefore has the unique form
 
 p=a(a+1)-c, q=(a+1)(a+2)-c,
 c positive odd,
 (g-1)²-4p=4c+1.
 
Thus the first possible norm defect at odd primes is 5, associated to c=1 (same negative offset under consecutive pronics). The next apparent layer c=3 is impossible for p,q>3 because one endpoint is divisible by3. In fact among positive odd c the locally admissible shifts are exactly c=1 or5 mod6; norm lattice 4c+1 is consequently 5 or21 mod24. This is a precise residue-level square/pronic seam, not a proof of failure or of a prime's existence.

## Complete local endpoint law
Put F(a)=a(a+1)-c and G(a)=(a+1)(a+2)-c. For any odd prime ell, the number of forbidden residues a where at least one endpoint vanishes mod ell is
 
 3 if ell divides c,
 2(1+chi_ell(1+4c)) otherwise.
 
Indeed G-F=2(a+1), so a common root must be -1 with c=0 mod ell. If ell divides c the root sets are {0,-1},{-1,-2}; otherwise disjoint, each with 1+chi(D) roots by the quadratic discriminant. At ell=2 odd c makes both odd. At ell=3 the entire residue set is forbidden iff c=0 mod3. At ell>=5 at most four residues forbidden. Hence every admissible shift has simultaneous endpoint avoidance for any finite panel of primes by CRT. For c=1 the discriminant 5 is the first exceptional double-root prime; c=5 instead has shared root at ell=5 and discriminant21, linking two distinct neighboring configurations.

## Finite named guards cannot close ANY admissible layer
Stronger than endpoint-only CRT: fix an admissible positive odd c, any finite panel P of primes, any finite set of positive even offsets j at the left end F(a)+j and right end G(a)-j, and any finite integer offsets u around the central square (a+1)²-c+u. Then there exist arbitrarily large a in a single arithmetic progression such that:
- both endpoints avoid every prime in P and every new guard prime;
- all the finitely many requested interior values are composite.

Proof. For each requested interior polynomial H(a) choose a fresh prime ell dividing H(a0) for some integer a0. Nonconstant integer polynomials have infinitely many prime divisors of their nonzero values (Schur's elementary argument: if the finite set S accounted for all, take A=H(a0)!=0 and M=product S, then H(a0+A M t)/A is integer congruent 1 mod each prime in S, and of arbitrarily large magnitude, contradiction). Avoid also the endpoint-resultant exceptions described below, so that at the chosen root both endpoints are nonzero mod ell. This is possible because the obstruction primes are a finite set.

- H=F+j: a common root with F requires ell|j; at a common root with G, 2(a+1)=j, and multiplying F+j by4 at a=j/2-1 gives j(j+2)-4c. Nonzero because j=2s would require c=s(s+1), which is even.
- H=G-j: common with G requires ell|j; common with F forces a=j/2-1, where 4F=j(j-2)-4c nonzero by the same parity argument.
- H=(a+1)²-c+u: differences with F,G force a=-u-1 or a=u-1 respectively; the value of the corresponding endpoint is u(u+1)-c or u(u+1)-c, never zero over the integers for odd c.
Exclude ell=2 and prime divisors of these nonzero resultants. All new moduli are distinct and outside P.

Choose an allowed endpoint residue for each prime in P by the local law, and the specific root a0 mod ell for each guard. CRT yields one progression. Along sufficiently large positive a, the guard value exceeds its divisor and lies strictly between F,G; all are composite. Endpoints are not claimed prime, and the unmarked interior is not claimed composite. This proves a finite-window information obstruction: no finite list of such positional prime-sieve checks alone can eliminate a locally admissible fixed defect layer. The actual consecutive-prime condition is the missing global ingredient.

Exact replay: 1224 local residue counts (odd c<=101, odd primes ell<=97). Also explicit CRT witnesses for c=1,5,7,11, panel primes <=13, left/right offsets2 and4, five central offsets -2..2:
[
  {
    "c": 1,
    "A": "5877845270947650",
    "M": "757887406446280110",
    "cert": [
      [
        "L+2",
        19,
        7
      ],
      [
        "L+4",
        23,
        4
      ],
      [
        "R-2",
        17,
        3
      ],
      [
        "R-4",
        37,
        5
      ],
      [
        "C-2",
        47,
        11
      ],
      [
        "C-1",
        31,
        7
      ],
      [
        "C0",
        29,
        0
      ],
      [
        "C1",
        41,
        40
      ],
      [
        "C2",
        53,
        22
      ]
    ]
  },
  {
    "c": 5,
    "A": "468621028035456296",
    "M": "614889782588491410",
    "cert": [
      [
        "L+2",
        17,
        4
      ],
      [
        "L+4",
        19,
        4
      ],
      [
        "R-2",
        23,
        4
      ],
      [
        "R-4",
        37,
        17
      ],
      [
        "C-2",
        29,
        5
      ],
      [
        "C-1",
        43,
        6
      ],
      [
        "C0",
        31,
        5
      ],
      [
        "C1",
        41,
        1
      ],
      [
        "C2",
        47,
        11
      ]
    ]
  },
  {
    "c": 7,
    "A": "142858282348411344",
    "M": "614889782588491410",
    "cert": [
      [
        "L+2",
        17,
        7
      ],
      [
        "L+4",
        23,
        8
      ],
      [
        "R-2",
        37,
        17
      ],
      [
        "R-4",
        19,
        4
      ],
      [
        "C-2",
        29,
        2
      ],
      [
        "C-1",
        31,
        14
      ],
      [
        "C0",
        47,
        16
      ],
      [
        "C1",
        43,
        6
      ],
      [
        "C2",
        41,
        12
      ]
    ]
  },
  {
    "c": 11,
    "A": "82454545997680220",
    "M": "614889782588491410",
    "cert": [
      [
        "L+2",
        37,
        18
      ],
      [
        "L+4",
        23,
        5
      ],
      [
        "R-2",
        17,
        4
      ],
      [
        "R-4",
        19,
        7
      ],
      [
        "C-2",
        29,
        9
      ],
      [
        "C-1",
        47,
        22
      ],
      [
        "C0",
        43,
        20
      ],
      [
        "C1",
        31,
        13
      ],
      [
        "C2",
        41,
        2
      ]
    ]
  }
]
These are residues, not examples of genuine consecutive primes.

## Archive roots
- [polygon square-pronic second-order law](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-crypto040-polygon-square-pronic-second-order-law.md): the defect from a square/pronic rung is an exact arithmetic correction, here c.
- [Sierpiński distinct signed guards](https://github.com/eliottcassidy2000/math/blob/main/research/sierpinski-78557-172-signed-guards.md): selecting fresh prime divisors pays each named guard while keeping unrelated slots available; the present proof uses Schur and nonzero resultants.
- [Gilbreath pair-cycle contact gcd](https://github.com/eliottcassidy2000/math/blob/main/research/euler-gilbreath-pair-cycle-contact-gcd.md): local periodic compatibility can leave one global obstruction; here finite endpoint admissibility and guard composites don't imply adjacency.
- The peer [variance deletion obstruction](https://github.com/eliottcassidy2000/math/commit/8ce01bf9df444c8cb6b23cb321b0c9eb33b0d171) shows a global numerical statistic cannot exclude holes; this is its number-theoretic finite congruence analogue.

No Andrica or prime-pair conjecture is proved. In particular the CRT construction does not produce any real consecutive-prime failure.
