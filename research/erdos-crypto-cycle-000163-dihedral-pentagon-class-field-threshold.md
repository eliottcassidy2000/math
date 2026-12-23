# Cycle session 7/223 — 000163: SAT alternation threshold is a solvable dihedral class-field quintic

Start 157, current 163, next 164. [Source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000163-sat-time-space-lower-bound). Read trading, reach, formal limit rule, and full-bound polynomial. This is an arithmetic interpretation of the proven rule ceiling, not an advance in the SAT lower bound.

The old no-hiding ceiling c_0=2cos(π/7) is the spectral radius of the 3×3 folded heptagon-path matrix [[0,1,0],[1,0,1],[0,1,1]], whose characteristic polynomial is x³−x²−2x+1. The new hiding ceiling c*=1.90879… satisfies c²(c−1)³−c(c−1)−1=0. Its minimal polynomial
 f(x)=x⁵−3x⁴+3x³−2x²+x−1
has discriminant **2209=47²** (Sylvester determinant of f,f'). Mod 2 it is irreducible: test x, x+1, x²+x+1, which suffices for degree five. Thus degree jumps from 3 to 5, but this instance is not an S₅ radical wall!

## Exact pentagon resolvent
For roots x_0,…,x_4 of f and an undirected pentagon C, put R(C)=∑_(ij∈C) x_ix_j. Its complementary pentagon has R'=e₂−R=3−R. There are six unordered complementary pentagon pairs. Resolvent
  Z(z)=∏_{pairs} (z−(2R−3)²)
is integral and symmetric in the five roots. Exact coefficient reconstruction (not floating point) gives
 Z(z)=z⁶+2z⁵−585z⁴−3396z³+83039z²−1438686z+1974025.
It has rational root **25**, simple: for example the six residues are distinct mod83. Hence the Galois group preserves a unique unordered pentagon/complement pair, whose two values R are 4 and −1. Its stabilizer in S₅ is the order-20 affine group of the pentagon: rotations and reflections preserve C, multiplication by 2 exchanges C and Cᶜ. Since f's discriminant is square the Galois group lies in A₅, giving intersection **D₅**, of order10. Mod5 factorization (x+2)(x²+2x+3)(x²+3x+4), with distinct irreducible quadratics, supplies an order-two element; irreducibility gives transitivity and hence a factor of 5 in the order. Therefore the group is exactly D₅. The new ceiling is solvable by radicals, although not by a generic quintic formula.

Exact modular certificate: all roots are bounded by 4 (Cauchy); |(2R−3)²|≤26569, all resolvent coefficients have absolute value ≤26570⁶. Product of the splitting primes in the certificate exceeds twice this bound, so signed CRT determines the integer coefficients uniquely. For clarity the pentagon representatives below start at root index zero, up to reversal and complement. Each modular root list can be verified just by evaluating f; each coefficient row is the product of six linear terms.
```json
{
 "coeff": [
  "1974025",
  "-1438686",
  "83039",
  "-3396",
  "-585",
  "2",
  "1"
 ],
 "mod": "33029923221930073770806197769",
 "log": [
  {
   "p": 83,
   "roots": [
    7,
    41,
    55,
    74,
    75
   ],
   "s": [
    81,
    36,
    30,
    65,
    25,
    10
   ],
   "coeff": [
    36,
    36,
    39,
    7,
    79,
    2,
    1
   ]
  },
  {
   "p": 191,
   "roots": [
    21,
    115,
    133,
    150,
    157
   ],
   "s": [
    25,
    103,
    23,
    138,
    5,
    86
   ],
   "coeff": [
    40,
    117,
    145,
    42,
    179,
    2,
    1
   ]
  },
  {
   "p": 197,
   "roots": [
    35,
    43,
    66,
    87,
    166
   ],
   "s": [
    37,
    104,
    39,
    25,
    164,
    23
   ],
   "coeff": [
    85,
    5,
    102,
    150,
    6,
    2,
    1
   ]
  },
  {
   "p": 269,
   "roots": [
    16,
    27,
    43,
    218,
    237
   ],
   "s": [
    182,
    57,
    120,
    176,
    245,
    25
   ],
   "coeff": [
    103,
    195,
    187,
    101,
    222,
    2,
    1
   ]
  },
  {
   "p": 439,
   "roots": [
    137,
    180,
    199,
    401,
    403
   ],
   "s": [
    232,
    25,
    76,
    71,
    372,
    100
   ],
   "coeff": [
    281,
    356,
    68,
    116,
    293,
    2,
    1
   ]
  },
  {
   "p": 487,
   "roots": [
    22,
    320,
    323,
    368,
    431
   ],
   "s": [
    127,
    480,
    328,
    397,
    25,
    102
   ],
   "coeff": [
    214,
    399,
    249,
    13,
    389,
    2,
    1
   ]
  },
  {
   "p": 523,
   "roots": [
    14,
    142,
    264,
    270,
    359
   ],
   "s": [
    420,
    25,
    161,
    122,
    475,
    364
   ],
   "coeff": [
    223,
    87,
    405,
    265,
    461,
    2,
    1
   ]
  },
  {
   "p": 619,
   "roots": [
    130,
    284,
    405,
    436,
    605
   ],
   "s": [
    438,
    357,
    25,
    359,
    37,
    20
   ],
   "coeff": [
    34,
    489,
    93,
    318,
    34,
    2,
    1
   ]
  },
  {
   "p": 761,
   "roots": [
    70,
    401,
    459,
    629,
    727
   ],
   "s": [
    752,
    500,
    25,
    132,
    594,
    278
   ],
   "coeff": [
    752,
    365,
    90,
    409,
    176,
    2,
    1
   ]
  },
  {
   "p": 823,
   "roots": [
    14,
    492,
    622,
    626,
    718
   ],
   "s": [
    651,
    25,
    666,
    460,
    562,
    103
   ],
   "coeff": [
    471,
    741,
    739,
    719,
    238,
    2,
    1
   ]
  },
  {
   "p": 907,
   "roots": [
    126,
    201,
    236,
    511,
    743
   ],
   "s": [
    536,
    386,
    519,
    25,
    456,
    797
   ],
   "coeff": [
    393,
    723,
    502,
    232,
    322,
    2,
    1
   ]
  }
 ],
 "perms": [
  [
   0,
   1,
   3,
   2,
   4
  ],
  [
   0,
   1,
   4,
   2,
   3
  ],
  [
   0,
   2,
   3,
   1,
   4
  ],
  [
   0,
   2,
   4,
   1,
   3
  ],
  [
   0,
   3,
   1,
   2,
   4
  ],
  [
   0,
   3,
   2,
   1,
   4
  ]
 ]
}
```

## Explicit field isomorphism and prime splitting
The [LMFDB normalized field 5.1.2209.1](https://www.lmfdb.org/NumberField/5.1.2209.1) is the smallest-discriminant dihedral quintic. Its generator a obeys g(a)=a⁵−2a⁴+2a³−a²+1=0. The exact maps are
 c=1+a²−a,   a=1−c+2c²−c³.
Polynomial reduction verifies f(1+a²−a)≡0 mod g, g(1−c+2c²−c³)≡0 mod f, and the inverse identities. The discriminant identity means the maps preserve integral power-basis orders. The Galois closure is the Hilbert class field of Q(√−47): f has a unique real root (for x≤0 the expression is negative, on [0,1] −x(x−1)≤1/4, and for x>1 Descartes applied to d=x−1 gives a unique positive root). Complex conjugation is thus a reflection. Only prime 47 can ramify; the quadratic subfield must be Q(√−47). Inertia at 47 is tame cyclic and cannot be order5 since the discriminant exponent 2 would then be 4 in the quintic (5-cycle). Hence the cyclic quintic extension of the quadratic subfield is unramified. Reduced primitive quadratic forms of disc −47 are (1,1,12),(2,±1,6),(3,±1,4); class number5 proves it is the entire Hilbert class field. This also matches the LMFDB closure and the class-field construction in [Schertz's class-field paper](https://msp.org/pjm/1993/157-2/pjm-v157-n2-p05-p.pdf).

Consequently for primes not 47 the exact three splitting regimes have Chebotarev densities 1/10 (five linear factors, principal class), 2/5 (irreducible quintic, nonprincipal split), 1/2 (linear and two irreducible quadratics, inert). A prime's location in these regimes is structurally dictated by the 5-class-group action, not a numerical coincidence.

## Historical joins
- [July Bonferroni quintic wall](https://github.com/eliottcassidy2000/math/commit/fe3c470462410da8027f37a712d7308a6bdae137): its S₅ polynomial really is an obstruction to radicals. The alternation-trading 3→5 jump is a contrasting solvable family, so degree alone is not the obstruction.
- [July heptagon/pentagon LRC dihedral dictionary](https://github.com/eliottcassidy2000/math/commit/66ef67461d4085e7785039a87ccb9af3c0bd5ce1): the old threshold is folded heptagon adjacency; its successor has an actual Galois-invariant complementary pentagon seam captured by the resolvent.
- [June class-number Chebotarev/exponent analysis](https://github.com/eliottcassidy2000/math/commit/7b04d6e746bf80ebdada7b95f54e95be4af32caf): the 1/(2h) principal-form density now occurs in an unrelated proof-complexity threshold field, exactly 1/10.

Weil's latest golden-pentagon frontier keeps a named five-cycle energy. This proof likewise keeps the named sum on both complementary cycles rather than assuming all quintic root pairs are interchangeable. The arithmetic identifies the exact field of an existing constant; it supplies neither a new SAT trade rule nor a resolution of a conjecture.
