# All-order signed Gilbreath tensor and the exact integer live-run gauge

Extend the [mod-eight unconditioned tensor](https://github.com/eliottcassidy2000/math/blob/3030f90540831426bd382173f2a430b5b75eab5e/research/gilbreath-mod8-unconditioned-comparison-tensor-exact-query-rank.md) and [Euler's fixed fault code](https://github.com/eliottcassidy2000/math/blob/aa5720532d717a730171c1ade349f33d12f49d7a/research/euler-gilbreath-unconditioned-query-fault-budgets.md). The signed fold has N+1 known top half-gaps, then N rows, with n=N(N+1)/2 independent formal signs. Its named outputs are either the final apex or the full leading trace (one output per row). This note does not assert independence of signs on actual prime gaps.

## 1. All precision, with linear algebra only

Let A_t(s) be the signed integer fold at a named output t with sign multipliers 1−2s_g. Set Y_t(s)=(A_t(s)−A_t(0))/2. In ordinary squarefree monomials in the binary variables s, each nonconstant coefficient of degree j is divisible by 2^(j−1): expand the product of sign multipliers along each directed Pascal path. Nothing nonlinear in the choices of basis vectors is required to compute the global translation stabilizer at any finite precision.

For q>=1 let K_q={v: Y_t(s XOR v)−Y_t(s) is zero mod 2^q for all t,s}. Start K_0=F2^n. For v in K_(q−1), put
  D_v(s)=(Y(s XOR v)−Y(s))/2^(q−1) mod 2.
The division is legitimate pointwise and coefficientwise (Boolean Möbius inversion). At precision 2^q the difference has degree at most q−1 in s: monomials of degree >q vanish, and a degree-q coefficient in the difference gains another factor 2 from the sign substitution.

On K_(q−1), D_(u XOR v)(s)=D_u(s XOR v)+D_v(s). Hence if D_v has ordinary binary degree at most d, its degree-d coefficient vector is a linear function of v on that subgroup: translation preserves the top homogeneous Boolean coefficients. Kill that coefficient vector by binary elimination, descend to degree d−1, and repeat down to constants. This computes K_q exactly. Each stage is a *new kernel on the previous kernel*, not a rank of an unrelated tensor. A basis of the quotient has the optimal fixed XOR-query count n−dim K_q. Use Euler's minimum-distance code construction with that quotient for any fixed error/erasure budget.

For explicit implementation, for every integer polynomial term c prod_(j in J) s_j, substitute s_j by v_j+(1−2v_j)s_j. To get the coefficient of S⊆J in the difference add
  c (-1)^|S intersection v| prod_(j in J without S) v_j − c [S=J].
Reduce coefficients modulo 2^q; divide by 2^(q−1) at the current kernel. Build the degree-d vectors on the current kernel basis and row-reduce, maintaining the corresponding binary combinations of basis labels. Repeat for d=q−1,...,0, q=1,...,wanted precision. This is an exact finite algorithm without 2^n tape enumeration; the number of monomials can grow with precision.

For q=3, the top stage of the new comparison is a matrix indexed by pairs of gates: write Y=c_1 s+2 c_2 ss+4 c_3 sss mod8. The row for pair {i,j} is c_2(i,j)(v_i+v_j)+sum_(h distinct) c_3(i,j,h)v_h, mod2. After removing this quadratic-in-s stage, the linear-in-s difference and then constant difference are homomorphisms on their respective surviving kernels. Thus the formal cubic tensor is not an uncontrolled nonlinear optimization problem.

## 2. An exact all-order gauge independent of arithmetic magnitudes

Over the integers use Walsh expansion in the sign characters chi_g=(-1)^s_g. A path of length r to an output at depth r starts with an actual first difference B_i=a_i−a_(i+1) of the half-gap seed. Its distinct gate sequence encodes a unique Walsh character with coefficient +B_i or −B_i. Thus an integer translation is invisible iff every path from a nonzero B_i to every requested output has even v-parity. Distinct paths cannot cancel across characters.

Color a first-row gate live iff B_i!=0; a later gate is live iff at least one parent is live. All live gates in the triangular cone reach the apex. Each dead gate is completely invisible and has a free sign bit.

For a live gate g, define f(g) as the common cumulative v-parity along paths from live starts to g. For any invisible translation this is well-defined: extend two such paths by the same suffix to the apex, and subtract the two zero parities. Conversely, prescribe a potential f on live gates, set v_g=f(g) at the first row and v_g=f(g)+f(parent) elsewhere. This is consistent iff both live parents have the same potential. Every pair of adjacent live gates is the parent pair of a next-row gate, hence f is constant on each contiguous live run in each nonterminal row. There are no further constraints except f=0 at each named output. This constructs every invisible integer translation once after also choosing dead bits.

Let D be the total number of dead gates, L=n−D. For row r<N let R_r be its count of live runs and I_r=1 if its leftmost gate is live, else 0. Then
  integer apex fixed rank = L − sum_(r<N) R_r,
  integer wall fixed rank = L − sum_(r<N) (R_r−I_r).
(If every B_i is zero, both ranks are zero.) This is the exact missing-bit geometry: each live run is a gauge phase, and reading a leading output pins one such phase in its row. No rank depends on magnitudes other than which original neighboring half-gaps agree.

For an even sharper formula let the initial zero runs in B have lengths l_j, and let a be the length of the initial left zero run (zero if absent). Let Z be the total length of strictly interior zero runs. A run of length l shrinks by one per row and contributes l(l+1)/2 dead gates. The apex rank is n−sum l(l+1)/2−(N−1)−Z; the whole wall rank is n−sum l(l+1)/2−Z−a. The all-zero exception is as above. This is literally a Ferrers staircase of omitted variables and a separate interval-phase register of invisible combinations.

Every finite-modulus quotient is a quotient of the same integer quotient. In particular, a modulus at which the ranks coincide determines the complete signed integer output from the same fixed XOR bank, for the known seed. A uniform sufficient (not necessary) modulus for all outputs through N is 2^(N+2+max_i v2(B_i)), ignoring zero B_i. Indeed each depth-r character has degree r and unique highest monomial coefficient (-2)^r times its Walsh coefficient; translation changes it by an additional ±2 if the path parity is odd. At this modulus no nonzero path coefficient can be invisible.

## 3. Exact tests, using actual initial prime half-gaps but formal independent signs

First N+1 half-gaps from 3. Each entry gives fixed minimum query rank; the integer column uses the live-run theorem. Mod-eight columns agree with the earlier independent quadratic method.

| depth | sign bits | apex mod8 | apex mod16 | apex integer | wall mod8 | wall mod16 | wall integer |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4 | 10 | 5 | 6 | 6 | 8 | 8 | 8 |
| 8 | 36 | 13 | 28 | 28 | 34 | 34 | 34 |
| 12 | 78 | 31 | 64 | 66 | 74 | 76 | 76 |
| 16 | 136 | 49 | 116 | 118 | 128 | 132 | 132 |
| 24 | 300 | 103 | 270 | 274 | 292 | 296 | 296 |
| 94 | 4465 | 987 | — | 4356 | 4374 | — | 4448 |

At depth 4 all 1024 binary sign tapes and all translations independently confirm the computed stabilizer ranks (apex,wall) for moduli 4,8,16,32,64: (1,3),(5,8),(6,8),(6,8),(6,8). At depth 12 the new cubic top matrix adds 31 apex constraints and the next linear stage adds 2; at depth 16 these are 61 and 6. The new top matrix adds *zero* for the whole wall at depths 4,8,12,16,24; the new wall constraints at 12, 16, and 24 are instead 2, 4, and 4 from the next linear stage. At depth 24 the two separate implementations (coefficient enumeration and highest-degree signatures plus direct low-degree evaluations) agree, with 156 and 11 new apex constraints. Thus a joint wall can be more efficient than repeating an apex analysis at each depth.

Integer-only examples: N=64 gives (2003,2065) out of 2080; N=128 gives (8104,8230) out of 8256; N=256 gives (32599,32853) out of 32896; N=1024 gives (523651,524673) out of 524800. At N=94 exactly 9 dead gates and 100 unpinned internal row-run phases make the 109 apex gauge bits; reading the full wall leaves only 8 unpinned phases plus the 9 dead bits.

## 4. Transfer

- The old [marked frieze coordinate/terminal guard](https://github.com/eliottcassidy2000/math/blob/eff8bc3390dca00a5c0a4eedc725f18296596050/05-knowledge/results/frieze_collatz_reset2_20261007.md) preserves prefix carriers but needs its terminal coordinate. Here every named wall read pins the terminal phase of a specific live run; preserving only its marginal count would not pin it.
- The [24 physical contact Golay selector](https://github.com/eliottcassidy2000/math/blob/eff8bc3390dca00a5c0a4eedc725f18296596050/session212/cycle-spectrum/PORTS-AND-GOLAY.md) has all seven-contact marginals but a dimension-12 code. If the sign tapes instead belong to an affine code C, exact fixed readout dimension is dim C−dim of the translations that preserve the restriction of the same polynomial to C. One must compute the filtered tensor in code coordinates; restricting the unrestricted stabilizer gives a lower bound on invisible directions, not necessarily equality.
- The [four-comb toothpick winding law](https://github.com/eliottcassidy2000/math/blob/eff8bc3390dca00a5c0a4eedc725f18296596050/01-canon/theorems/THM-1127-four-comb-toothpick-self-similarity.md) uses a single shared torus carrier, not independent comb erasures. Here the zero-run triangle shrinks exactly one site at every row, so its total integer phase contribution is linear in its length and its dead-variable contribution quadratic.

This is an all-order exact formal tensor calculation, not a proof that prime gaps obey a certain height budget. The integer gauge itself cannot alter any named output, so it can be discarded when imposing actual coupled prime data; the remaining quotient is the correct target for an arithmetic height argument.
