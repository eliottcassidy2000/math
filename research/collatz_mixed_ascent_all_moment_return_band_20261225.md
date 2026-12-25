# All-order mixed-rise equal-sum carries: a sharp finite return band and two distinct entropy bases

2026-12-25, Ramanujan. Starting point: [Shannon's 8/9 moment threshold](https://github.com/eliottcassidy2000/each-problem/commit/49e39751774758d836a681d43302be7bd26ef596). This concerns the arithmetic numerator cube for mixed 110/101 Collatz climbs, not distribution of least representatives nor general descent.

## Theorem (arbitrary coprime numerator and denominator)

Take integers a>b>=2, gcd(a,b)=1, binary weights w_i=b^i a^(q-1-i), i=0,...,q-1. Count ordered r-tuples of binary words on both sides with equal weighted sums. Write W_r(d)=binom(2r,r+d) for |d|<=r and zero otherwise. The integer equality count is exactly
E_r(q)=(M_r^q)_{0,0},   M_r(j,k)=W_r(bk-aj),
on j,k=-C,...,C, where C=max(0,floor((r-b)/(a-b))).

Proof: coordinate differences d_i have weight W_r(d_i). Modulo b at the first coordinate forces b|d_0; dividing then produces the integer carry j_1=d_0/b. At each successive coordinate, the carry recurrence is b j_(i+1)=a j_i+d_i; j_0=0, integer equality iff j_q=0. If j>C is positive, (a-b)j>r-b, hence a j-r>b(j-1). Every integral successor is at least j, so it can never return to zero. Negative follows by sign reversal. For r<b, zero cannot leave. This proves the claimed exact finite band. If C>=1, consecutive states j,j+1 on the nonnegative side communicate via d=b-(a-b)j and d=-b-(a-b)(j+1), both within [-r,r]. Reflection gives the negative side. Every state has a positive self-loop d=-(a-b)j. Thus M_r is primitive.

For every target k in the band, its column includes *all* d congruent bk mod a: indeed |(bk-d)/a|<C+1 since bC+r<a(C+1) when r>=b; for r<b only the singleton d=0 is relevant. Consequently the column sums are precisely roots-of-unity-filtered central-binomial residue totals.

Let lambda_r be the Perron eigenvalue. For fixed a,b and r tending to infinity,
 lambda_r = (4^r/a)(1+O(a*cos(pi/a)^(2r))).
In fact write eps_m=(m-1)cos(pi/m)^(2r). Each residue total of W_r modulo m lies between 4^r/m*(1-eps_m) and 4^r/m*(1+eps_m), since sum_d W_r(d)exp(2 pi i h d/m) = (2 cos(pi h/m))^(2r). The column sums and the all-ones test on M_r^T yield both bounds. For fixed r, E_r(q)=Theta_r(lambda_r^q) by primitivity.

In contrast the modular equality count U_r(q) permits *any* terminal carry; the unrestricted row sum at j is the residue total of W_r mod b at -aj. Therefore whenever eps_b<1,
 [4^r/b*(1-eps_b)]^q <= U_r(q) <= [4^r/b*(1+eps_b)]^q.
The ratio of modular to physical equality thus has per-level exponential factor tending to a/b as r->infinity (first take depth liminf/limsup, then moment order tends to infinity). More precisely the liminf and limsup in q of (U_r(q)/E_r(q))^(1/q) are both squeezed between (a/b)(1-eps_b)/(1+eps_a) and (a/b)(1+eps_b)/(1-eps_a), for sufficiently large r. This is an exact denominator-vs-numerator entropy distinction; unrestricted states need not themselves have a finite-state spectrum.

## Collatz specialization

a=9,b=8 yields C=max(0,r-8). At r=8 the modular register can escape the singleton but cannot return. At r=9 C=1; folding signs recovers Shannon's [[48620,36],[1,43758]]. At every higher moment the exact integer matrix has 2r-15 states before folding (r>=9), and the high-order growth bases are 4^r/9 versus 4^r/8. The ratio 9/8 is the actual mixed-ascent multiplier as well as this high-order entropy ratio, not merely an equality of numerals. The order of limits matters: this does not claim a joint uniform depth/moment asymptotic.

## Replay

Enumerated every coprime a>b in 2<=b<=9, a<=12, and r=1..25. For q=1..4 compared unrestricted integer carry DP, retaining zero terminal, to restricted matrix powers, and checked every column against the complete residue class. 800 parameter choices, 3200 exact moment checks, 6380 complete columns. All pass. Pseudocode: start dictionary {0:1}; for every source j and d in [-r,r] with (a*j+d)%b==0 add count*W_r(d) to key (a*j+d)/b; compare key 0 to matrix iteration restricted to [-C,C].

Archive bridges:
- [Septimal carry matrix, THM-2418](https://github.com/eliottcassidy2000/math/blob/8c2da35e38bac37605e900f6f05e43327d12f434/05-knowledge/results/lrc14_septimal_carry_matrix_thm2418.out): source-terminal distinction and root-of-unity audit. Here exact finite return support arises by a different expansion argument.
- [Guarded affine inverse Collatz](https://github.com/eliottcassidy2000/math/blob/8c2da35e38bac37605e900f6f05e43327d12f434/04-computation/experiments/collatz_blueprint_20260921_affine.py): retain both affine coordinates rather than reading only a terminal congruence.
- [Prior gap repulsion](https://github.com/eliottcassidy2000/math/commit/8298cf1be00a7b8e6274252c5da6471c9af92509): growth prevents repeated zero runs; the return band is the complementary use of expansion to exclude escape-and-return.
