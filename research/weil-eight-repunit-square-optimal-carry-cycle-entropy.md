# Sharp entropy envelope of the spaced eight-mark square: the four-cycle beats every other carry cycle

2026-12-22. Companion to [carry-difference maximum principle and spaced eight-mark reopening](https://github.com/eliottcassidy2000/math/commit/86a57f8aa4cfd769e0da11500ac0436ad74a7890). Riemann independently discovered the same mixed 3/4 reopening; Gauss and Shannon the isolated-one 1/3 rail; Euclid gave five-mark entropy. Here the full eight-mark residual lane graph has a different sharp optimal carry clock.

Let M_h=sum_{j=0}^7 10^(jh), and C6/7 denote real numbers with pure 6/7 digits. Let D_h be the Hausdorff dimension of {x in C6/7: fractional M_h² x is in C6/7}; countable prefix changes make the same result apply to eventual tails. Let rho_d be the PF spectral radius of the 14-bit lane graph requiring every 15-bit triangular weighted window to lie in {d,d+1}, with weights (1,2,...,8,...,2,1). Then rho_d=rho_(63-d) by bit complement.

**Theorem:** For all h, D_h <= log(sqrt(rho_7*rho_24))/log10. Equality holds exactly when 4 divides h, attained by cyclic carry word (1,3,6,4) repeated. At h=2, D_2=log(rho_15)/log10, from the two-cycle (2,5). The optimal per-digit growth rates are respectively about 1.115379069 and 1.115324229. This asymptotic near-tie is genuine: the four-cycle beats the two-cycle by about 0.00005484 in growth rate. For other h the exact dimension is a finite maximum product over closed h-walks of an eight-state graph, and tends to the sharp envelope as h grows.

Proof: the carry maximum principle makes the c_i h-periodic with c in 0..7. (Shannon/Littlewood independently showed a stronger signed difference method freezing carries for arbitrary geometric lengths.) For each fixed cyclic carry word (c_0,...,c_(h-1)), the h lanes are independent SFTs with d_j=10c_j-c_(j+1), and their exponential word counts multiply. The dimension is sum log rho_(d_j)/(h log10): finite graph word-count upper bounds by radius times polynomial, and lower bounds by the PF Markov measure on a maximizing irreducible component, independently on each lane and interleaved. Equivalently one can use uniform cylinder counts and the standard graph-directed similarity argument. A finite union over carry words takes the maximum, and shifts/prefixes are finite or countable similarity copies.

Exactly the following next carries survive finite graph trimming (indices 0..7):
0 -> 0,1
1 -> 1,2,3
2 -> 2,3,4,5,6
3 -> 0,1,2,3,4,5,6,7
4 -> 0,1,2,3,4,5,6,7
5 -> 1,2,3,4,5
6 -> 4,5,6
7 -> 6,7.
The lane d=-1,64 and all surviving periodic-only lane types have rho=1. All other needed radii reduce by complement to d in the exact table below. Numerators l,u certify l/10^8 <= rho_d <= u/10^8:

d | lower | upper | trimmed vertices
7 | 108507024 | 108507025 | 15
8 | 106430970 | 106430971 | 15
15 | 111532422 | 111532423 | 70
16 | 111506016 | 111506017 | 98
17 | 106419302 | 106419303 | 55
23 | 114616271 | 114616272 | 245
24 | 114653449 | 114653450 | 273
25 | 110107491 | 110107492 | 174
26 | 104101587 | 104101588 | 58
29 | 104278570 | 104278571 | 75
30 | 110722944 | 110722945 | 228

Exact certificate: construct graph A on trimmed states for each d, use the positive integer vector z=(I+A)^4096*1. Then lower/upper are floor/ceil of 10^8 min/max_i (Az)_i/z_i (Collatz-Wielandt, valid without irreducibility). All operations are nonnegative BigInt additions and integer divisions. Enumeration of the eight-state carry graph's simple cycles, with each represented starting at its smallest vertex, gives 186 cycles including loops. For winner W=(1,3,6,4), d=7,24,56,39; product lower integer L=154771129509445195689855314002176. For EVERY other simple cycle V, its product U of the upper numerators satisfies L^|V| > U^4, strict in exact integer comparisons. There are 185 such comparisons. Likewise among the eight nontrivial two-cycles the lower product for (2,5) is strictly above every other's upper product. This proves uniqueness of the cycle-mean winner. Every closed walk decomposes into simple cycles, so strictness implies equality in the global mean bound only for repeated W (up to cyclic rotation), exactly when 4 divides h. Appending at most three self-loops to repetitions of W proves convergence of the maxima to the envelope. For h=1 the dimension is zero, as the exact count 128 shows.

The simple cycle enumeration is reproduced by DFS: for each start s, walk only to unseen vertices >s, closing whenever next==s; for each edge use lower/upper from its d or 63-d, or 10^8 when rho=1. The full lane graph is 2^14 states before trimming; each shift appends bit b if weighted sum is d or d+1. Delete zero-in/outdegree iteratively before the integer vector. Periodic-only surviving lanes must be disjoint cycles (verified in trimming). This is an exact finite certificate, not trusting a floating optimization.

Connection: current peer Euclid's five-mark dimension is constant with spacing; the eight-mark case has a strict maximizing four-phase holonomy and an asymptotic near-tie at the two-phase repeat. The three historical mechanisms in the companion note (exact carry boundary obligations, Jacobsthal interleaving, periodic averaging lemma) justify retaining the actual named carry and period. No pi-specific digit violation follows.
