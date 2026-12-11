# Eight four-vertex tilings as a chart of right-rim gates

11 December 2026. This is an alternate use of Eliott's eight fixed-Hamilton-path T4 tilings, complementary to the physical four-vertex Rule 30 gate. It labels *rules*, not the eight input states of one rule.

Fix a directed Hamiltonian path on four labeled vertices. The three remaining arc signs encode the truth table entries g(0,1), g(1,0), g(1,1), with g(0,0)=0. Use the quiescent elementary local rule l XOR g(c,r). On the moving right rim this induces, with zero bits at negative indices,

    s_i(t+1)=s_i(t) XOR g(s_(i−1)(t),s_(i−2)(t)).

Let v_m be the first bit whose value differs between the singleton seed and time 2^m (infinity if there is no difference). This gives the exact classification of the eight labeled charts:

| g(x,y) | Singleton clock |
|---|---|
| 0 | fixed, v_m=infinity |
| x | Pascal, v_m=2^m |
| y | spaced Pascal, v_m=2^(m+1) |
| x XOR y | v_m=2^m |
| x AND y | fixed, v_m=infinity |
| x AND NOT y | two-cycle 1↔3; v_0=1 then infinity |
| y AND NOT x | spaced Pascal, v_m=2^(m+1) |
| x OR y | non-Pascal physical Rule 30, v_0=1,v_1=3, finite at every m |

The linear cases follow by Frobenius: (I+aL+bL²)^(2^m)=I+aL^(2^m)+bL^(2^(m+1)). The AND rule leaves an isolated one alone. For x AND NOT y direct evaluation gives 1→3→1. For y AND NOT x the odd sites stay zero, then every even site follows the spaced Pascal update. The OR rule creates a new highest one exactly two positions beyond the old maximum at every tick, proving finite v_m; its first two pivots are literal checks and already separate it from the Pascal cases. No density, speed asymptotic or center-column statement follows.

## Shared nonlinear structural rule

All four nonlinear truth tables have g(x,y)=a x+b y+xy in F_2. For a seed with finite pivot k at horizon P=2^m, the difference on site k is constantly one and all lower differences are zero along the paired trajectories. The difference derivative at k+1 is therefore a+s_(k−1), instead of 1+s_(k−1) for OR. The constant vanishes when summing over even P. The same forced skipped site and [Pascal echo derivation](https://github.com/eliottcassidy2000/math/blob/e0baa8d18b8bb8c4a6d19c4ab5ae6f6b963b19e6/05-knowledge/results/euclid_rule30_right_rim_consecutive_pivot_obstruction_20261211.md) extend whenever the necessary pivots exist: during the descents, each weighted sum of a constant vanishes by the same period condition. Thus the nonlinear term, not the particular choice of linear terms, supplies the echo obstruction. It is the **singleton realization** of the tilt that distinguishes the four nonlinear gates here.

The labels use one fixed Hamiltonian path; this is not a claim that the eight labeled choices form eight distinct unmarked isomorphism classes. It also does not identify the smaller n+2 tower with the two-wing instantaneous encoding.

## Two nonlinear charts have exact dyadic powers for every seed

For a dyadic time n=2^m, the two off-diagonal nonlinear gates (x AND NOT y and y AND NOT x) have respectively the following exact updates, valid for any bi-infinite starting row:

    s_i(n) XOR s_i(0) = (1+s_(i−2n)(0)) · product_(j=1..n) s_(i−2j+1)(0),
    s_i(n) XOR s_i(0) = s_(i−2n)(0) · product_(j=1..n) (1+s_(i−2j+1)(0)).

Here 1+ is bit complement. To prove the first formula, call its operator G_n for a fixed n. At site i put u=s_(i−2n), v=s_(i−4n), and let A and B be the products of the first and second groups of n odd-spaced predecessors, respectively. Under G_n, u becomes u+B(1+v). Every increment to a factor of A contains u, and its terminal complemented bit is the corresponding factor of B. Thus if u=0 all factors of A stay unchanged; if u=1 and B(1+v)=1 they also stay unchanged (their complemented bits vanish). In the remaining case u stays one, so neither increment at i matters. Summing the two increments in each case gives A B(1+v), proving G_n²=G_(2n). The second formula is the global bit complement conjugate on bi-infinite rows. Both identities restrict to finite words with zeros outside support because the local gates themselves are quiescent.

**Finite-word consequences.** For x AND NOT y let L be the longest run of ones at stride two starting at a site whose immediate predecessor is zero. The exact period is the least power of two greater than L. Indeed its increment is identically zero at dyadic time n iff n>L, and an actual return at some dyadic time forces the minimal period to divide it. For y AND NOT x choose j* as the first occupied site with no higher occupied site of the other parity. Such a site exists (take the top one). Once 2n−1 reaches the diameter of the finite support, the first pivot is exactly j*+2n. In either formula the least eligible starting address is nondecreasing as n doubles, so neither chart exhibits adjacent breakthroughs at late depths on *any* finite seed. This strengthens the singleton table without assuming any analogous explicit formula for AND or OR.

Literal replay on seeds 1 through 300 for each dyadic time 1,2,4,8,16 matched both product formulas.

## Random finite seeds: guarded-run extreme-value law

Let the finite seed consist of N independent Bernoulli(p) bits, 0<p<1 fixed. For x AND NOT y let L_N be the guarded stride-two run length in the previous section. Along sequences of integer thresholds m with N p^m→lambda∈(0,infinity),

    Pr(L_N<m) → exp[−lambda (1−p)/(1+p)].

Thus at the exact period threshold 2^k, Pr(period ≤2^k) has that limit when N p^(2^k)→lambda. The extra guard changes the rate from the usual (1−p) multiplier to (1−p)/(1+p). In fair seeds the rate at N=2^m is 1/3, and the period transition occurs on doubly exponential seed lengths N≈2^(2^k).

Proof. Count maximal runs of ones along the two parity rails that contain a valid length-m guarded start. An interior maximal run of length m+j begins with probability (1−p)^2 p^(m+j). Its j+1 possible starts have independent opposite-parity guards, so at least one guard is zero with probability 1−p^(j+1). Summing over j gives (1−p)/(1+p) · p^m per site. Boundary positions contribute o(1); for example discard O(log N) positions and truncate all counted run lengths at m+4 log_(1/p) log N, an event that changes the result with probability o(1) by a union bound.

For each fixed factorial moment order, tuples whose windows are pairwise farther than the truncation range have independent indicators and give the Poisson moments. Close tuples number O_k(N^(k−1) log N). If the starts are compatible, their mandatory m ones use disjoint coordinates: on one rail a second maximal start cannot occur in its predecessor's mandatory run, and opposite rails are disjoint. Therefore every close tuple has joint probability at most p^(mk), and the total contribution is o(1). This proves the Poisson count and its zero probability, without asserting that all eligible starts are independent (they cluster in a maximal run).

For a finite numerical control only, 3,000 fair seeds at each of N=1024,4096,16384 gave respective observed probabilities .7183, .7330, .7180 of L_N<log₂ N, against exp(−1/3)=.7165. The argument, rather than these samples, proves the limit. The result is for the off-diagonal gate, not the OR gate or arbitrary Rule 30 periods.
