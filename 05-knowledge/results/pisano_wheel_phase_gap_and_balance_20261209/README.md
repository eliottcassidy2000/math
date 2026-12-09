# The Pisano phase left out of the prime wheel

**Proved:** exact short-gap sign windows for independently thinned 30- and 210-wheels, a sharp golden-ratio cutoff, a reflection-symmetric Pisano-phase bias of vanishing relative size that flips one edge despite equal ending marginals, and a period-resolved no-go theorem for the \(F=U+S\) divisor balance. **Finite-exact:** actual primes through two million, all stated small Pisano periods, and the defects at 342 and 820. No limiting prime-current theorem or general Collatz descent is asserted.

Inputs: the [uniform wheel currents and signed Collatz mirror](../prime_ending_collatz_wheel_currents_20261209/README.md), [prime flow with the long-gap residual](../prime_flow_tetrahedron_magic_fruit_20261209/README.md), [decimal 210 wheel](../decimal_prime_quartet_aliquot_circuit_20261209), [18/20 balanced completions](../twin_sandwich_18_dyadic_and_42_common_return_20261209.md), [the exact \(F=U+S\) tags](../aliquot_20_41_42_equivariant_comparison_and_rank_budget_20261209.md), [return-filtered divisors](../ramanujan_pell_divisor_frontier_20261207/README.md), and [prime-power Pisano coverage](../euler_gcd_prime_wheel_collatz_descent_20261205/README.md). Standard background: [Wall on Fibonacci periods](https://doi.org/10.1080/00029890.1960.11989541) and [Lemke Oliver–Soundararajan on consecutive primes](https://arxiv.org/abs/1603.03720).

## 1. The golden ratio comes from a physical gap cutoff

Let \(t\in(0,1)\) be independent candidate retention and \(u=1-t\). In the repeated wheel of reduced residues, a potential directed pair with \(e\) intervening wheel candidates contributes \(t^2u^e\) to the expected current per period. Here we impose a **physical distance cutoff** in the original integers, not a cutoff in the number of candidates. If the gap is \(10j+4\) it can contribute \(3\to7\); its counterpart \(10j+6\) contributes \(7\to3\). For the 30-wheel the counts at gaps \(4,6,14,16,24,26\), recording one monomial per eligible start, are
\[
             1,\quad -2u,\quad u^2,\quad -u^4,\quad 2u^5,\quad -u^6 .
\]
This follows by listing the eight reduced residues \(1,7,11,13,17,19,23,29\); each additional 30 of physical gap adds eight intervening candidates and multiplies the entry by \(u^8\).

Thus the signs of the **cumulative** \(3\to7\) current through the first six physical gaps are \(+,-,+,-,+,+\) for \(0<t<\varphi^{-2}\), where \(\varphi=(1+\sqrt5)/2\). The interesting checkpoint is 16:
\[
       1-2u+u^2-u^4=(1-u-u^2)(1-u+u^2).
\]
The first factor vanishes at \(u=\varphi^{-1}\). This is exactly the golden/Fibonacci recursion threshold, but it governs this specified retention calculation, **not** the asymptotic of consecutive primes. Through gap 14 the polynomial is \((1-u)^2\); through 26 it is \((1-u)^2(1-u^4)>0\). Through 24 it is larger still. Consequently the first complete 30-block repairs the sign even though the \(4,6\) pair by itself has the opposite sign for \(t<1/2\).

At the 210-wheel the six summands are
\[
 5,\quad -(2+8u),\quad 2u+4u^2,\quad -(4u^3+u^4),
 \quad 2u^3+4u^4+4u^5,\quad -(u^4+2u^5+2u^6).
\]
The same cumulative signs hold for all \(0<t\le2/5\). Indeed the sums through 6 and 14 are \(3-8u\) and \(3-6u+4u^2\); through 16 the polynomial is strictly decreasing in \(u\) and is already negative at \(u=3/5\). Through 26 the degree-six polynomial has positive Bernstein coefficients \(3,2,19/15,7/10,1/3,2/3,1\); through 24 it is larger. The 420-wheel doubles each of the six polynomials because squaring an already present wheel prime repeats the unmarked ordered residue pattern. The value \(4/10\) here is a sufficient interval, not claimed to be the best threshold.

**Actual primes through two million** give cumulative currents \(4874,-2498,756,-712,1397,631\) at those cutoffs, matching the alternating sign pattern. In particular, 14 first repairs the negative current after the \(4,6\) pair, 16 breaks it again, and **24 is the first cutoff after which positivity persists** all the way through this observed gap list. The full current is 747. Taking only gaps up to 8 is not a proof of the arrow; it gets its sign wrong. The comparison provides a genuinely matching pattern in the finite sample, not a claim that the independent model predicts the actual counts or proves an arrow for every larger prime cutoff.

For a numerical baseline rather than just a sign test, set \(t=148929/457143\), the observed prime fraction among 210-wheel candidates through two million (omit the four wheel primes from the calibration). This is one fitted **marginal** parameter, not a fit to any transition. The exact finite-model expected current at a gap \(d\) is calculated by summing \(t^2u^e(\lfloor(X-r-d)/210\rfloor+1)\) over each allowed starting residue \(r\) and its signed target. It gives, at the above six cutoffs, approximately
\[
 (5054,-2420,781,-667,1352,671),
\]
against the actual \((4874,-2498,756,-712,1397,631)\). Updating the distribution of the last retained ending across the whole finite candidate word gives about 676.6 for the full **unclosed** expected current, versus 747 observed; closing can change the model current by at most one. This is a useful baseline at this cutoff, not a stochastic error bound for primes. A small phase change as in the next section defeats the qualitative conclusion despite the same marginals.

## 2. A hidden Fibonacci phase can overturn the uniform-wheel theorem

Index the eight candidates in a 30 period starting at 1. Record the Fibonacci state \((F_j,F_{j+1})\bmod3\) at candidate rank \(j\); its exact period is 8. Select one retention probability \(p\) for phases \(j=0,1,6,7\), and another \(q\) for \(j=2,3,4,5\); coin tosses are still independent. Each group of four phases sees **exactly one of each** ending \(1,3,7,9\). Also reflection \(j\mapsto7-j\) preserves the groups. Thus the four marginal expected ending counts per period all equal \(p+q\), and the mirror-odd mode is exactly zero. These are not models with a skewed marginal prime-density table.

Put \(v=1-p,w=1-q\). The expected full \(3\to7\) current per period has positive denominator \(1-v^4w^4\) and numerator
\[
 X(p,q)=q^2+p^2v^2+2pqv^3w^2-2pqw-p^2w^4-q^2v^4w^2.
\]
For each of the two starts with ending 3 there are two possible target positions in a forward period with ending 7, and vice versa. Multiply their retention probabilities by the intervening omission probabilities; every additional full missed lap contributes \(v^4w^4\). This is an exact formula, not a Taylor model. At \(p=q=t\) it is the usual positive numerator \(t^4(1-(1-t)^4)\).

The cubic and quartic parts of \(X\) at zero are
\[
        -2(p-q)(p+q)^2,\qquad (p^2-q^2)(p^2+6pq+q^2).
\]
Take \(p=t+\kappa t^3,\ q=t-\kappa t^3\) for any fixed real \(\kappa\) and sufficiently small \(t>0\). Then
\[
 X=(4-16\kappa)t^5+(-6+32\kappa)t^6+O_\kappa(t^7).
\]
The other mirror-even coordinate, \(J_{17}=J_{39}\), has numerator \(4t^3+O_\kappa(t^4)>0\). This follows by the same eight-site sum (or exact cubic counting in the replay). Hence \(\kappa>1/4\) flips **only** the diagonal \(3\leftrightarrow7\) for all small enough \(t\); \(\kappa<1/4\) keeps it. The local critical line has \(p-t=t^3/4+t^4/8+O(t^5)\) by the implicit function theorem on \(X/t^5\). The candidate-phase perturbation has relative size \(O(t^2)\), tends to zero, and retains all four ending marginals and the mirror. Both full-support tournaments still have five Hamiltonian paths by conservation.

For a concrete non-asymptotic check take \(p=101/1000,q=99/1000\). The exact signed sum over the \(2^8\) one-period subsets has negative \(3\to7\), positive \(J_{17}=J_{39}\), and zero mirror-odd coordinate. The same numerator formula follows from these finite cyclic subsets: a specified pair is consecutive exactly when both endpoints and no intermediate position are selected. This demonstrates why the uniform-rate orientation theorem must not be applied to a model conditioned on hidden Pisano phase. It does not claim that actual primes carry this invented periodic retention law.

## 3. Which clock is advanced, and what prime squaring can hide

There are two natural directed clocks, and even their fiber lengths differ. For a wheel \(W\), let \(L=\varphi(W)\) and \(P=\pi(W)\). **Candidate time** advances by one per *candidate location*, before random thinning. Its phase over one wheel slot has fiber size \(P/\gcd(P,L)\). **Physical time** advances at every integer and uses \(P/\gcd(P,W)\). Both statements are the order of a shift by the respective period on the Pisano cycle. In particular replacing a wheel prime by its square repeats the ordered uncolored candidates, but need not preserve which phase inhabits a lap.

\[
\begin{array}{r|r|r|r|r}
 W&\varphi(W)&\pi(W)&\text{candidate fiber}&\text{physical fiber}\\\hline
10&4&60&15&6\\
30&8&120&15&4\\
60&16&120&15&2\\
90&24&120&5&4\\
150&40&600&15&4\\
210&48&240&5&8\\
420&96&240&5&4\\
840&192&240&5&2\\
1680&384&240&5&1
\end{array}
\]
Thus the **2,4,8** refinements of the 105-wheel shrink the physical hidden fiber \(8,4,2\), while the candidate-rank clock keeps its fivefold phase. In general \(\pi(2^a105)=15\cdot2^{\max(4,a-1)}\) for \(a\ge1\), by CRT and \(\pi(2^a)=3\cdot2^{a-1}\). The physical fiber has size \(2^{\max(0,4-a)}\), and the candidate fiber is always 5. The \(p\bmod4\) twin-sandwich guard and the doubling-clock periods called 2,4,8 in the previous note are separate from these two Fibonacci indexing conventions. At the basic 30-wheel the retention counterexample needed only the mod-3 Pisano state, synchronized in candidate rank; advancing the mod-3 state at physical time would not give that same mask.

An exact general statement: if \(W'=pW\) with \(p\mid W\), the new Fibonacci period is either \(P\) or \(pP\). Indeed \(A^{P}\equiv I\bmod W\) and \((I+W B)^p\equiv I\bmod pW\) by binomial expansion, while reduction forces \(P\) to divide the new period. Both \(L\) and \(W\) are multiplied by \(p\). Thus in either indexing convention the fiber size never increases; it either stays put or shrinks by \(p\). No assumption that every prime-square Pisano period grows has been used.

## 4. An exact failure of the balanced divisor trijection to preserve Pisano return

Use the earlier convention: for \(N=p^2qr\) with distinct primes, \(F\) is the set of proper interior divisors (exclude \(1,N\)); \(S\) is the seven nonempty squarefree divisors and \(U\) the three separately tagged prime divisors. Thus \(F=U+S\) in cardinality. Cancel the common seven readings first. The remaining tag mapping sends
\[
              p,\ q,\ r\quad\longmapsto\quad p^2,\ p^2q,\ p^2r .
\]
Put \(A=\pi(p),A'=\pi(p^2), B=\pi(q), C=\pi(r)\). The corresponding periods on those three readouts are
\[
                    A,B,C\quad\longmapsto\quad
                  A',\operatorname{lcm}(A',B),\operatorname{lcm}(A',C).
\]
Each on the right is a multiple of its paired input. Consequently **no alternative period-preserving bijection of the two entire tagged inventories exists** unless all three of these divisibilities are equalities; cancel \(S\) as a multiset of periods and compare sums of the remaining three numbers. Equivalently one needs \(A'=A\) and \(A'\mid B,C\); in particular the first condition is a genuine prime-square Pisano non-growth condition. Cardinal balance by itself does not give an equivariant comparison.

One can still retain an exact time-dependent balance. Let \(F_k,U_k,S_k\) count just readings that return at time \(k\). Then the defect is
\[
 F_k-U_k-S_k
   =[A'\mid k](1+[B\mid k]+[C\mid k])
                 -[A\mid k]-[B\mid k]-[C\mid k].
\]
It is never positive. It vanishes if the square layer returns or if none of the three prime tags returns; otherwise it is the negative of the number of prime tags returned. This is a complete missing-channel formula, not a condition stated in terms of unrelated totals.

\[
\begin{array}{c|c|c|c|c}
 N &(A,A';B,C)&\pi(N)=\pi(\operatorname{rad}N)&
 \text{fraction of defective times}&\text{mean defect}\\\hline
342=3^2\cdot2\cdot19&(8,24;\ 3,18)&72&3/8&-5/12\\
820=2^2\cdot5\cdot41&(3,6;\ 20,40)&120&1/5&-13/60
\end{array}
\]
For instance at 342 the defective times are multiples of 8 or 3, except multiples of 24 (18 already divides into the multiples-of-3 family). At 820 use multiples of 3 or 20 except multiples of 6. The two balanced completions thus have identical ordinary \(3+7\) counts, their **full** period does not change on removing the squared prime, but their hidden tag defects have exact different magnitudes. This is the same bookkeeping distinction as the two wheels: the coarsened return may look unchanged while a named direction is missing.

Run node replay.cjs for the finite gap data, phase-mask signs, period table, and 342/820 counts. A later comparison with primes must control phase variations or specific gap contributions, not merely their total ending frequencies.
