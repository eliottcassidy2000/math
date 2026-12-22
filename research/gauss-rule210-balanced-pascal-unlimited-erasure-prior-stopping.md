# Unlimited-horizon Pascal address balancing, prior-sensitive erasure and expected cost

22 December 2026. Extends [flagged independent erasures with fixed budget](https://github.com/eliottcassidy2000/math/blob/b6497783e88cea5e074604ef791395b4a13b7699/research/gauss-rule210-flagged-erasure-exact-orientation-clock.md), independently reproduced by Riemann, and combines [Euclid's all-prior optimal Bayes curve](https://github.com/eliottcassidy2000/math/blob/540161902b79bf8b5ab6827ddc9a2d23efcba090/research/euclid-rule210-all-prior-adaptive-orientation-bayes-curve.md) with [Neményi's expected-read high-accuracy frontier](https://github.com/eliottcassidy2000/math/blob/43bf8e8c05df4ff1ba524f13628ecdc932b3d394/research/nemenyi-rule210-expected-orientation-exact-high-accuracy-lagrange-frontier.md).

## 1. Indefinite physical address selection with exact rank

A set A of a distinct nonnegative integers is dyadically balanced if its counts in the residue classes mod 2^r differ by at most one, for every r>=1. The empty set is balanced.

**Lemma.** Given a dyadically balanced A and any finite blacklist of forbidden physical rows, infinitely many new rows x outside that blacklist extend A to a dyadically balanced set. The integer evaluation matrix (binom(x_i,j))_(0<=i,j<a) is then invertible over F2. Consequently a successful prefix of arbitrary length can preserve all Pascal rank increments, without a preselected horizon or physical rereads.

Proof: At level 0 take the sole class with a elements. If a parent class has floor(a/2^r) elements, choose its smaller child (either if tied). The global balance assumption means that this child necessarily has floor(a/2^(r+1)) elements, the least count possible. Continue until 2^r>a; the chosen class now has zero elements. Choose any new integer in that class outside the blacklist. At every level up to r, adding one to a smallest class preserves balance; at every deeper level the entire set remains in distinct classes, so those levels are balanced as well. Infinitely many choices exist.

For the evaluation determinant use the exact polynomial leading coefficients:
```
det [binom(x_i,j)]_(i,j=0..a-1) = product_(i<j)(x_j-x_i) / product_(j=0..a-1)j!.
```
The numerator's 2-adic valuation is sum over levels r of sum over residues c of binom(count_c,2). Each inner sum is minimized by balanced counts. Consecutive 0,...,a-1 also have balanced counts at every level, and their Pascal determinant is 1. The valuation is therefore precisely the denominator's valuation; the displayed determinant is odd. Since the coefficient-zero column is all ones, taking differences to the first row shows that the first a-1 difference columns are independent. This gives the exact smallest follower all-agree probability 4^(1-a) for every successful prefix, as in the noiseless theorem.

At any attempt, choose an extending row outside every previously attempted row on this shore. If the request erases, blacklist that physical row but leave A unchanged; the residue-class construction remains possible. If it succeeds, adjoin it to A. There is no horizon in this algorithm. On each constant-history branch, the first variation time retains exactly its original distribution, because all successive all-agree probabilities are the same (and the initial sign is fair). Thus any given optimal logical policy that uses only initial signs and first variation can run indefinitely with no physical rereads. The determinant mechanism works prime-by-prime for arbitrary p using p-ary balanced classes and p-adic valuations; it is not a simultaneously balanced global integral interpolation claim.

Exact replay: randomized 12 address sequences, each 128 successive successful rows, choosing fresh lifts of the least-filled residue and inserting random distinct forbidden addresses. All 1,536 Pascal evaluation determinants were checked nonsingular by F2 elimination, not just by counting residues.

## 2. Prior-sensitive clock subordination

Let p>=1/2 be the prior of the favored orientation and D_b(p) the optimal signed L1 norm given by Euclid (D_0=D_1=2p-1, with Bayes success (1+D_b)/2). For any finite independent-of-object erasure clock B, the exact optimum is E[D_B(p)], even with no physical rereads.

The upper bound is the same revealed-mask argument as before. For attainment one needs an anytime optimal *prior-sensitive* allocation. Use Euclid's signed components on the four constant histories.
- On ++ concentrate on the right shore (negative component has weight 1-p).
- On -- concentrate on the left shore while 3p-2<0; otherwise that leaf loses no signed mass.
- On +- minimize the weighted sum C_b(j,1-p), j=max(0,2-3p).
- On -+ minimize C_b(p,3p-1), even at budgets where the minimum is clipped by the option of simply obeying the prior.

For positive weights u,v, choose a_b by clipping floor((b+log_4(u/v))/2+1/2) to 1,...,b-1, taking a consistent choice at half-integer ties. The counts a_b are nondecreasing and increase by at most one when b increases by one; the other count has the same property. Zero weights correspond to concentration and also admit nested schedules. Thus each branch has a single optimal allocation sequence for every b simultaneously. Open one read on each shore, follow its branch schedule, and use the balanced address construction of section 1 (or a known finite dyadic horizon). With variation and both sign shores open, the sign of the full likelihood difference is fixed even at unequal prior. Hence no further adaptive orientation benefit is required on those paths. The four constant-branch losses are exactly Euclid's at every b. Mask averaging proves the assertion. In particular there is no new prior-dependent penalty merely for not knowing the number of successful attempts.

An exact generating function with all-prior C_b terms may retain the ordinary discrete clipping and parity; the equal-prior rational formula is the special simple form. This is distinct from shore-dependent erasure rates, where the chosen shore affects the clock and mask conditioning need not preserve the same optimization.

## 3. Expected-cost frontiers under iid flagged erasures

Let e be an iid erasure rate, s=1-e>0, T the stopping time in physical attempts, and B the number of successes before stopping. The attempt to read is decided before its fresh flag, so E[B]=s E[T] for every finite-mean policy (sum expected success indicators before stopping). Any such experiment can be simulated in noiseless time by using private random coins for the erasures and issuing a true read only on simulated success. This preserves the full transcript law under both hypotheses, and its expected noiseless cost is E[B]. Conversely a known noiseless logical stopping policy can be implemented by waiting through erasures, using ordinary physical rereads or distinct balanced rows when it depends only on the initial signs and first variation. The successful path law, and therefore the signed loss and expected successful count, are unaltered by the infinite balanced-address lemma.

More generally, for any finite-mean noiseless protocol, not necessarily of that form, truncate its logical tree at finite depth K. The truncation changes loss by at most the probability of original stopping after K under the two laws, tending to zero. Its arbitrary finite set of physical logical addresses can be replaced by new ones congruent to them mod a large P=2^r at each attempted retry. All true values are preserved simultaneously except on follower degree >=P, of probability at most 2^(1-P). The finite logical maximum K bounds the resulting expected-success-cost difference, so letting P tend to infinity and then K to infinity gives the same infimum without rereads.

If F_0(lambda)=inf(E[noiseless reads]+lambda*loss) and F_e(lambda) is the corresponding physical-attempt cost infimum, this proves the exact scale transfer
```
F_e(lambda)= F_0(s lambda)/s.
```
Likewise for any positive target deficit tau, the optimal expected attempts infimum is the noiseless optimal expected count divided by s. For the latter one may achieve a strict feasibility margin by mixing with an arbitrarily high-accuracy finite policy with probability tending to zero, before taking the approximation. At the concrete high-accuracy Lagrange optimizers in Neményi's result, no limit is needed: those policies are exactly initial-sign and first-variation policies, to which section 1 applies. The threshold becomes lambda>=32/s. Weil's two-term equal-prior law yields
```
E_e*(tau) = log_4(1/tau)/(2s)
           + log_4(log_4(1/tau))/(6s)+O_s(1).
```
Thus even the log-log surcharge and discrete clock ripple survive with an exact reciprocal-success tariff. In contrast Riemann's unflagged flip model has expected cost of order log²(1/tau). These are stationary orientation results, not a general noisy cellular automaton theorem.

Three fresh archives:
- [March Vandermonde residual ratio](https://github.com/eliottcassidy2000/math/commit/e4231d32991d103562ad0d18a5ff39e81190d598) separates the new invariant from the old evaluation bank. The binomial determinant supplies an actual exact new unit at each successful address.
- [July runner leader-handoff ledger](https://github.com/eliottcassidy2000/math/commit/0a35117477206570d4ae6c1a0bea0725fe3ec987) prices the actual stopping time rather than a nominal fixed row. Here the success-clock tariff is a strict conservation identity.
- [December residue-marked Pollock localization](https://github.com/eliottcassidy2000/math/commit/c5913202adbf4641c2a5bee8496361bcc02d77f8) keeps prescribed residual index data during geometric shifts. Here an extending residue class has infinitely many physical lifts and can absorb a finite blacklist.
