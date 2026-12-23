# Nonlinear Rule 210 has an exact linear Pascal rim after a sharp wave

Cycle 35/223, 000020 (encryption topic excluded). Standalone elementary cellular automata, continuing the linear Rule90/150 analysis toward Rule30. The [earlier necklace bound](https://github.com/eliottcassidy2000/math/commit/912def3fda1b1ad18090b48e2774c94717cf132b) applies to all four left-permutive rules; here Rule210's moving-left clock is determined exactly.

Normalize any nonzero finite seed to leftmost occupied site 0. Rule210 f(a,b,c)=a XOR (not b AND c). Moving-left coordinates L_t(k)=state at -t+k, with L_t(0)=1. Pair columns into e_j=L_t(2j), o_j=L_t(2j+1), j>=0. With previous pair (a,b) and current (e,o), the next pair is
 (a XOR (not b AND e), b XOR (not e AND o)).
Root previous pair is zero. Label pair states 0=00, A=10, B=01, C=11.

## Sharp zero wave
For every seed and j>=0,
 o_j(t)=0 for t>=j+1.
Sharp simultaneously for the two-adjacent-cell seed 11: o_j(j)=1.

Proof: first show that at time t the first nonzero pair at or beyond index t is good, meaning A or C. At t=0 root is good. The pair transition table gives:
- if previous=0 and current good, output A;
- if previous good, output never B, and output zero implies current good.
If the first good pair in the tail lies strictly beyond t, next time its position outputs A and preceding positions in the new tail remain zero. If it lies at t, walk one position further: for a good predecessor any zero output forces the current pair good; continue until first nonzero output, which is good. A finite-support row eventually has zero pairs, so this scan ends. Induction proves the claim.

Now induct on j. At time j the pair at j cannot be bad B (it is either zero or the first good pair). Thus o_j(j)=1 forces e_j(j)=1. The previous odd bit o_(j-1) has vanished by time j, so o_j(j+1)=0 and remains zero forever. At root this follows directly. For seed 11, the rightmost pair at index t at time t is C, by f(C,0)=C and speed-one pair propagation. Hence o_j(j)=1, attaining the stated bound. Exact replay of all 43,690 initial prefixes up to j=7 confirms sharp worst reset times 1,2,...,8.

## Exact eventual even clock
For t>=j, o_(j-1)=0, so e_j(t+1)=e_j(t) XOR e_(j-1)(t), with e_0=1. From any common start t>=j, e_j has the form
 binom(t-start,j) + Σ_(i<j) c_i binom(t-start,i) mod2.
Induct using Delta binom(x,i)=binom(x,i-1), where Delta is time-forward XOR difference. Its exact least eventual period is nextpow2(j+1): that power of two is a period by Lucas; any smaller power P<=j cannot be a period since Delta^P is shift-by-P XOR identity and binomial leading degree drops by P instead of vanishing. Since a period exists that is a power of two, the least period must divide it. Consequently the whole prefix of W moving-left columns is periodic from time floor(W/2) onward with exact least common period nextpow2(ceil(W/2)), matching Rule90's clock width despite Rule210 being nonlinear.

For Rule30 the analogous moving pair update replaces c AND not b by b OR c. It sends predecessor A/current A to B, violating the exact good-pair invariant already at one step. This identifies a literal structural reason the zero-wave proof does not transfer to Rule30, rather than asserting all nonlinear rules behave equally. No stationary column or Rule30 prize result.

## Archive joins
- [Necklace width bound](https://github.com/eliottcassidy2000/math/commit/912def3fda1b1ad18090b48e2774c94717cf132b): generic logarithmic control now sharpened all the way to a power-of-two width law for Rule210.
- [Rule126 domino Pascal factorization](https://github.com/eliottcassidy2000/math/commit/4f89d723af2c0f4973e2b7d87807706725ab80c0): another genuinely nonlinear rule with a paired local alphabet exposing a linear evolution.
- [Petersen cycle/fiber and Pascal clocks](https://github.com/eliottcassidy2000/math/commit/4133cfb0137a3366b9f628ec6553fb2d9bdf56bf): phase clock and arithmetic cycle are distinct; the odd zero wave here certifies the actual phase conversion.
- Peer affine quartet parity gap: a precise local classification isolates exactly the state that violates a global comparison invariant; predecessor/current A is the explicit Rule30 obstruction.
