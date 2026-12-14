# Exact modular reserve for online growth of oriented difference tournaments

**Scope.** Strictly positive integer absolute-difference chart. An initial valid tape of length n stays frozen. At each of t appends an adversary specifies all new comparison signs and a class of the new raw entry modulo a prescribed M_s≥1; the integer is chosen after seeing the request. No assertion about primes, Rule 30 physical states, or Chan–Pak path counts.

Input: the [comparison/tournament chart](https://github.com/eliottcassidy2000/math/commit/016cac072c182f0bdf3e8907b5650488a0b9dc78), [Hadamard's sufficient finite reserve](https://github.com/eliottcassidy2000/math/commit/65f31d3e1c2ed448daaec478da3466f4a59b3f38), and [Ramanujan's ordered-Bell observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797220353062349). The [rooted size-change atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) motivates storing the whole marked boundary and not just the original tournament.

Let c_j, 0≤j<n, be the initial right boundary at depth j. At append s, a new apex b_s sits at depth n+s−1, with the upper levels updated from bottom to top by c'_j=c_j±c'_(j+1). The new raw entry is affine of slope ±1 in b_s with integer intercept; hence a prescribed raw class is exactly a prescribed apex class mod M_s.

## Exact winning inequalities

Write F_0=1 and F_i=Σ_(k=0)^(i−1) binom(i,k) F_k for the ordered Bell numbers. Define the apex reserve ceiling U_s, s=1,…,t, by either formula
```
U_s = M_s + Σ_(u>s) binom(t−s,u−s) U_u
    = Σ_(u≥s) binom(t−s,u−s) F_(u−s) M_u.
```
The initial tape wins if and only if, for every old depth j, with k=n−1−j, it satisfies
```
c_j ≥ 1 + Σ_(i=1)^k binom(t+i−1,i)c_(j+i)
        + Σ_(s=1)^t binom(t+k,k+s) U_s.                 (1)
```
For t=0 there is no additional condition. For t≥1 an exact strategy is to choose b_s in the consecutive band [U_s−M_s+1,U_s], with the requested class. A newborn apex needs at least U_s−M_s+1 to support all remaining requests below itself; that band is the smallest possible full residue bank.

**Proof.** To minimize a particular observed row, choose minus at that row and plus at all deeper levels at each remaining append. For any fixed positive inserted apices, every deeper height is bounded above by the all-plus recurrence, by induction. Thus that policy is worst for the observed row, not just a lower bound. A depth offset i already present at time zero can give charge to the observed row along i downward dependency steps whose update times are weakly increasing in [1,t]. The number is binom(t+i−1,i). A newborn at time s, depth offset k+s, uses weakly increasing times in [s,t], giving binom(t+k,k+s). Those formulas enumerate transfer coefficients regardless of the old tournament signs. The same expressions for earlier observation times are no larger.

For a row born at time s, there are initially no depths below it; applying this same calculation over the remaining t−s appends gives its least universal starting height L_s=1+Σ_(u>s)binom(t−s,u−s)U_u. This can be made simultaneous by backward induction. For sufficiency take each b_s in [L_s,L_s+M_s−1]: at every observed row the all-plus upper charges show positivity, starting at the deepest rows. For necessity, fix any old row or newborn row under test and request its worst sign policy. At each later append u the strategy must choose an apex ≥L_u, by induction on the shorter remaining horizon; request the residue U_u mod M_u so the least such height is U_u. This makes every later charge at least the displayed all-plus charge, so a deficit in the tested row cannot win. Adaptive requests are legitimate because the intercept for the raw residue is known from the past state and current signs before the apex is chosen. The closed expression for U_s follows by substitution and the binomial product rule.

## Best ordering of a prescribed collection of moduli

If the M_s can be prescribed in any order, placing them in **nonincreasing** order minimizes the necessary reserve at every old row simultaneously (for the same initial c_j). The coefficient of M_u in (1) after summing over births is
```
W_(k,u) = Σ_(ell=0)^(u−1) binom(t+k,ell) binom(t+k−ell,k+u−ell) F_ell.
```
Each term at index ell maps to the term ell+1 in W_(k,u+1), with ratio (t−u)F_(ell+1)/[(ell+1)F_ell] ≥1 for u<t. The new ell=0 term is positive. Hence the weights strictly increase; exchanging adjacent ascending moduli strictly decreases all the charges.

For a one-entry tape W_(0,u)=binom(t,u)F_u; at constant M the threshold is exactly 1+M(F_t−1), not M F_t. With three appends the weights are (3,9,13). Moduli (3,2,1) require an initial 41, versus 55 for (2,1,3). For comparison, the unit-modulus thresholds at horizons one through four are 2,6,26,150; at M=2 and t=4 the threshold is 299.

**Finite audit.** Exhaustively exercised every sign request and every apex choice in the winning bands for one-entry tapes with schedules (1,1,1), (2,1,3), (3,2,1), (1,2,2), (2,1), (2,2,2,2), for 18,142 online extensions. Each schedule also checked the loss at one below threshold by the specified hostile with b_s=U_s. The theorem is the all-horizon proof, not the audit.
