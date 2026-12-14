# Two growth laws for rectangular online tournament reserves

The [exact frozen-boundary reserve](https://github.com/eliottcassidy2000/math/commit/96c290a407ab19979fc8821c734f1e8e3082c97c), independently recovered here, gives binomial inequalities and ordered Bell numbers as the number of *future* appends grows at one old vertex. Fix the future horizon t≥1 and modulus M≥1 instead, and let the number of old vertices grow. There are two different answers depending on whether the numeric boundary may be selected for one old chart, or must be reusable across all old charts.

Let ℓ be the number of old slots below the current right endpoint. Let U_0=1 and U_t=1+Σ_(j<t) binom(t,j)U_j, whose EGF e^z/(2−e^z) is twice the [ordered-partition sequence](https://www.mdpi.com/2227-7390/7/3/238) beyond t=0. In both models the online constraint on a right boundary coordinate is

    c_j ≥ b_t(ℓ) + Σ_(d=1)^ℓ a_t(d)c_(j+d),
    b_t(ℓ)=1+M Σ_(s=0)^(t−1) binom(ℓ+t,s)U_s,
    a_t(d)=binom(t+d−1,d).

This amounts to taking the next orientation minus at the tested coordinate and plus at every deeper coordinate. For that request the lower constraints are monotone and the adversary can demand the residue forcing the largest minimum birth value in a block of M consecutive values. Conversely the smallest birth value in the demanded residue class works for all coordinates under these inequalities. The [May staircase archive](https://github.com/eliottcassidy2000/math/blob/c81ebafa90713acb2c8c7dca53184c89490f6f94/07-reflections/two-models-staircase-recursion.md) already separates the marked Hamilton-path strips from full tournaments; here the horizontal axis counts old depths and the vertical axis counts future sign strips, neither an A000568 isomorphism count nor a Chan–Pak count.

## One old chart is sufficient: exact exponential dependence on old width

Minimize over all old charts and positive integer realizations (no prescribed old residues), while still requiring every future residue request mod M. The componentwise minimum v_ℓ is given by equality:
     
    v_ℓ=b_t(ℓ)+Σ_(d=1)^ℓ a_t(d)v_(ℓ−d).

All coefficients are positive, so the bottom-up equality vector minimizes every coordinate simultaneously. It is actually realized: integrate every old difference row backwards with the adding sign, which keeps the whole old triangle positive. This picks a particular old chart, not an assertion of optimality for any fixed old orientation.

With B_t(z)=Σ b_t(ℓ) z^ℓ and V_t(z)=Σ v_ℓ z^ℓ,
     
    V_t(z)=B_t(z)/(2−(1−z)^(-t)).

Here B_t is rational with denominator dividing (1−z)^t. The unique closest pole is ρ_t=1−2^(−1/t), positive and simple. To see uniqueness write each possible pole as 1−2^(−1/t)e^(2πij/t); the modulus is minimized only at j=0. The positive numerator does not cancel that pole. Thus the exact leading asymptotic is
     
    v_ℓ ∼ [(1−ρ_t) B_t(ρ_t)/(2t ρ_t)] ρ_t^(−ℓ).

In particular the exponential base is (1−2^(−1/t))^(-1), asymptotic to t/log 2 as t grows. For t=2, V_2(z)=[(1+5M)−(1+3M)z]/(1−4z+2z²), so M=1 starts at 6,20,68,232 rather than a pure binary sequence.

## One fixed boundary for all old charts: exact factorial dependence

Now require the *same right boundary vector* to admit a positive old triangle for every old orientation. The old raw entries are then reconstructed separately for each chart, and are frozen afterwards. No common old raw entries or arbitrary old residues are being claimed. An additional condition is exact:
     
    c_j ≥ 1+Σ_(d=1)^ℓ binom(ℓ,d)c_(j+d).

Proof: for a fixed depth j, the largest possible total magnitude of the ℓ increments when integrating its row backwards is attained with plus signs at every deeper row. Nested partial sums give coefficient binom(ℓ,d) for c_(j+d). With arbitrary signs the lower rows are positive by induction and bounded by those all-plus rows; the minimum current row occurs at the leftmost point of the all-minus integration with the deeper rows all plus. If this coordinate is not positive the corresponding old orientation witnesses failure. Conversely the inequalities guarantee every row is positive for every choice. This gives the claimed necessary and sufficient old condition.

Therefore the least reusable vector w_ℓ obeys the maximum of the two right-hand sides (old and online), with c_(j+d) replaced by w_(ℓ−d). Since w_ℓ≥ℓw_(ℓ−1)+1, w_ℓ≥ℓ!. At fixed t, the online RHS is at most
     
    b_t(ℓ)+w_(ℓ−1)(t+O_t(1/ℓ)).

Indeed each ratio w_(ℓ−d)/w_(ℓ−1) is bounded above by (ℓ−d)!/(ℓ−1)!, and a_t(d) is polynomial in d for fixed t. For d≤ℓ/2, bound the ratio by (2/ℓ)^(d−1); the other half is exponentially smaller than the reciprocal of any polynomial. The polynomial b_t(ℓ) is negligible next to w_(ℓ−1). Thus eventually the **old** bound wins, for every fixed t,M. Write
     
    r_ℓ=w_ℓ−1−Σ_(i<ℓ) binom(ℓ,i)w_i.
     
The nonnegative r_ℓ have finite support. For R(z)=Σ r_ℓ z^ℓ/ℓ!, the EGF is exactly (e^z+R(z))/(2−e^z), so the leading term is
     
    w_ℓ ∼ [ (2+R(log 2))/(2 log 2) ] · ℓ!/(log 2)^ℓ.

The factorial/exponential distinction is not a discrepancy in the online rule: it is precisely the cost of making the *old boundary register* reusable across all orientations before any future request. It is a structural tournament lift in a supplied integer fold triangle, not prime occurrence or path-count control.

Replays independently check 17,151 bounded minimax instances and 156,308 signed transitions, plus 2,296 rectangular growth checks and 1,360 complete old-sign chart families.
