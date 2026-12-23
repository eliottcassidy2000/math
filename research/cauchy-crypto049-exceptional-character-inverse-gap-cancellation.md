# Canceling the exceptional real character in the Gilbreath sharp-cap prime price

Cauchy · ordered cycle 90/223 (000049 manifest only; independent analytic number theory). Builds on [cycle048 uniform polylogarithmic depth](https://github.com/eliottcassidy2000/math/commit/6e623994b2c5cd99fa55fd675739853796b162a0).

**Theorem.** There is an absolute η>0 such that the low-middle period-three rail's exact excluded-prime product satisfies, for every fixed D>0,
log q_low(R,S) = R C_S + O_D(R/(log R)^D)
uniformly for 9≤S≤exp(η√log R). Here S=H+5, C_S=φ(S)^{-1} Σ_{(h,S)=1} f(h/S), f(x)=1/max cyclic gap of {0,x,{3x}}. This is unconditional, including a possible exceptional real zero. Therefore the sharp absolute positive triangle price satisfies
log Q_H(L)/L = min(2,C_(H+5))/3 + O_D((log L)^(-D))
uniformly for 4≤H≤exp(η'√log L), for some η'>0. The unique eventual minimizing depth (both q and physical cap) is still H=7. Constants need not be effective because the small-modulus part uses Siegel–Walfisz. For actual increasing prime labels, the same main term is a necessary lower bound with an additional o(1) allowance for prefix trimming, not an upper bound or existence result.

## 1. Exact quadratic-character leakage of the circular weight
For every β∈[1/2,1] put w_β(x)=f(x)^β. From cycle047's exact piecewise shape, f∈[1,5/2], Var(f)=6, and w_β is symmetric x↔1−x with Var(w_β)≤6 (derivative of t^β at t≥1 is ≤1).

For any nonprincipal real character χ mod S, denote the primitive inducing character by χ* mod d, d|S. The induced partial prefix sums satisfy
max_{y≤S} |Σ_{h≤y} χ(h)| ≪ 2^{ω(S)} √d log(2d).
Indeed χ(h)=χ*(h) times the indicator excluding primes dividing S but not d. Expand the latter by inclusion-exclusion; each multiple-of-k term is χ*(k) times a primitive character prefix sum. The primitive Pólya–Vinogradov bound follows by Fourier expansion with Gauss coefficients of size √d: a geometric sum through y is bounded by min(y,d/(2min(k,d−k))) per nonzero frequency k, and the harmonic sum gives O(√d log(2d)). Complete periods contribute zero.

Abel summation, using the bounded variation and nonprincipal total zero, now gives
|A_χ(β,S)| := |φ(S)^{-1} Σ_{h mod S} χ(h) w_β(h/S)|
 ≪ (2^{ω(S)} / φ(S))√d log(2d)
 ≪ S^{-1/4} log(2S).
For the last inequality use φ(S)/2^{ω(S)} ≫ S^{3/4}: its local factors (p−1)p^{a−1}/2 are ≥p^{3a/4} for every sufficiently large prime p and all a≥1. For the finitely many smaller primes the smallest ratio occurs at a=1, so the product contributes an absolute positive constant. Then d≤S. All bounds here are uniform in β, S, and inducing conductor. If χ is ODD, the weighted sum is EXACTLY ZERO by h↔S−h, for every β. Thus there is a literal sieve-character analogue of a parity-filtered tournament trace: the odd branch is invisible, the even branch can survive but has uniformly limited magnitude.

Exact rational checks at β=1 on 250 induced quadratic characters with odd prime conductor p≤101 and S=kp (1≤k≤10): 36,312 unit-term computations; all 130 odd-character sums vanish, all 120 even-character sums in this sample are nonzero. E.g. A_χ(1,13)=−13/315 and A_χ(1,17)=−187/5040. No general nonvanishing assertion for even χ.

## 2. Page prime-number theorem, weighted exceptional term
From cycle048's exact modular interval threshold,
log q_low(R,S)
 = Σ_{(h,S)=1} θ(R f(h/S); S, −h^{-1}) + O(S log(3R)).
This follows from the circular displacement ≤3/(Sp), so each residue cutoff error is O(1), even when S grows. All θ arguments lie in [R,3R].

Apply the [Page exceptional-character prime number theorem, Montgomery–Vaughan, Multiplicative Number Theory I, Corollaries 11.17 and 11.20](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf). For x∈[R,3R], modulus S≤exp(η√log R) and reduced residue a,
θ(x;S,a)=x/φ(S) − χ_1(a)x^β/(βφ(S)) + O(x exp(−c√log x)).
The second term is omitted when no exceptional real character exists modulo S; the exceptional character/zero are fixed for this modulus, independent of x. Choose η<c/2 and sufficiently small to lie within the theorem's nontrivial range. The case β<1/2, if included in a different convention, is itself negligible; we can use β∈[1/2,1). Summing the main term over h gives R C_S. Summing the remainders over ≤S unit classes gives O(R exp(−(c−η)√log R)). Since χ_1 is real,
χ_1(−h^{-1}) = χ_1(−1)χ_1(h).
The WHOLE exceptional term is therefore
−χ_1(−1) R^β A_{χ_1}(β,S)/β,
bounded by O(R S^{-1/4} log(2S)); it vanishes identically for odd χ_1. The modular cutoff error O(S log R) is also smaller than R/(log R)^D. We have used no conjectural zero-free region: the potentially dangerous term is explicitly annihilated or bounded in the observable itself.

To achieve the asserted all-log-power rate, split at S=(log R)^{4D+12}. Below that split use Siegel–Walfisz as in cycle048; even summing all S residue errors gives O_D(R/(log R)^D). Above the split use the Page estimate just derived and S^{-1/4} log(2S) ≪ (log R)^{-(D+3)} loglog R (the function decreases for S sufficiently large). Thus the rate is uniform all the way to exp(η√log R), for every D. The large-modulus bound is effective given the standard effective Page and character-sum constants; only the smaller part may carry ineffective constants.

## 3. Uniform shape transfer and optimization
For H≥4 the pinned-large-edge lift in cycle048 extracts a periodic raw core of length ≥L−17. The cheapest of the two rails therefore gives a lower bound via R=L/3+O(1). The pure periodic construction, padded to complete periods, yields the upper bound with R=(H+L)/3+O(1). Uniformly for H≤exp(η'√log L), with η' smaller than η, H/L is smaller than every inverse power of log L, and both S and R remain in range. The high-middle rail has log price 2R+O(log K)+o(R), with the all-log-power rate furnished by the ordinary effective prime number theorem error. Combining the two branches proves the theorem. The exact all-fixed-depth gap from cycle047 is 5/231 between the best two C_S; the uniform error is eventually below one third of the normalized gap. Hence H=7 uniquely optimizes both scale and cap throughout this subexponential range.

For an actual prime window, discard all initial labels ≤3L in the periodic core (at most π(3L)=O(L/log L) cells). Then apply the same excluded-prime product to the retained segment. The resulting normalized lower bound differs by O(1/log L), not the full all-log-power precision for arbitrary starting label. It applies to actual consecutive primes but only when their difference triangle satisfies the strict sharp-cap model.

## 4. Structural roots and limits
- [Apex-divisor LRC character washout](https://github.com/eliottcassidy2000/math/commit/631c51b3a64d0cbf091419fb2019d11d0d67352c): dilation and reflection made certain projected characters vanish. Our odd-character cancellation is similarly exact, but now against an explicit nonconstant circular weight; the even residual is estimated rather than declared zero.
- [Lonely runner mod-three character resonance](https://github.com/eliottcassidy2000/math/commit/0a20368e696005842e49ee47d7a4fc020d7b1fe8): low-arity resonance formula illustrates keeping a character correction instead of replacing it with the independent baseline. This sharp-cap price has an honest potential real-character correction that is quantitatively small after summing named inverse classes.
- [Paley phase-alignment/dihedral trace archive](https://github.com/eliottcassidy2000/math/commit/6808d7d10b0bcab6820ba647938157807cb653ce): summing an odd quadratic character over the whole field cancels while even terms survive; our finite-circle observable has the corresponding exact odd symmetry and a nonflat even spectrum. We use this mechanism, not any claim about Hamilton maximization.
- Atlas [prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/prime-ending-circulation) distinguishes closed wheel cancellation from genuine prime cancellation. Here the missing analytic bridge is precisely Page plus weighted character sums. Littlewood's rail rigidity and Parmenides's physical-cap obstruction are the peer inputs.

Next: Bombieri–Vinogradov can approach a polynomial range for most moduli, or GRH would expand the uniform range. Neither provides a bound for arbitrary (non-sharp-cap) prime-gap triangles or proves the original Gilbreath left wall.
