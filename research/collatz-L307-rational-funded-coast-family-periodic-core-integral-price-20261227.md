# L307: rational funded coast family and an all-height periodic-core exclusion

Credit [Heraclitus' finite L307 pinch extension](https://app.slack.com/archives/C0CR5PHT4LR/p1798351920731189), the actual pinned [L307](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/wall/wallb/d1/L307_schedule_cycle_bridge/_proof.md) and [L298 floor word / full-wall definitions](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/wall/wallb/d1/L298_floor_word/_index.md). We separate the real/rational obstruction from a genuinely integral periodic-germ kill. This is NOT the full non-tight subcritical door.

## 1. The grammar and high-value funding allow rational cycles of arbitrarily large entry AND minimum

Use shortcut blocks H=001, L=0011, V=011, whose affine actions are respectively
    H(x)=3x/8+1/2,
    L(x)=9x/16+5/4, fixed point 20/7,
    V(x)=9x/8+5/4, fixed point −10.
Consider periodic word H L^a V^b, length N=3+4a+3b, odd count O=1+2a+2b. It has ramp slack 2N−3−3O=2a. The slope R=(3/8)(9/16)^a(9/8)^b is subcritical if R<1. Choose b=floor((−ln(3/8)+a ln(16/9))/ln(9/8)). Equality R=1 is impossible (2^N=3^O). Thus 8/9<R<1. The ratio ln(16/9)/ln(9/8) is irrational by unique factorization, so along a→∞ the fractional parts are dense, and one can choose a subsequence with R→1 from below; if desired require a≫k² while 1−R between two fixed positive multiples of 1/k at its kth member.

The word affine fixed point x*=C/(2^N−3^O)>0 is an odd-denominator positive rational. It realizes the specified entire periodic parity word in Z₂ by the exact residue-word bijection: its affine identity forces the unique congruence modulo2^N. The rational shortcut preserves positivity and odd denominators.

At offset0 D3=0: first odd starts at2 and has run1, every later run≤2 and starts at≥3. Each interior even before a run1 sees it after one step; before a run2 sees it after one or two steps, so D3>0 there. All odd points are pd: a depth1 odd cannot be overtaken by a later depth2 run before two steps, a depth2 odd has maximal possible head score. Thus the actual repeating rational tape has exactly its stated coasts, head pin, depth cap, ramp, gap bound and nonnegative cone Q telescoping (by backward max recursion). D3 is total on this periodic tape without invoking an integer height bound. The end coast repeats the start. Funding arithmetic 41^O2^N≤124^O follows for large O from 2^N/3^O=1/R<9/8, and x_N=x₀ is actual funded equality.

Let u=9/16,v=9/8, y be the point after H and the a low blocks. Composition gives y=u^a(3x*/8+1/2)+(20/7)(1−u^a) and x*=v^b(y+10)−10. Solving,
    x* = [v^b(u^a/2+(20/7)(1−u^a)+10)−10]/(1−R).
Therefore x* grows as Θ(v^b/(1−R)) and y+10=v^(−b)(x*+10)=Θ(1/(1−R)). For large a,b on this subsequence y→∞, the low-block starting heights decrease toward y, high-block starts increase from y; internal halvings lower heights by at most factor4 from their block starts. All values, in particular odd ones, exceed41 eventually. This is a true positive rational affine cycle, not a symbolic word claiming an integer orbit. A uniform real/grammar-only small-height exclusion is impossible.

## 2. That entire two-block family DOES have a large-a integral exclusion

For any positive integer start of a subcritical funded H L^a V^b segment, the pinch gives x₀≤the same positive affine fixed point x*. At entry x₃=H(x₀) the actual next 4a bits agree with the rational periodic core L, fixed20/7. Residue rigidity forces 7x₃≡20 mod2^(4a). The integer 7x₃−20 is nonzero; for large a it must be positive by x₃>0, so x₃≥(2^(4a)+20)/7.

On the other hand subcritical b=O(a), v^b=O((16/9)^a) from R<1. The classical real logarithmic-form lower bound for the nonzero N ln2−O ln3 gives 1−R≥cN^−κ when R≥1/2 (R<1/2 is easier). See primary [Matveev 2000](https://doi.org/10.1070/IM2000v064n06ABEH000314), fixed rationals 2 and3 and exponents of size O(N). Consequently x₀≤C (16/9)^a poly(a), incompatible with 2^(4a)/7 for every sufficiently large a. This is an explicit periodic-core germ obstruction, not a generic integer proof. On the selected rational subsequence above with controlled 1−R the nonintegrality conclusion even follows elementarily without using logarithmic forms.

## 3. Uniform periodic stretch price for arbitrary non-tight words

For any no-111 word with O odds, the jth odd from the right is at most N−1−j−floor(j/2). Thus C/2^N≤(1/2) Σ_(0≤j<O) (3/2)^j 2^(−floor(j/2)) ≤C₀(9/8)^(O/2). If subcritical and funded, x₀≤C/(2^N−3^O), and also x_N≤that fixed point. Applying the same logarithmic-form gap and O≤N/log₂3 gives
    log₂ max(x₀,x_N) ≤ κ₀ N+O(log N),
    κ₀=log₂(9/8)/(2log₂3).
At every interior time i, height is bounded both by forward maximal growth (3/2)^i(x₀+1) and by 2^(N−i)x_N from the end (every positive shortcut step at least halves). Thus log₂(x_i+1)≤κ₀N+min((log₂3−1)i,N−i)+O(log N).

If a consecutive stretch starting at i repeats a fixed parity block of length ℓ, o odds, R copies, its fixed rational point z=C₀/(2^ℓ−3^o) has fixed odd denominator d. Provided z is not the actual starting integer (in particular if z is nonintegral or nonpositive), the congruence and exact affine trajectory force
    |x_i−z|≥2^(ℓR)/d,
    |x_(i+ℓR)−z|≥3^(oR)/d.
Both ends now have explicit log growth constraints from the preceding bound. In particular a fixed nonintegral head core cannot persist for ℓR>κ₀N+O(log N), and a fixed tail with oR log₂3>κ₀N+O(log N) is likewise excluded. This is a uniform all-height necessary condition on period-bearing words, not a bound on interleaved words of unbounded period.

Finally any actual subcritical funded window, regardless of grammar, must visit polynomially small height in its length: N ln2−O ln3≥cN^−κ, while the positive log correction is ≤N/(3 min x_i), so min x_i≤C N^(κ+1). This deals with the minimum, not entry size and not a universal absolute height. Combined with the rational counterfamily it clarifies exactly what genuinely integral or aperiodic information is missing from an all-height L307 pinch.