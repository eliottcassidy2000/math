[Source ledger in absolute-shtuka](https://github.com/eliottcassidy2000/absolute-shtuka/blob/086130d06c282e564fa2b3538e71b618bceb9cae/research/heraclitus_project_zeros_mollified_layers_exact_fractional_defect.md).

# Project zeros: exact fractional defect of the mollified layers

## Original declaration graph

The [reading-edition #1052 guide](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/18fed1dd9482abe2527665645fab3ba08dfedbc8) expands `mollified_height_bound`. The corresponding original is [`P.M59428.w031576`, lines 17–36](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M59428.lean#L17-L36). Its clamp is [`P.M38376.v117186`, line 11](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M38376.lean#L11); its weights are `P.M63198.w725566`. In [`P.M54104`, lines 16–76](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M54104.lean#L16-L76), `w881975` supplies exact half-open superlevel intervals and `v735209` confines fractional values to the two named collars. The three calls are [`w542612`, `w419762`, and `w244900` at original lines 189–217](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M59428.lean#L189-L217); the former two are in `P.M46582`, the latter in `P.M87932`. [`P.M03564.w099663`, lines 84–100](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M03564.lean#L84-L100) takes A=2^h and the same selected indices before building the profile family.

## Sharper bounds without changing any selected grid index

Use the original notation in readable form. Set r=ceil((1/20)/h₀), w=r h₀≤1/20+h₀, and let the two collars C_L,C_R have log-width 2w each. Let φ be the main mollified profile, ψ the lower comparison profile, y=Aφ, and f={y}. Let [u_α,v_α) be the original superlevel intervals (threshold α+1), and let U_α,V_α be their upward grid roundings. The grid indicator in the source uses the opposite endpoint convention, immaterial for these integrals. The following are independent refinements of the same mathematical bounds, not a compiled Lean diff.

**Main squared error.** For y∈[0,A], write n=floor(y). The clamp vector R_α=min(1,max(y−α,0)), α=0,…,A−1, has n entries equal to one and at most one fractional entry f. Its exact summed squared error against the upper-threshold indicators is f², including y=A. Changing one binary entry can increase squared error by at most one. The symmetric difference between an exact interval and its rounded interval has log-measure at most log(U_α/u_α)+log(V_α/v_α), including equal endpoints. Thus the original outer error is bounded by
`∫ f² dμ/μ + Σ log(U_α/u_α) + Σ log(V_α/v_α) ≤ 4w+2Aη.`
The rejected unit windows in the printed bound can therefore be replaced by their actual log-lengths. More exactly, nested rounded intervals give an initial segment of indicators of length b at each μ. For any such b the pointwise squared error is `|b−y|−f(1−f)`: separate b≤n and b≥n+1. This records a second-moment loss invisible to the bare error upper bound.

**Lower reversed squared error.** Use the split at the start of C_R in original lines 201–216. Before the split and above j₀, ψ=1−φ and μ<v_α for all α. Here the reflected clamp is exactly 1−R_α and the exact lower test is 1−1_{μ≥u_α}, so the squared discrepancy sums to f². After the split ψ=0 and all U_α are below μ, hence the integrand vanishes. The surviving fractional region before the split lies in C_L only. Moving the marked cutoff from u_α to U_α costs at most its one log shift. Thus the bound is
`∫_{C_L∩(j₀,∞)} f² dμ/μ + Σ log(U_α/u_α) ≤ 2w+Aη.`
This uses the *specific* radial split in M59428; the helper with abstract two-collar assumptions does not itself say C_R is silent. Compare printed 2+2Aη.

**Ordinary mass.** On the same indices the exact layer sum gives
`A∫φ dμ = Σ(v_α−u_α)+∫ f dμ`
over positive μ. The fractional integral is supported in C_L∪C_R and is bounded by their total ordinary length Δ. This gives
`A∫φ dμ ≤ Σ V_α − Σ u_α + Δ.`
Here Δ = 2 sinh(w)(β′e^(j₂h₀)+β′e^(j₃h₀)) ≤ 2 sinh(w)(M+a), and u_α≥0.9M. Keeping or dropping the negative term both give valid bounds; the source kept neither lower endpoint and charged +2a. All the new estimates use the original selected thresholds, so the index-dependent comparisons elsewhere in w099663 are untouched.

## Exact toy lift for rational lattice weights

Suppose a separated-collar model assigns nonnegative integer atom weights a_i with positive sum N, and the lower collar traverses their cumulative normalized sums. Let D=N/gcd_i(a_i). The marked fractional defect vanishes at every grid cell iff D|A. Indeed differences of cumulative numerators are the atoms, and all thresholds being integral is equivalent to N dividing each A a_i. At A=2^h this happens at finite h iff D is a power of two. If D=2^s q with q odd, then for h≥s the *labelled fractional vector* has exact exponent-clock period ord_q(2) (period one for q=1): any return fixes all residues of the cumulative numerator divided by the common gcd, whose gcd together with q is one. This does not assert that the integrated scalar energy has that period, or that the archive's real weights are rational. E.g. atom weights (1,1,1) exchange the fractions 1/3 and 2/3 under doubling; an equally weighted scalar sum of their squares cannot see that exchange.

These are source-pinned comparisons between a marked threshold chart and rounded intervals. They do not supply specialization across primes, an absolute Frobenius, or the announced global shtuka.
