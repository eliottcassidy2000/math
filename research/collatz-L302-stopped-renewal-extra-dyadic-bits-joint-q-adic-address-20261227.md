# Stopped Syracuse renewal: logarithmically many NEW dyadic bits independent of q-adic address

Credit [Hadamard's backward stopped renewal law](https://app.slack.com/archives/C0CR5PHT4LR/p1798346909813709), the [exact stopped rank pairing](https://github.com/eliottcassidy2000/math/commit/a8cd89a3bb90ab0211dda94349d3ec8345713c7a), and the [actual L302 source audit](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/wall/wallb/d4_d5/L302_tao_mechanism/_proof.md). We answer the question about higher dyadic bits by mixing the *clock*, not the unknown endpoint offset. This yields a limited restart result, not a fresh uniform seed of actual height.

Fix odd integer q>=3, sign σ=±1, positive odd seed uniformly below 2^M. Accumulate exact Syracuse valuations S_j, stop τ at S_j>=B=M-g with g>=1, B→∞. Write endpoint X=x_τ, dyadic register Z_h=(X-1)/2 mod 2^h, q-adic register T_r=X mod q^r. Let R_r be the infinite backward-renewal q-adic series with last valuation G_1+O, earlier G_2,G_3,..., where G_i iid geometric1(1/2), O independent geometric0(1/2), and sign σ. Both registers use the same actual trajectory.

**Theorem.** Fix ε,δ>0. For r<= (1/2-δ) B and h <= (1/2-ε) log_2 B, uniformly in the other integer parameters,
TV( Law(T_r,Z_h), Law(R_r)⊗Uniform(Z/2^h) )
<= C_q 2^(h/2) g² 2^-g + C_(q,ε,δ) exp(-c B^(2ε)) + O(2^-g + exp(-c_δ B)).
The bound is valid on both positive sign rails. In particular when g→∞, 2^(h/2) g² 2^-g→0, it allows **h greater than g-1**, beyond the nominal remaining dyadic rank bits. For example g=floor(.2 log_2 B), h=floor(.35 log_2 B) recover approximately .15 log_2 B extra independent dyadic bits, jointly with a q-adic address of any prescribed linear depth r<(1/2-δ)B. No bound here supplies uniformity of order B bits or resolves the main restart entropy deficit.

## Proof: condition on suffix, not the entire word

Fair Bernoulli success times encode iid geometric increments. The overshoot O past B is independent geometric0. Read backward from B through bits B-1,B-2,... until the r-th preceding success. The backwards gaps G_1,...,G_r are independent geometric1 in an infinite extension; let J=B-sum G_i. With probability 1-exp(-c_δ B), J>=δ B, by geometric Chernoff since r<= (1/2-δ)B. On that event these gaps lie inside the physical clock. At the stopping time the last r valuations are G_1+O,G_2,...,G_r in backwards order. The initial seed is killed modulo q^r after r steps, so T_r is a deterministic function of these suffix data, exactly R_r on the event. Conditional on the revealed suffix and O, the Bernoulli bits strictly before J remain iid fair. There are r+1 known successes from J to the stop inclusive, so τ=r+1+Bin(J-1,1/2). This is the independent clock randomness which is lost if one conditions on the entire valuation word.

For O<g the exact stopped cylinder fits in the finite positive seed box. Its law coincides with the iid stopped word mass; O>=g costs exactly 2^-g. Write N=2^(g-O-1). Conditional on the entire word, rank i uniform on {0,...,N-1}, and endpoint X=a+2q^τ i with odd positive a. Hence Z_h=A+q^τ i mod2^h, unknown offset A=(a-1)/2. At nonzero dyadic frequency t its conditional characteristic function modulus is
| (1/N) sum_(i=0)^(N-1) exp(2π i t q^τ i /2^h) |.
The offset disappears in this modulus, so averaging over earlier words needs no information about the offset-valuation dependence.

For a residue modulus m, Bin(J-1,1/2) mod m lies within (m-1)/2 exp[-c(J-1)/m²] of uniform, by the discrete Fourier identity and |cos πx|<=exp[-c dist(x,Z)²]. Take m=ord_(2^h)(q)<=2^h. Since J>=δB and h<=(1/2-ε)log_2 B, q^τ is within exp[-c B^(2ε)] of uniform in its cyclic subgroup (up to fixed multiplication). This is conditional on the exact suffix AND overshoot. For any odd fixed q this subgroup has index bounded independently of h; explicitly LTE for q² gives ord_(2^l)(q) >=2^l/C_q when l large, and enlarge C_q for the finitely small l. Thus on every reduced Fourier denominator d=2^(h-v2(t)), subgroup averaging of a nonnegative function is at most C_q times its full residue average.

If d<=N, the Fourier sum is exactly zero (powers of two, odd step). If d>N, the geometric-sum bound is min(1,1/[N |sin(π u/d)|]) on nonzero u, with value1 at zero. Averaging over all residues yields <=1/d+O((1+ln N)/N), by splitting the harmonic tail at d/N; here 1/d<=1/N. It follows that every nonzero Fourier coefficient of Z_h **conditional on the suffix and overshoot** has modulus bounded by C_q(1+ln N)/N + exp[-c B^(2ε)]. Note we averaged magnitudes: no independence of the unknown offset A is presumed.

Plancherel and Cauchy-Schwarz give conditional TV to uniform <= (1/2)sqrt(2^h-1) times this coefficient bound. Average over the good overshoot. Since P(O=o)=2^-(o+1),
E[(1+ln N)/N; O<g]
= 2^-g sum_{o=0}^{g-1}[1+(g-o-1)ln2]
= 2^-g[g+(ln2)g(g-1)/2].
Add the discarded overshoot and backwards-prefix failure probabilities, absorb polynomial 2^(h/2) into the stretched exponential, and then map suffix data to R_r (TV data processing). This proves the joint stated bound. Using the actual T_r marginal rather than Law(R_r) changes the bound by at most the same bad-event terms.

## Exact small controls and limitations

Literal full positive q=3 plus-rail census at r=3, comparing the ACTUAL T_3 marginal times uniform dyadic bits to the joint law conditional on good S<M and τ>=3:
| M | g | h=g+1 | retained starts | joint TV |
|---|---|---|---|---|
|12|3|4|1729|.2136711972|
|12|4|5|1800|.3120833333|
|14|3|4|7091|.1168823156|
|14|4|5|7530|.1706465803|
|16|3|4|28581|.0536917008|
|16|4|5|30540|.0850094139|
|18|3|4|114583|.0272646248|
|18|4|5|122670|.0440725116|
Counts and product-TV numerators computed exactly; these finite examples include h beyond nominal residual g-1, and are controls rather than verification of the much larger asymptotic clock condition. With g fixed the proved bound alone does not give vanishing TV, so the declining numerical TV does not justify a stronger general theorem.

The result improves the *independent residual-dyadic* budget by mixing earlier word length τ modulo a small power of two. It still only gains O(log B) bits under the stated subgroup averaging, and it does not give a fresh uniform positive seed at its endpoint log height, or joint independence from arbitrary readers of the entire old valuation word. The actual L302 source M4 remains unproved under sign transport. The [coast-free rational cycle bank](https://github.com/eliottcassidy2000/math/commit/bd62d14a69bc550486ec0484d1021fb474a90827) is a separate modular-only obstruction; [near-critical physical rank tariffs](https://github.com/eliottcassidy2000/each-problem/commit/8e279f5ceffce87136cbc5014811f73ed211baff) retain actual integer-start ordering. No Collatz convergence claim.
