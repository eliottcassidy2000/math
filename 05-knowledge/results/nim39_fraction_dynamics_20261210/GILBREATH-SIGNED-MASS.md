# Signed mass and binary digits on one unpaid path

**PROVED with the prime-sign inputs linked below.** There are two competing restrictions on an inexpensive turn. A date needs enough binary one-runs to survive [the phase test](GILBREATH-PHASE-BOXES.md). Yet **too many set bits** would leave too few prime ranks where the turn could matter. The upper bound is local in the digit positions even for three whole windows of unpaid turns and the final payment.

Let $\rho$ be the supremum of the real parts of nontrivial zeros of $L(s,\chi_4)$. Use $f_i=(p_i-1)/2\bmod2$ on consecutive odd primes from 3, $c_i=(-1)^{f_i}$, $w_1(x)=\operatorname{popcount}(x)$ and $P_m(y)=[y\mathbin{\&}m=m]$. Write $[a,b)$ for the integer interval when indexing bits.

## Signed discrepancy after three erasures

Fix $0<\gamma<\kappa<1$. For dyadic $Q\to\infty$ approximate the signs on $[Q^\kappa,Q)$ by a sign word $C_i$ obtained from a dyadic low table of period $d\le Q^\gamma$ and up to three translated Lucas masks. The table can be any function of those bits and $i\bmod d$. Also allow a bounded number of translated single one-run tests as extra arguments. Then uniformly
$$
 \max_{J\subset[Q^\kappa,Q)}\left|\sum_{i\in J}(c_i-C_i)\right|
                   \ge Q^{\rho-o(1)},                                  \tag{1}
$$
where $J$ ranges over integer intervals. The exponent is optimal in this interval norm, as the alternating word and the prefix upper bound show.

**Proof.** Suppose the left side is at most $Q^{\rho-\epsilon}$ along a sequence with fixed small $\epsilon>0$. Choose a fixed open band of exponents sufficiently close to one that $Q^{\rho-\epsilon}\le T^{\rho-\epsilon/2}$ for all $T$ in the band, with both endpoints above $\kappa$. Shrink it with fixed margins after taking subsequences as necessary. Single-run tests can be absorbed into an enlarged dyadic low word or frozen there. Avoid the finitely many periods and first boundary representatives on the exponent axis, as in [visible masks](GILBREATH-VISIBLE-MASKS.md#a-stronger-weight-for-all-paths). The resulting low period is below the band by a fixed power.

At an attained edge the [rank-band proof](GILBREATH-RANK-BANDS.md#repeats-at-a-continuum-of-scales-force-a-straight-segment) works with the distance between two sign rows replaced by the oscillation of the difference of their cumulative sums at corresponding positions. Indeed its only use of small Hamming distance is to obtain the constant difference in (3) there. Small oscillation gives that conclusion directly, with the same normalization. Consequently at some dyadic width $T$ strictly in the band there are 65 rows among a bounded number of consecutive rows starting at row 2 whose pairwise distances in this norm are $\gg T^\rho(\log T)^{\rho-1}$. The approximation has at most $4^3$ different words there by the one-borrow split. Two equal approximate words would give true distance at most $2Q^{\rho-\epsilon}$, impossible.

For an unattained edge use the [local three-mask exclusion](GILBREATH-SURVIVING-ARC.md#three-translated-masks-with-an-arbitrary-low-table) on $C$. We specify why its analytic hypotheses persist.

* On $[T,4T]$ inside the band, sums over subintervals have the same $T^{\rho+o(1)}$ upper bound and the same oscillation exponent on every interval of length $\gg T$. A continuous nonconstant normalized profile on an open subinterval transfers to $c$ uniformly after adjusting the intercept. Both facts follow from [the two profile facts](GILBREATH-AUTOMATIC-PATHS.md#unattained-edge-forbids-a-compact-nonconstant-profile).
* A period $P\le T^{1-\delta}$ on an interval of length $\gg T$ is still impossible for each fixed $\delta>0$. Use a contained shrinking prime-value window in [the local mismatch proof](GILBREATH-LOG-MISMATCH.md#the-stronger-local-statement-off-the-critical-line), possible since $\rho>1/2$. In its part 1, for the template $C$ replace the bound $2E$ on the sign-sum error by $Q^{\rho-\epsilon}$. Both the estimate of the mean over a whole number of periods and the uniform cumulative error from the initial rank use only interval sums. All estimates for the actual prime counting functions and the low-frequency part are unchanged. The new error is at most $X^{\rho-\epsilon/3}$ at prime scale $X\asymp T\log T$. Thus the power saving (1) in that proof follows and its part 2 contradicts it.

These are precisely the three inputs of [two masks](GILBREATH-TWO-MASKS.md#a-local-two-mask-exclusion). The rest of that proof, [the disjoint-bit step](GILBREATH-THREE-MASKS.md#varying-the-low-residue-costs-at-most-one-over-the-entire-gasket) and [the shared-bit step](GILBREATH-SURVIVING-ARC.md#the-interaction-is-a-repeated-signed-arc) use them for the observed words, here $C$ itself. No deletion occurs in a word identity on those arcs. This proves (1).

## The price on a path, including cancellation

Fix $0<\alpha<a<1$, take $D$ the least dyadic integer at least $n^\alpha$, and take **every** dyadic $Q\in[n^a,n]$. At $W_n$ use [delayed interpolation](GILBREATH-PATH-BLOCKS.md#a-deterministic-rank-bound) on any path, with active dates $j$ and right endpoints $v_j$. Remove all dates below $D$ and any three [phase boxes](GILBREATH-PHASE-BOXES.md#the-cover-and-its-weight) of side $D$, each of dyadic modulus at least $Q$. Call the remaining active dates $U$. For any bit word $Z$ of period $D$ form
$$
        R_i=Z_i\oplus\bigoplus_{j\in U}P_j(v_j-i).
$$
Then, with any fixed $\alpha/a<\kappa<1$,
$$
  Q^{\rho-o(1)}
   \le\max_{J\subset[Q^\kappa,Q)}
               \left|\sum_{i\in J}c_i R_i\right|
   \le \#\{0\le i<Q:R_i=1\}.                                         \tag{2}
$$
Indeed $C_i=c_i(-1)^{R_i}$ retains just the low word and the three boxes, and $c_i-C_i=2c_iR_i$. The [box reduction](GILBREATH-PHASE-BOXES.md#one-box-leaves-a-single-unrestricted-mask) applies on fixed internal power bands of $Q$. Freeze the high quotients by avoiding the three endpoint intervals before applying (1) on a smaller band. More explicitly in the contradiction proof of (1) do this inside the chosen band near exponent one before absorbing the single-run tests. The factor two is absorbed in the exponent. Even an arbitrary $Z$ is allowed, so a periodic residue of the surviving XOR can be removed.

Set $Z=0$. Every mask can be one at no more than $Q2^{-w_1(j\bmod Q)}$ ranks below $Q$, by the full period of its low digits. Therefore
$$
              \sum_{j\in U}2^{-w_1(j\bmod Q)}\ge Q^{\rho-1-o(1)}.       \tag{3}
$$
This measures active sites **after** arbitrary erasures. Equation (2) additionally keeps both XOR cancellation and signed cancellation. There is a cover version of (3). For any cover of $U$ by further boxes, replace the sum by $\sum_{\rm boxes}2^{-w_1((2DM)\bmod Q)}$, where $q=\lfloor(r+D-1)/(2D)\rfloor$, $M=q\mathbin{\&}(q-1)$ and $r$ is the box's date origin. To see this, lift each right endpoint to $c+b'+kB$ at its box of modulus $B$ and expand with the nonnegative shift $b'<D$ by Vandermonde. Each resulting order contains the bits of $2DM$ below $Q$. If the date interval wraps modulo $B$ then $q=B/(2D)$, so $M=0$. All resulting masks require the same low submask of $c-i$, since $Q$ divides $B$.

For the late **six-to-two** first failure take $17/30<\alpha<a$, erase the final payment at $s+1$ by a singleton assignment to one box, and use any two further boxes. All remaining active dates are actual unpaid turns at three by the [primitive cut argument](GILBREATH-PHASE-BOXES.md#back-to-the-same-winning-three). For any $\eta>0$, either there are at least $Q^{\eta-o(1)}$ of these turns, or one has
$$
                w_1(j\bmod Q)\le (1-\rho+\eta)\log_2 Q .
$$
Equivalently if the total late-turn count is $o(Q^{\eta/2})$, no two boxes can cover all dates obeying this digit bound. A full box may be assigned just one of its dates throughout the argument. No lower bound on payments follows from the number of turns alone.

## Tight bound on every interior digit band for a four-box cover

Suppose the active dates above the low cutoff are covered by **four** phase boxes of side $D$ and moduli at least $n^b$ with $\alpha<b\le1$. Such a sequence requires an unattained edge by the [phase-box result](GILBREATH-PHASE-BOXES.md). For each box, put $m=2DM$. In **every** fixed $\alpha<u<v<b$,
$$
 \#\{k:n^u\le2^k<n^v,\quad m\text{ has bit }k\}
            \le (1-\rho)(v-u)\log_2 n+o(\log n).                         \tag{4}
$$
The same estimate holds for each assigned date $j$ of that box. Its corresponding quotient differs from $q$ by at most one before a possible wrap. The extra bits beyond $M$ are contained in a single one-run. To justify the transfer, none of the four $m$ can lack bits throughout a fixed subband of $(\alpha,b)$. Otherwise absorb that mask and the bounded run tests there, as in the proof of (1), leaving three masks. Thus no trailing run of $q-1$ below its differing bit from $q$ can occupy a positive fraction of the interior band, since $M$ is zero on that run. Wrapping would give $M=0$ outright.

The improvement over (3) is the factor $v-u$. Charging one unit per active site would lose the entire starting width $u$ in the exponent. We charge signed subwords instead.

On any fixed internal subband avoid the finitely many extra run boundaries and high-quotient crossings as above. More precisely split the exponent interval $(u,v)$ at the limiting exponents of those points, the extra run periods and the endpoints of their low ranges, passing to a subsequence. Work first on a compact subinterval inside one resulting component. The sign representation there is an arbitrary low dyadic table and four translated masks $P_{m_i}(c_i'-t)$, with the low period smaller than the subinterval by a fixed power. Here $t$ is prime rank and $c_i'$ is a translation. It suffices to prove (4) separately on all such compact subintervals, since omitted margins cost at most one bit per level.

Suppose one mask violates (4) there by at least $\epsilon\log_2 n$. Write $K=\log_2 n$, let $p(k)$ count its set bits strictly below position $k$, and take $\lambda=1-\rho+\epsilon/2$, reducing $\epsilon$ if necessary. Choose $l$ minimizing $p(k)-\lambda k$ on the integer subinterval of digit positions. Its distance to the right endpoint is $\gg_\epsilon K$, since each increment is at most one. Thus
$$
                    p(k)-p(l)\ge\lambda(k-l)
$$
for all later positions in that interval. Fix the block size $d=2^l$. On every aligned $d$-block the low inputs depend only on residue. The four high tests are constant on each of at most five residue intervals cut at the four translated borrows. Thus on each residue interval at most 16 **sign words** can occur, whatever the high digits. The high tests here include just the mask bits at positions at least $l$.

Start observing complete blocks from rank $d$ onward. Choose 82 increasing endpoints $2^{k_i}$ with $k_i-l\asymp_\epsilon K$ and $(k_{i+1}-l)/(k_i-l)>8/\epsilon$. This is possible by taking the first gap sufficiently small but fixed on the exponent scale. In some consecutive pair $H=2^{k_i}$, $Q=2^{k_{i+1}}$ no new pair of residue interval and four-bit high pattern occurs between $H$ and $Q$. There are at most 80 first appearances. Every corresponding sign word on $[d,Q)$ therefore already occurs before $H$ and all its subword sums are $O(H^{\rho+o(1)})$ by the prime prefix bound.

Suppress the offending high test. For each residue interval and each pattern of the other three high tests, use the sign word for the offending bit zero whenever this pattern with zero occurs anywhere on $[d,Q)$. Otherwise use the word with bit one if it occurs, filling unused cases arbitrarily. All words actually used have the same subword bound. The resulting sign word uses only a table of period $d$ and three translated masks with orders truncated below $l$. It can differ from the primes only on arcs where the offending high test was one. On each of the at most five residue intervals, fixing one residue shows that at most $(Q/d)2^{-(p(\log_2 Q)-p(l))}$ blocks can have that high test on. The translated quotient at that residue runs through every class modulo $Q/d$. Hence on every subinterval of $[d,Q)$ the signed discrepancy is at most
$$
 O\left(H^{\rho+o(1)} (Q/d)^{1-\lambda}\right)
       \le Q^\rho n^{-\delta}
$$
for some fixed $\delta>0$, since $\log(H/d)<(\epsilon/8)\log(Q/d)$. This contradicts (1) with a fixed $\gamma<\kappa<1$ chosen so $d\le Q^\gamma$. This proves (4).

For three ordinary windows of height-three turns plus the final payment, take boxes without wrapping since $v_j$ moves at speed at most one. Thus (4) applies to the turns and to $s+1$. In particular when $\rho=1$ each such digit list has **zero limiting density in every internal band**, yet needs unboundedly many one-runs there. The [first visible rank condition](GILBREATH-VISIBLE-MASKS.md) adds that the corresponding bits of $u-1$ must avoid the terminal list. These conditions leave sparse irregular lists available. **OPEN.** They neither rule out a dodge nor turn an arbitrary sign error into a loss on the physical winner.

**FINITE-EXACT illustration.** Run `python3 -B gilbreath_signed_mass.py` in this directory. The [checker](gilbreath_signed_mass.py) tests the common low-submask upper cover for every $B=4,8,16,32$, $D=1,2,4$ with $2D\le B$, dyadic $2\le Q\le B$, all date origins and endpoint and date offsets. There are 5,248 combinations with 316 wrapped dates. At $Q=64$, $d=2,4,8$ it takes every four different increasing origins from $0,\ldots,8$, three prescribed mask lists and all four choices of mask to suppress. The prescribed low table and these samples give 14,676 residue-interval bounds and 215,244 block comparisons. These are tests of the local counting and replacement steps only.
