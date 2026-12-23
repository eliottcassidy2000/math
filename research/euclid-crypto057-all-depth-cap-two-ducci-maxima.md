# All-depth cap-two cyclic inverse maxima: sharp exponent and eventual periodic maximizers

Rotation 83/223 (057). Source theme only: a structured exceptional family versus generic counting. No cryptographic code or decoding analysis. We extend the cap-two cyclic inverse-fiber formula from the archive to an all-depth extremum and exact dyadic formulas. At previous rotation 056 depth2 maximum grew Θ(2^(2n/3)); here the entire staircase of exponents is established.

Let D(x)_i=|x_i−x_(i+1)| on cyclic rows x∈{0,1,2}^n, and L=I+shift over F2. Fix depth t≥1, length n, put a=t+1 and e=2^v₂(n), k=min(t,e).

## Exact fibers revisited
Write x_i=p_i+2h_i with parity p and hot bits h permitted only at p_i=0. Parity after t is L^t p. The hot bit at depth t can only be nonzero if its entire length-(t+1) initial interval has p=0. Induction: a hot parent has all-even interval, other parent adds exactly one extreme initial site with parity coefficient1; if odd it forces parent parity odd and no hot output. Along each all-even initial interval the hot evolution is ordinary binary L^t. Cutting at any one of p, each zero run of length ℓ has independent output hot rank max(ℓ−t,0), so free kernel dimension min(ℓ,t). This is the old [cyclic marked parity fiber theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cyclic-cap-two-marked-parity-fibers.md), restated for the optimization. For p=0 no cut, cyclic binary kernel dimension k.

For EVERY t, binary output maximizes within any given final parity coset: high output zero is always admissible, whereas nonzero hot output only removes initial parity choices from the sum, each contributing same power of2 if compatible. Define weight
    W_t(p)=Σ_zero runs min(ℓ,t) for p≠0, and W_t(0)=k.
Then fiber over binary row z is exactly
    F_t(z)=Σ_{p:L^t p=z} 2^W_t(p).

## Sharp exponential growth at any fixed t
Each block of one1 followed by ℓ zeros pays min(ℓ,t)≤t(ℓ+1)/(t+1), equality iff ℓ=t. Thus W≤floor(tn/(t+1)) for p≠0. Bound attained by as many 1 0^t blocks as fit plus one short residual block (or one extra1 when remainder1). Since each parity coset contains 2^k≤2^t words, and p=0 contributes 2^k, we obtain
    2^floor(tn/(t+1)) ≤ M_t(n) ≤ 2^k·2^max(k,floor(tn/(t+1))),
where M_t(n) max integer fiber. In particular for fixed t,
    lim_{n→∞} (log₂ M_t(n))/n = t/(t+1).
The all-depth sequence of concentration exponents is exactly 1/2,2/3,3/4,4/5,... . No prime occurrence assumption.

## Exact eventual maximizer for cyclic length divisible by a=t+1
Call p perfect if it repeats 1 0^t around ring (a shifts). Write m=n/a and M=tm. Let q be smallest dyadic power≥k; q divides n, kernel parity words are q-periodic (L^q=I+shift^q and L^k kills them). The theorem:
- If a is not a power of2, for every sufficiently large multiple n of a, maximizing integer outputs are exactly the a distinct rotated binary rows obtained from perfect p. M_t(n)∼2^M.
- If a is a power of2, for every sufficiently large multiple n of a, unique maximizing integer output is allones, and its value is EXACTLY
    M_t(n) = ((2^m+1)^a−(2^m−1)^a)/2 ∼ a·2^M.
A crude fully explicit sufficient n is n>4a³(t+2). This bound is not intended sharp.

Proof of eventual assertion: Fix C=t+2. Near-perfect means W≥M−C. The total deficit from ideal blocks, multiplied by a, is exactly Σ[ t(ℓ+1)−a min(ℓ,t) ]. Each bad ℓ≠t costs≥1; total bad blocks≤a C and total bad sites≤2a² C (block length ≤a+penalty/t). For two near-perfect parity words in the same coset, their difference is q-periodic. Outside union of bad blocks (≤4a² C sites, ≤2a C intervals), they both follow their own perfect phase, with some common uninterrupted interval of length at least lcm(a,q) if n>4a³ C. On such interval, the XOR of the two periodic singleton patterns agrees with the q-periodic difference. Agreement on one joint period forces equality as periodic words. If phases same, difference zero globally. Otherwise difference has fundamental period a, except opposing positions at even a where it is a/2. For a not power2, neither nontrivial period divides dyadic q; hence at most one near-perfect in any coset. Perfect words land in distinct cosets, so a coset without one has at most one weight≤2^(M−1) and remaining far weights total ≤2^t·2^(M−C−1)<2^(M−2). Cannot beat a perfect coset; rotations tie. For a power2, q-periodic difference between distinct near-perfects corresponds to a length-a word of weight2 (q=a if t≥2 and n multiple a; for t=1 q=1 but lift to length2 same conclusion). Translate one word to zero. Other differences are weight2, pairwise intersecting as unordered pairs because their mutual distance also2. Pairwise intersecting edges form a star or triangle, so at most a−1 plus zero for a≥4; for a2 at most2 directly. Thus at most a near-perfect contributors, with total≤a·2^(M−1) if no perfect; far contributions small as above. All perfect words share allones target (sum on length-a period), which therefore wins. In that coset, parity words are precisely odd-weight a-periodic words: the kernel contains all even-weight period-a words (dimension a−1=t) and hence equals them. Zero runs are ≤t, so W=(a−j)m for block weight j odd. Summation gives displayed difference of binomial powers. In both cases a nonbinary output cannot tie: each perfect word has zero eligible hot positions, hence any nonzero hot target loses its full 2^M contribution compared to binary.

For nondyadic a, exact eventual maximum also has a fixed finite exponential expression: enumerate the 2^k kernel words on q positions, XOR with one perfect word on W=lcm(a,q), and for each resulting nonzero block compute reward w on its cyclic zero runs. Sum 2^((n/W)w). This uses only a bounded period, not full ring length, for fixed t2-adic stratum.

## Replay and finite exceptions
Exact enumeration of all binary parity seeds for t1..9, n≤20 multiples of a using formula F_t; compare all final binary fibers. All tested dyadic a have perfect output as max, including t3 n4/8/12/16 values40,272,2080,16448 and t7 n8/16 values3280,192032. Nondyadic small exceptions demonstrate why the eventual theorem needs a qualifier:
- t4,n20 max137361 versus perfect fiber76304.
- t5,n12 max2481 versus perfect2148.
All other tested cases agree with perfect maximum. The proof does not assert smaller threshold or all lengths. Depth3 special formula simplifies to 4·2^(3n/4)+4·2^(n/4).

## Archive and peer bridge
- [Cyclic cap-two marked parity fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cyclic-cap-two-marked-parity-fibers.md): previous exact row fiber, now optimized globally.
- [Cap-two sparse clock all-iterate fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-two-sparse-clock-all-iterate-fibers.md): open moving-boundary rank count, contrasts cyclic kernel.
- [Disjoint cones forced by varying even runs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-two-disjoint-cone-forced-even-runs.md): the zero-run geometry is literally dependency-cone eligibility, now paying min(ℓ,t).
- Peer [absorbing midpoint/binary periodic clock](https://github.com/eliottcassidy2000/math/commit/e4913f7317e65c5d34aff29155c9bb39cffa78da) preserves exact repeated-root periods; here that dyadic kernel creates the exceptional factor a when a=t+1 is dyadic.

This is a deterministic cap-two cyclic inverse-fiber theorem, not Gilbreath on actual prime gaps. The open problem remains actual prime adjacency and unbounded magnitudes.
