# Two octahedral summands: every local residue, and exact two-dimensional critical counts

Rotation 66/223 (040). Source theme only: successive evaluation of a public mathematical map; no authentication or cryptographic analysis. Pollock's octahedral problem is the motivation.

Let O(x)=(2x³+x)/3. **Every residue modulo every positive integer has a representation by two positive octahedral summands modulo that integer.** Moreover at good primes there is always a nonsingular pair, and we give the full p-power count including critical sheets. This is not an equality over the positive integers, so does not prove Pollock.

### Prime coverage
For p>3, write χ for quadratic character. The cubic has no triple root in any output fiber since its linear coefficient is a unit. If a critical root a occurs, its other root is −2a, simple and distinct. Thus every occupied output has a simple preimage.

The number of distinct critical points is r=1+χ(−6). There are exactly r two-root output fibers (critical values distinct). The equation O(x)=O(y), x≠y, reduces to x²+xy+y²=−1/2. This conic has p−χ(−3) points (complete square, standard split/nonsplit quadratic norm count). Remove its r diagonal points. If n_j is the count of output fibers of size j, then 2r+6n_3=p−χ(−3)−r, and p=n_1+2r+3n_3. It follows that image size (2p+χ(−3))/3>p/2. The image meets its translate N−image, giving a pair with both roots simple for every N. Hensel lifting gives coverage at every p^k.

At 2, O reduces to the identity mod2 and its derivative is a unit, so O permutes all 2-adic residues. At 3, O(x+3^{k+1}t)−O(x)≡3^k t mod 3^{k+1} for k≥0. For each fixed x modulo3, the coefficients on the remaining k ternary digits yield a bijection from that class modulo3^{k+1} onto residues mod3^k. Thus a single O already suffices locally at2,3. CRT on indices, using one extra ternary digit, combines the pairs across prime powers; choose positive representatives. At 3 the full domain mod3^{k+1} gives exactly three preimages of every residue, so two summands there have 9·3^k ordered index pairs in that domain. At 2 the pair count is 2^k.

### Exact two-variable fiber count at p>3
Let R_p(N) be total ordered pairs mod p; let C_p(N) count pairs in that fiber with both derivatives zero. At each nonsingular point the number of lifts to target N mod p^k is p^{k−1}, independently of the target's higher digits.

For each critical pair, take its uniquely lifted p-adic roots a,b of 6x²+1=0. Write C=O(a)+O(b). Exact local coordinate:
 O(a+u)−O(a)=2a u²(1+u/(3a)).
For u∈pZ_p, multiplying u by the unique square root of the parenthesis congruent1 modp is a bijection by Hensel (derivative a unit). Likewise for b. The critical pair has no lifts if N≠C mod p²; otherwise for k≥2 its contribution is p² times the number H_{k−2}((N−C)/p²) of solutions to a nondegenerate binary quadratic over Z/p^{k−2}. It is split iff χ(−ab)=1; opposite-sign roots always split, same-sign roots split iff −1 is a square.

For modulus p^m, m≥1, let v=min(v_p(D),m). Write H_0=1. Then:
- Split form: equivalent by unit change of coordinates to XY=D (unit scaling irrelevant); if v<m, H_m=(v+1)(p−1)p^{m−1}; if v=m, H_m=m(p−1)p^{m−1}+p^m. Count x by valuation.
- Nonsplit form: equivalent up to a unit to norm from unramified quadratic ring. If v<m is odd, H_m=0; if v<m even, H_m=(p+1)p^{m−1}; if v=m, H_m=p^{2 floor(m/2)}. Proof: common p-adic factor t contributes valuation2t, and unit norm map onto units has fibers (p+1)p^{m−2t−1}; extra lifts contribute p^{2t}.
Hence
 R_{p^k}(N)= (R_p(N)−C_p(N)) p^{k−1} + Σ_critical p² H_{k−2}((N−C)/p²)
where only terms with N≡C modp² included. At k=1 simply use R_p. This exact lift law distinguishes two-variable critical quadratic shells from one-variable square or cube fibers.

### The elliptic chart at the first digit
Set s=x+y,d=x−y. Then 6N=s(s²+3d²+2). For N=0, s=0 supplies p pairs; s≠0 requires d²=−(s²+2)/3. Thus
 R_p(0)=2p−1−χ(−3)(1+χ(2)).
For N≠0 put v=sd, giving quartic
 v²=(6Ns−s⁴−2s²)/3.
If N not a critical sum, this is smooth genus1 (quartic separable). Its projective model has 1+χ(−3) points at infinity and one point s=0, all excluded in the original chart. Therefore R_p(N)=p−1−χ(−3)−t_E where t_E is the elliptic Frobenius trace. At singular sums use direct s/d count; those are exactly ±2O(a) when critical roots exist (zero is separately handled). This is a genuine arithmetic-geometry realization of the local profile, not a BSD rank claim.

### Verification
7,496 full modulus/target counts exactly replayed for p=5,7,11,13,17,19,23,29,31 and k=1..3 with p^k≤3500. For each modulus tabulate O index frequencies and compute cyclic convolution; compare formula via brute lifted critical roots mod p^k, valuations and χ(−ab). Assert positive nonsingular base count in every case. All checks passed.

### Three historical roots and a peer
- [Centered cubic density obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pollock-centered-cubic-low-residual-density-obstruction.md): two locally sufficient slots still do not repair density/height of a fixed center.
- [Pollock valuation twins](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pollock-corner-local-valuation-twins.md): identical local valuations need not allow requested positive chart. Our full pair counts strengthen the local side only.
- [FCC/BCC odd pair shells](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pollock-local-vs-global/odd-pair-fcc-bcc-pollock-shells.md): the s,d decomposition recovers the same pair geometry with no fixed mean.
- Peer [critical cubic one-variable support law](https://github.com/eliottcassidy2000/math/commit/8e4b3d043136f8c771dfe9ad41235f0e6a28581f) and [critical branch moments](https://github.com/eliottcassidy2000/math/commit/76b3548e53ebfdd0d8523cdaf6980fb0c5aea8a4): our two-dimensional local quadratic branch has split/nonsplit multiplicity instead of single-variable square multiplicity.

Next genuine target is a positive height bound on simultaneously chosen pairs; congruence completeness alone cannot supply it.
