# Unbounded Hamilton barriers in the fixed two-apex contact chart

Keep the transitive shore and the arc x→y fixed. A move changes one contact between x or y and a shore vertex. Encode a shore vertex by 0,1,2,3, the bit mask of which apex beats it (x is bit 0). For every m≥2, the strong board

    W = 3^m 1 0^m

on 2m+3 vertices is a strict local Hamilton-path maximum in this chart, but not a global maximum. The exact minimum height sacrifice to reach *any* strictly higher board in the chart is

    D = 4^m − 3·2^m + 4.

Change the central 1 to 2 using either of the two one-contact routes, via 0 or 3. Each intermediate loses D; the final board gains 2^(m+1)−2 over W. All four boards are strong: the nonempty 3-block is reached by both apices, the 0-block reaches both apices, and the chain joins those blocks through the center. This is **not** an ambient metagraph trap: reversing the fixed x→y edge gives a board isomorphic to the higher one by swapping the apex names.

At the first family member m=2, the 145 board pays 8 at either first contact and rises to 151. Its signed 0→1 derivative rows are (24,12,8,−36,−64) and (64,36,−8,−12,−24): each row is already strictly decreasing. Thus failure of monotone derivative ordering within one row is not necessary. The central crossing interaction measured along the two actual flips is 22. The absolute first strict nonglobal contact trap is one order earlier, at order six: words 3310 and its converse marking 3320 with the corresponding isolated bit changed (explicit masks below). All strong charts up through order five were checked and have no strict nonglobal local peak.

## Finite local certificate for the coefficients

For each of the two apex orders p,q, assign each shore vertex to one of the three increasing runs R₀,R₁,R₂ in R₀,p,R₁,q,R₂. An occupied R₀ must end at a vertex beating p. An occupied R₁ must start at a vertex beaten by p and end at a vertex beating q; if R₁ is empty require p→q. An occupied R₂ must start at a vertex beaten by q. Empty exterior runs are free.

On a uniform block of length a, specify the subset U of runs it hits. The endpoint checks only depend on U and the block letter: for a given run use the letter of its first or last occupied block. The weight is the surjection count S(a,|U|)|U|! = Σ_(j=0)^|U| (−1)^(|U|−j) binom(|U|,j) j^a, with 0^0=1. Singleton blocks hit exactly one run. This gives the following little coefficient replay, without symbolic differentiation or fitting finite H samples:

1. Enumerate the two apex orders and every run subset in each block; keep assignments passing the four endpoint checks above.
2. Expand each chosen block's surjection count by the signed binomial formula. Collect by the bases for the length variables.
3. For the x-contact in the first 3-block, compare words 3^a 2 3^b 1 0^m and 3^a 3 3^b 1 0^m. Replace each triple base (u,v,w) by (uw,vw) with extra coefficient w because m=a+b+1.
4. For the x-contact in the last 0-block, compare 3^m 1 0^a 1 0^b and 3^m 1 0^a 0 0^b. Replace bases (u,v,w) by (uv,uw) with extra coefficient u. For the center compare 3^m j 0^m for j=0,2 against j=1; multiply the two bases together.

The two side increments Δ_A,Δ_B below are sums of c u^a v^b over the listed (u,v;c). Reverse the chain, take converse and swap x,y to fix W and interchange the two contact rows; no further side case is needed.

    A: (0,1;-4) (0,2;8) (1,0;-2) (1,2;10) (2,0;2) (2,1;6) (2,3;-4) (2,4;-32) (3,2;-2) (3,6;18) (4,2;-8) (4,6;20) (6,4;8) (6,9;-18)
    B: (0,1;-3) (0,2;2) (1,0;-4) (1,2;8) (2,0;4) (2,1;11) (2,3;-4) (2,4;-10) (3,2;-4) (4,2;-30) (4,6;8) (6,3;12) (6,4;20) (9,6;-18)

The center loss and gain are the one-variable columns with (base;coefficient):
    via 0: (1;−4) (2;3) (4;−1)
    finish at 2: (1;−2) (2;2).

## Side increments are always worse than the center loss

For a,b≥1, in −Δ_A compare the negative large terms with the positive term 18·6^a·9^b. Their ratios sum to
    (1/2)^a(2/3)^b + (10/9)(2/3)^(a+b) + (4/9)(4/9)^b .
This is less than 7/10 except at a=b=1; it suffices to check (2,1) and (1,2) by monotonicity. The remaining negative terms 10·2^b and 6·2^a are both paid by 32·2^a·4^b. The reserved 3/10 of the dominant term already exceeds 4^m. At a=b=1 the actual loss is 300.

In −Δ_B the corresponding dominant term is 18·9^a·6^b. The three negative ratios are at most 16/81, 2/9 and 40/81, using a,b≥1. The reserve 7/81 of the dominant term exceeds 4^m, and 30·4^a·2^b pays the remaining 8·2^b and 11·2^a.

When one exponent is zero, set the other to s=m−1≥1. The four simplified increments are
    Δ_A(0,s) = 2 + 8·2^s − 4·3^s − 24·4^s + 38·6^s − 18·9^s
    Δ_A(s,0) = 8 − 28·2^s + 16·3^s + 12·4^s − 10·6^s
    Δ_B(0,s) = 8 − 24·2^s + 8·3^s + 10·4^s − 10·6^s
    Δ_B(s,0) = 4 + 2^s − 4·3^s − 22·4^s + 32·6^s − 18·9^s.
For the first and fourth lines, at s≥2 the largest negative term absorbs the whole positive 6^s term and the remaining 4^s loss exceeds 4^(s+1). For the second line with s≥3, 16·3^s +16·4^s <10·6^s; for the third with s≥2, 8·3^s +14·4^s<10·6^s. Thus those lines also lose more than 4^(s+1) on their stated ranges. Direct checks at s=1 give losses 24,12,36,64; the second line at s=2 loses 128. These all beat D. The first move must therefore lose at least D, and the center route attains it.

## Independent checks

Literal subset/terminal DP checked all 90 contact flips in the displayed families at m=2–6. The base heights were 145,1729,20449,227233,2369665; the center losses were 8,44,212,932,3908.

For the finite first-onset census take the x-row as the low L mask bits in shore order and the y-row as the next L. Full directed reachability followed by literal Hamilton DFS enumerated every chart at orders 3–7. Strong class-presentation counts are 1,6,29,128,540; strict nonglobal contact peak counts are 0,0,0,2,1. At order six masks 53 and 83 have H=43; 53→49→51 has heights 43,41,45 and its converse yields the other route. The census is on named charts, not isomorphism classes.

Archive lenses: [S191 four-letter register](https://github.com/eliottcassidy2000/math/blob/3fbac8dfe841b49adaca7cf2f8b0f1ff2c73e865/05-knowledge/results/session191_tournament_growth_20261104/two_apex/TWO_APEX.md#L9-L31) fixes the two marked directions; [S194 periodic counters](https://github.com/eliottcassidy2000/math/blob/3fbac8dfe841b49adaca7cf2f8b0f1ff2c73e865/session194/two-apex/PROOF.md#L9-L28) warns against compressing the response to its leading exponential; [the strong single-seam repair](https://github.com/eliottcassidy2000/math/blob/3fbac8dfe841b49adaca7cf2f8b0f1ff2c73e865/research/chan-pak-strong-two-apex-single-seam-all-splits.md#L8-L23) retains the marked boundary rather than a scalar product. Here even monotonicity inside each individual contact row does not prevent a two-row barrier.
