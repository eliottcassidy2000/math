# Signed doubling at 3 and 11: exact moves, and where they stop

**Scope.** The [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) remains open. This note classifies two actual signed-doubling move sets, exhibits the neutral handoff at 23 and its surviving infinite branch, and gives a precise induction objective that would prove the conjecture. It does not assume a scalar doubling op. Inherited inputs are the [level-11 side computation](https://github.com/eliottcassidy2000/math/commit/81bb6eb15733af0e26bed4083c7155a62a4d0a02), [the one-apex word recurrence](../session256_chan_pak_triples_20261111/SYNTHESIS.md), [the binary suffix decoder](../chanpak_collatz_exact_addresses_20261114/BINARY_SUFFIX_DECODER.md), [ordinary cut spectroscopy](../chanpak_matching_folds_branching_20261122/ONE-APEX.md), and the [structural exclusion of 7 and 21](../chanpak_gap_cubical_geometry_20261122/SEVENFOLD.md). For the odd-cycle packing identity see [Grinberg–Stanley](https://arxiv.org/abs/2307.05569).

## 1. Two genuinely opposite moves

Use a transitive chain plus an apex whose wins are marked by 1 and losses by 0 in chain order. The canonical nontransitive word starts in 1 and ends in 0 (leading zeros and trailing ones can be stripped as source/sink padding). In the contact word \(w\) let \(H\) be the count, \(P\) its binary integer, \(e\) its last bit, and put \(B=H-P+e\). The inherited recurrence is
\[
 0:(H,P,e)\to(H+P+e,2P,0),\qquad
 1:(H,P,e)\to(H,2P+1,1).
\]
One proof: appending the new final zero makes one possible last endpoint for an odd cycle through the apex; its contributions from earlier ones at distance \(d\) are \(2^{d-1}\), except \(d=1\) gives 2. This follows by choosing an even subset of intermediate vertices. Odd cycles cannot be disjoint since all use the apex. Appending a 1 makes no new last endpoint.

In the \(B\) coordinate, appending 0 preserves \(B\), and appending 1 subtracts \(P+e\). After the first nonzero bit \(B=1\). The second one, following \(j\) zeros, subtracts \(2^j+[j=0]\); any third one causes a further positive drop. Thus:
- \(B=1\) iff the effective word has one 1.
- \(B=-1\) iff the effective word has two ones separated by at most one zero.
- Appending 0 to a reduced word gives \(H'=2H-B\).

Write the nonempty zero suffix length as \(k\ge1\). The three signed rails are therefore
\[
  H(10^k)=2^k+1\ \text{with child }2H-1;\qquad
  H(110^k)=3\cdot2^k-1,\quad H(1010^k)=5\cdot2^k-1\ \text{with child }2H+1 .
\]
In particular **3 uses the minus sign** and gives 5; **11 uses the plus sign** and gives 23. Their failed signs give 7 and 21 respectively. The gaps are not undefined operations of the graph; rather the arithmetic opposite steps cannot be achieved by this architecture. The two rail intersections are **5 and 9 only**, since \(k_0 2^b-2^a=2\), \(k_0=3,5\), forces \(b=1\) and yields \(2^a=4,8\). At 5 the neutral flip \(100\leftrightarrow110\) and common append-0 give 9 and 11; at 9 the flip \(1000\leftrightarrow1010\) gives 17 and 19.

**The result is unchanged by arbitrary exterior growth, not merely repeated zeros.** For reduced \(w\) with \(e=0\) and appended suffix \(s\), define \(C(s)=\sum_{s_i=0}2^{i-1}\) using \(i=1\) for its first position. The recurrence yields
\[
 H(ws)-H(w)=P(w)C(s)+H(s)-1.
\]
For \(H(w)>1\), a signed double needs a gain \(H(w)\pm1\le P(w)+2\) because \(B\le1\). If \(C\ge2\) this is impossible when \(P>2\); when \(P=2\) the only remaining case \(C=2\) requires \(s=10\,1^j\), with \(H(s)=3\), and also overshoots. Thus all active suffixes are append-0 plus irrelevant ones. Reverse complement gives the same claim for left-only growth. If a new prefix has a 1 and the new suffix has a 0, their cross-inversion alone contributes at least \(2^{|w|}\), plus positive additional pairs with the core. Since \(H(w)<2^{|w|}\), this overshoots both gains. Hence arbitrary exterior strings still give only those three rails and only those two dual-sign junctions. Interior insertions are a distinct operation.

## 2. Internal insertion: complete classification for the rectangular words

Take \(w=1^a0^b\), \(a,b\ge1\). It has
\[
 H=(2^a-1)(2^b-1)+2.
\]
One may insert one vertex anywhere in the transitive chain, with either apex contact. Inserting a 1 before the zero block just extends the ones block; its signed offset from \(2H\) is \(2^b-3\). Inserting after all zeros does nothing; reverse complement handles the corresponding 0-insertions. It remains to put a 1 after \(k\) zeros where \(1\le k<b\). The recurrence gives
\[
 H_{\text{new}}-2H
  =2^{b-k}-(2^a-1)(2^k-1)-2 .
\]
This gives an all-order classification:

| Desired child | Exactly when a rectangle supports it |
|---|---|
| \(2H-1\) | \(a=1\), or \(b=1\), or \(|a-b|=1\) |
| \(2H+1\) | \(a=2\), or \(b=2\), or \((a,b)=(1,3),(3,1)\) |

For minus at an interior position, \(2^{b-k}=(2^a-1)(2^k-1)+1\). If \(a,k\ge2\) the right side has valuation exactly one and exceeds 2. For \(a=1\) it gives \(b=2k\); for \(k=1\) it gives \(b=a+1\). For plus the right side instead adds 3. If \(a,k\ge3\) it has valuation two and exceeds 4; if either is two it equals three times a power of two. If one is one it is a power of two only when both are one, giving \(b=3\). The table follows, including the exterior cases.

Even allowing different rectangular representations of the same parent, **both signs occur only at \(H=5,9,23\)**. Indeed the plus parents are \(3\cdot2^t-1\) and 9; the minus parents are \(2^a+1\) and \(s_a=(2^a-1)(2^{a+1}-1)+2\). The powers-of-two-vs-three intersection is only 5, as in §1. For the near-balanced family \(s_a\), \(s_1=5,s_2=23\), and for \(a\ge3\),
\[
 s_a+1=2\cdot 2^{2a}-3\cdot2^a+4\equiv4\pmod8.
\]
Consequently \(s_a=3\cdot2^t-1\) would force \(t=2\) and \(s_a=11\), impossible for \(a\ge3\).

**The 23 junction is an actual common-port re-encoding.** The words \(1^a0\,0^a\) and \(1^a1\,0^a\) differ in one apex arc and both have count \(s_a\). Insert the same new bit 1 immediately after the marked bit on each side. The two results have counts
\[
 2s_a-1,\qquad 2s_a+(2^a-3).
\]
Thus the first true branch survives unbounded growth. At \(a=2\) the other branch is exactly \(+1\): \(11000\leftrightarrow11100\) both have 23, and the common insertion gives \(110100,111100\) with **45 and 47**. Beyond this junction the needed correction on the second board is \(4-2^a\), a growing even correction of known sign. An all-height rectangular extension cannot supply it (except the classified small parents); finding a new representation or a second interior seam is the next usable target.


### Stronger: no number of old-arc-preserving insertions fixes the plus branch on this rail

For \(a\ge3\) set \(Z=2^a\), start at \(w=1^a0^{a+1}\), and target \(2s_a+1=4Z^2-6Z+7\). At most two effective insertions are possible: a reduced word of length \(n\) has count \(>2^{n-2}\), from the inversion joining its first to its last bit. With three insertions the length is \(2a+4\) and this lower bound already exceeds the target. The table excludes one insertion.

For two insertions: if both lie between the second old 1 and the penultimate old 0, the four pairs between the first two 1s and last two 0s, whose total weight was \(9 Z^2/8\), are multiplied by 4, overshooting the target. Hence at least one is at an extreme. A new 1 among the first two 1s or a new 0 among the last two 0s already overshoots by enlarging a rectangle block: the single-insertion offsets from \(2s_a\) are \(2Z-3\) and \(Z-3\). Leading zeros and trailing ones can be discarded if inert; if made effective by a further outer 1 or 0, that outer vertex is already an overshooting enlargement. We are left with inserting 0 between the first two 1s or 1 between the last two 0s. Up to reverse complement, the intermediate word has the form \(1^A0^B10\), with \((X,Y)=(2^A,2^B)=(Z,Z)\) or \((2Z,Z/2)\).

There are six kinds of active second insertion. Enlarging the initial ones, the middle zeros, the final singleton one, or the final singleton zero gives respectively
\[
6XY-2X-3Y+5,\quad6XY-X-6Y+5,\quad
5XY-X-5Y+7,\quad7XY-X-7Y+7.
\]
All exceed the target. A 1 strictly inside the middle zeros gives, for \(K=2^k\le Y/2\), the count
\[
6XY-X-6Y+5-(X-1)K+3Y/K\ \ge\ \tfrac{11}{2}XY-X-\tfrac{11}{2}Y+4.
\]
A 0 strictly inside the initial ones gives for \(K\le X/2\)
\[
6XY-2X-3Y+5-3KY+K+X/K\ \ge\ \tfrac92XY-2X-3Y+4.
\]
Again both exceed \(4Z^2-6Z+7\) for the two pairs and \(Z\ge8\). These formulas are direct applications of the same word recurrence; endpoint choices are covered by the four enlargements. Therefore **even arbitrary insertions preserving the old rectangular word cannot hit the plus child on this infinite rail**. The reverse-complement rectangle has the same obstruction. A new core orientation, or an added vertex outside this transitive-chain class, is indispensable for this specific route.


## 2b. An actual re-encoding after 23, and its next failure

The 107-path parent shows exactly why the preceding theorem has to say “preserving the old rectangular word.” The nonrectangular word \(10010010\) has the **same** count 107; inserting one middle zero gives \(100100010\), with 215 paths. This is not an isolated plus operation: with \(v\ge1\), the word \(1001\,0^v\,10\) has \(27\cdot2^v-1\) paths, and adding a zero to that middle gap gives \(2H+1\) at every scale. To check by the general recurrence, if \(k\ge1\),
\[
H(u0^kv)=P(u)[1+C(v)]2^k+B(u)+H(v)-1
\]
where \(C(v)=\sum_{v_i=0}2^{i-1}\) and \(B\) is from §1. With \(u=1001\), \(v=10\), the coefficient is \(9(1+2)=27\) and the constant is \((-3)+3-1=-1\). The balanced rail \(s_a\) meets this new plus rail only at 107 for \(a\ge3\): the valuation \(v_2(s_a+1)=2\) forces the gap width two, and \(s_a\) strictly increases.

There is an exact next finite barrier. The child 935 of the next rectangular parent 467 is itself one-apex, e.g. \(10100110010\), but **no** one-apex representation of 935 deletes one spine vertex to a one-apex representation of 467 with the same apex. Indeed the inequalities \(2^{n-2}<H<2^n\) give just two possible reduced widths; the replay enumerates them, then tries every single deletion. Irrelevant padding does not evade the test: deleting padding leaves the same count, and other deletions are represented on the reduced word. The same finite test finds no such single deletion at \(1955\to3911\); at \(8003\to16007\) there is no one-apex target at all. These are restrictions on this marked operation only. In fact I found two literal **eight-vertex** presentations of 467 that do take the two signs with one new vertex, after leaving the feedback-one class:

| Old outgoing row masks | New vertex out-mask, same labels | New count |
|---|---:|---:|
| \((92,17,154,34,104,135,46,91)\) | 127 (loses only to vertex 7) | 933 |
| \((186,124,73,112,132,148,49,78)\) | 16 (beats only vertex 4) | 935 |

The named masks are replayed by direct subset DP independently of the word recurrence. This is a positive switch of architecture at a prescribed height, not a uniform lift. The 107 example proves that a different source word can work, and the 467 test proves that this alone does not close the induction.

## 3. What the three primes do and do not certify

On the old level-11 model \(y^2+y=x^3-x^2-10x-20\), count affine points directly and set \(a_p=p-\#E_{\rm aff}(\mathbb F_p)\) in this Weierstrass chart. This agrees with the usual signed local coefficient here, with the nodal affine point included at 11. Then \(a_2=-2,\ a_3=-1,\ a_{11}=+1\). The 2-place does not give an odd output. The places 3 and 11 give the two old \(2p-a_p\) labels, but the same exact point-count rule at 5 and 23 gives **9 and 47**, attained counts on the rails. Both signs therefore occur at attainable outputs too, and the newform does not select the illegal branch. It tells us which arithmetic readout to test, while the rectangle theorem explains a physically restricted route.

The known [binary-product counting bound](../feedback_word_hamilton_spectrum_20261020/BINARY_PRODUCT_DENSITY.md) means that moving only one apex on a transitive chain cannot prove Chan–Pak even with unrestricted re-encoding. Among odd heights up to \(X\), the distinct one-apex counts take at most \(\log 2\) of the positions asymptotically. The mechanism matches the signed-address work here: with \(n=|w|\) and \(Z\) the binary integer of the reverse complement, the pair sum gives \(H/2^n=(P/2^n)(Z/2^n)+O(n2^{-n})\). The two ends become independent uniforms on \([1/2,1]\). Dividing word counts by reverse-complement and integrating across the only two possible target widths gives the \(\log2\) ceiling. This is an inherited restriction, not a new estimate and not a claim that a positive proportion of all odd integers is missing from general tournaments. The first odd witness requiring a different architecture is 13 (apart from the genuine hole at 7). It has a five-vertex witness with outgoing masks \((18,8,3,5,14)\).

## 4. The exact induction that would finish it

Every odd \(N>1\) has a unique odd parent in the pair of maps \(h\mapsto2h\pm1\). If \(N\equiv1\bmod4\) use the minus sign, otherwise use the plus sign. The missing parents 7 and 21 can be bypassed with four literal seeds **13, 15, 41, 43**; \(15\) is the one-apex word \(10010\), and \(41,43\) have six-vertex masks \((48,33,3,7,14,28)\), \((48,41,3,5,14,28)\). The first failed branches from 3 and 11 are precisely the two genuine gaps; use the legal branches to reach 5 and 23. Small 1, 5 and 9 have both needed next steps as above (the 1-minus branch is the same seed).

Thus it suffices to prove that for every attainable odd parent \(h\ge13\) other than 21, and for either sign, there exists a marked presentation or finite controlled re-encoding with a legal continuation to that child. This is a reduction and a constructive specification, not a proof that such a selector exists. The two newly classified move sets cannot be this selector. The most concrete route forward is a composable marked interface for the new 467 witnesses, or the complementary \(4-2^a\) correction in the \(s_a\) family, using a second seam that is not an old-arc-preserving transitive insertion, while retaining the shared numerical parent \(s_a\). Run `python replay.py` for the finite controls and named witnesses.
