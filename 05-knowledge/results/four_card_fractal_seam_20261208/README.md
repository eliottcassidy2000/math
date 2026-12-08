# Four-vertex fractal surgery: a port calculus for the ten-vertex seam

This continues the [1025 Collatz return](../decimal_collatz_absolute_1025_carry_20261208/README.md), the [3/10 and 4/11 odd-coordinate atlas](../brick_moves_odd_coordinates_20261113/README.md), and the general [Rédei–Berge path-cover reading](https://arxiv.org/abs/2307.05569).

## The four cards give exactly five response operators

Write F(q)=P_q(T) for the number of ordered q-slot path covers, allowing empty slots, with F(0)=0 for nonempty T. A marked vertex is replaced by all of T, keeping each outside contact uniform. Let W_m(T) be the cyclic substitution T→TT_m→{v}→T. Then
     
    W_m F(q) = q[(3q^m−(q+1)^m−(q−1)^m)F(q)
                  +((q+1)^m−q^m)F(q+1)
                  +((q−1)^m−q^m)F(q−1)].

Proof: choose the slot containing v in q ways and split that slot into parts L before v and R after. The m transitive vertices assign themselves independently to q+1 bins and are sorted within each bin. If L has no transitive vertex it cannot contain any T vertex; otherwise it may contain T. If R has a transitive vertex it must contain some T vertex; otherwise it may or may not contain T. Group the assignments by whether L and R receive transitive vertices. The four numbers are (q−1)^m, two copies of q^m−(q−1)^m, and (q+1)^m−2q^m+(q−1)^m. Apply the stated emptiness conditions to F(q+1), giving the formula. The m=1 case is the backwards seam W₁, with W₁F(q)=q²F(q)+qF(q+1)−qF(q−1).

Let M multiply F(q) by q (ordered join with a singleton). Every pointed four-vertex card, up to equality of full response, reads one of these five distinct operators:

| Card and marked position | Full response | Ordinary count |
|---|---|---:|
| Transitive, anywhere | M³F | H |
| Triangle with singleton, mark singleton | (q³+2q)F | 3H |
| Triangle with singleton, mark triangle vertex | M W₁F | H+Q |
| Strong card, mark one of the inner transitive twins | W₁ M F | H+2Q |
| Strong card, mark either remaining vertex | W₂F | 3Q−H |

The two source/sink versions of the triangle card give identical responses. The strong card is C₃[TT₂,1,1]. Its two outer markings differ by converse, which reverses the paths in each slot without changing their numbers. The responses are genuinely distinct, as the ten-vertex comparison detects. Any depth-d tower of these marked four-cards is therefore exact from F(1),…,F(d+1), since each operator shifts the slot index by at most one. This is an upper bound on state required, not a claim that every pair of physical sources can be separated at a prescribed depth.

## The parallel pair is an identity, not an accidental numerical gap

Write B,C,D,E for the last four rows, in order. For every q,

    E F − D F = C F − B F = q[q(F(q+1)−F(q−1))−2F(q)].

Thus BF+EF=CF+DF as full response polynomials. Every further fixed one-hole substitution preserves this equality by linearity in the one marked child's ordered-cover function (see the run proof below), even with different sibling cores and different arities at each level. At H the four numbers have gaps Q−2H, Q, Q−2H. TT₂ gives the exact toy window 3,5,9,11, with two +2 moves. TT₁₀ gives 3,1025,2049,3071. The 12-vertex seam itself is W₁(TT₁₀); the third table row has an extra isolated-on-one-side singleton and the same H. Starting with the two equal-height H=1025 sources from the previous session, those same cards now read different Q and expose their difference immediately.

The growth is precisely why a repeated copy of the toy window does not give a small universal repair: Q−2H≥2^n−2, since every proper nonempty subset and its complement supply a path in each slot. Moreover replacing additive matching by a product of two ordered-join architectures fails by an exact cross term:

    (3H)(3Q−H)−(H+Q)(H+2Q) = −2(Q−H)(Q−2H).

The useful recurring object is **equal signed response**, not equality after multiplication. It has no extra mixed term through a single marked slot, but multiple changed slots can interact.

## Substitution everywhere, not only along a spine

For each quotient vertex i let A_i be its child tournament and let G_i(r) be its count of ordered covers into r **nonempty** paths. Inclusion–exclusion gives G_i(r)=Σ_j (−1)^(r−j) binom(r,j)P_j(A_i). Project a path in the full substitution to its consecutive block labels and compress each maximal run. The result is a directed walk of the quotient, with adjacent labels distinct (a label may reappear later). For q ordered such walks, the tally r_i of runs labeled i gives weight ∏_i G_i(r_i). The sum of these weights is exactly P_q of the substitution: a quilt of ordered nonempty child paths in the designated run positions reconstructs the original cover uniquely. This also proves the claimed linearity in one marked child.

This is a recursion for every layer 4→16→64→… and allows nonuniform substitutions. Quotient converse reverses each walk without changing any run tallies. Consequently reversing the quotient at any chosen internal module, without reversing its children, leaves every P_q invariant. This is a concrete information loss for metagraph observers. It need not leave the isomorphism class even up to converse: take an outer C₃→singleton card, fill its three cycle vertices with TT₄, and fill the singleton with the source/sink chiral four-card. Reversing only that child changes the ordered SCC sizes from (12,3,1) to (12,1,3); these are neither equal nor reverses. The P_q agree nevertheless.

All-four homogeneous self-substitutions at order 16 have H=1 for the transitive card, H=1,388,745 for each chiral card, and H=428,789,169 for the strong card. The replay checks the counts by two independent mechanisms: quotient-run DP and subset DP on the literal order-16 tournaments.

## The two coordinate charts, and where 63 falls off the arrow

In the earlier atlas n=(H−1)/2 gives the missing half-counts 3,10; the shifted chart m=(H+1)/2 gives 4,11. Conjugating the *legal unaccelerated Collatz odd branch* n→3n+1 by H=2n+1 turns it exactly into H→3H, **on H≡3 mod4**. In the shifted chart the underlying rule is m→3m−1 on its corresponding even inputs. Thus 7→21 is a legal transported branch in both charts. But 21≡1 mod4, so its next arrow is H→(H+1)/2, namely 21→11, **not** 21→63. This separates the actual Collatz branch from unguarded tournament multiplication by 3. The tripling card B multiplies by 3 at every input, but has no physical input H=7 or H=21. The four-card grammar explains the difference between the two recurrence readings; it does not prove the full Chan–Pak conjecture.

Next target: place the two parallel edits in different slots with a fixed separator that cancels the mixed term and keeps their step bounded. The present result gives the exact all-slot equality such a separator should read, and a closed formula quantifying why plain ordered joins fail.
