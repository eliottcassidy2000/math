# Exact anchored Vandermonde sum price at arbitrary order

Extend the [prime-power spacing law](https://github.com/eliottcassidy2000/math/commit/8df7ed1208bc9e05c75ec81c5897e697969d33c1). Let n≥3, one node be fixed at zero, and prescribe the exact sum S∈Z_p of n distinct p-adic nodes. Let W₀ be the unconstrained minimum v_p(V) of their Vandermonde. To compute W₀, at each modulus p^j split n occupancies as evenly as possible and sum the resulting collision counts across the levels. Write S₀=n(n−1)/2.

The extra valuation above W₀ is exactly:
- If p divides n, put h=v_p(n). The extra cost is h−min(h,v_p(S−S₀)).
- If p does not divide n and n is not p^H−1 for any H≥1, the extra cost is zero.
- If n=p^H−1, the extra cost is one when S≡binom(p^H,2) mod p^H, and zero otherwise.

This gives an order-independent local spacing test for the curvature problem: in the ordinary coprime sector an exact sum cannot itself force a spacing penalty. The one exception owes its cost to insisting on the anchor, not to a Taylor expansion.

## Baseline facts

At level j, the occupancies in a minimum configuration are all floor(n/p^j) or ceil(n/p^j), by discrete convexity of the pair count. Consecutive residues realize simultaneous minima. More generally, giving each residue class its prescribed size and refining each class as evenly as possible preserves global balance in the next level provided child counts are the global floor or ceiling. When the parent counts are globally balanced, its own equal-as-possible refinement always has that property. Translating an entire residue class within itself preserves all finer collision counts, since it permutes that class's subresidues. If that class does not contain the anchor and its size is a p-adic unit, it can therefore absorb any desired change in the sum divisible by its level's modulus.

## p divides n

Let n=p^h m with p∤m. At every level j≤h, attaining the level minimum forces S≡S₀ mod p^j. The stated lower bound follows since each failed level costs at least one.

To attain it if S≠S₀ mod p^h, at depth h move one occupancy from residue a to b, with b−a≡S−S₀. All other classes still have m nodes, and a,b have m−1,m+1. This pays exactly one at each affected level j≤h. For every deeper level h+ell, a consecutive list of m−1, m or m+1 children inside each h-class gives occupancies equal to the global floor or ceiling of m/p^ell: m is not divisible by p^ell, so all three choices lie between the same consecutive multiples of p^ell. Thus deeper levels cost nothing. When p^h≥3, take b=0, so the anchor class remains inhabited, and choose any third, nonanchor class. Its size m is a unit and lets us fix the full sum by translation. If S≡S₀ mod p^h, start balanced and use any nonanchor h-class instead.

The remaining case p^h=2 has m odd (and m≥3 since n≥3). If the low bit differs, the two parity counts become m+1,m−1, both even. At level two each parity splits equally; the sum mod 4 equals the even-class count mod 4. Swapping which parity gets m+1 therefore chooses either even residue. At depth two there are two classes of odd size (one of (m+1)/2 and (m−1)/2 is odd), so a nonanchor unit class absorbs every finer digit. This realizes the same bound.

## p does not divide n

If n<p, ask for n−1 distinct residues of 1,…,p−1 with the prescribed sum mod p. For 2≤n−1≤p−3 their possible integer sums form an interval of length (n−1)(p−n)+1≥p: start at the lowest combination and increment a selected entry whenever it can move one step without collision until the largest combination is reached. Thus all residues occur. At n=p−1 the only prohibited residue is the sum of the complete system. Once the residue is chosen, change all finer digits using an occupied nonanchor singleton.

For n≥p, construct balanced occupancies digit by digit while respecting the target sum. At level j, stop if any nonanchor class has unit size, extend it and the other classes in a balanced way, then translate that class to realize all remaining sum digits. If there is no such class, the anchor class has unit size (the total is a unit) and all nonanchor classes have size divisible by p. Their balanced splits are uniform in the next digit. As long as the anchor class has size ≥p, all its child classes are occupied, preserving the anchor. Its high-occupancy child labels may be translated by a residue mod p, changing the next sum digit by a unit multiple, since the parent size mod p is nonzero. This sets the next digit and continues the procedure.

If the anchor size falls below p before reaching a nonanchor unit class, every other occupied class has size divisible by p, and at least one exists since n≥p. All class occupancies differ by at most one, so the anchor has size p−1 and every other class has size p. This forces n=p^{j+1}−1. Thus outside that family the digit procedure always succeeds (at the latest when all occupied classes become singleton).

In the exceptional family n=p^H−1, any globally balanced tuple has each residue mod p^H once except a single missing nonzero residue a. Its sum therefore avoids exactly the complete-system sum modulo p^H, and all the other residues are attainable with no cost. For the missing target, let a=p^(H−1). Transfer one occupied nonanchor residue c to b=c+a, where b is already occupied, then split the duplicate at level H+1. If H≥2 take c=1; if H=1 take c=−a, b=0. The transfer is within one (H−1)-class and adds exactly one collision at depth H, while correcting the sum mod p^H. If n≥4 a nonanchor singleton chooses the rest of the sum digits. When n=3,p=2,H=2, the two optimal choices {0,3,7} and {0,1,5} give both required residues mod 8 and produce the correct fineness after changing a nonanchor by a multiple of 8. This proves the exception exactly.

These arguments are for local p-adic node coordinates; requiring an entire integer factor-difference grid to have square entries is a separate restriction.
