# A 27-marked return to 5 has an exact even-run surcharge

Replace the mod-9 bank in the [joint 5/9 route](https://github.com/eliottcassidy2000/math/blob/6ffe44a4aac2ca28f1ee8135e1c18814018a0aa8/research/collatz-mod-five-nine-joint-seam-clock.md) by mod 27. Keep labels M=4n+s on the rail s=±1. Let F be an odd-to-odd hop whose two labels are divisible by 5, and P one whose two labels are divisible by 27. A route F U P^r F, with r≥1 and a single unmarked bridge U, has exact minimum total halving depth
```
5 + 9r + 36·[r even].
```
Both rails admit infinitely many positive starts realizing each minimum. In contrast to the period-five rotation at modulus 9, the cheapest modulus-27 hop reflects the mod-5 coordinate.

## Exact finite-state accounting

The label transport is 2^a M'=3M+s(2^a+1). The F depth is 2 mod 4; its endpoint is −s modulo 3. As U lands at 0 modulo 27, the depth of U is 1 mod 6: reduce the equation modulo 9 and use the starting residue −s modulo 3. The P depths are 9 mod 18 because 2 has order 18 modulo 27 and its ninth power is −1.

Normalize the mod-5 coordinate by z=M/s. After the first F it is zero. The U depths 1 or 7 send it to 4 or 3, respectively; greater depths of the same two types give no new residue. A minimal P depth 9 acts by J(z)=4−z; depth 27 acts by R(z)=z+3 at extra cost 18, and alternation of these two actions continues. The final F needs z=0 beforehand.

For odd r, J^r(4)=0, giving the baseline. For even r, all reflections leave z=4 or 3. A single rotation with the other r−1 moves reflections acts either by J∘R or R∘J. These send starting values 4 and 3 to values in {2,3,4}, never zero. Two initial rotations from 4 give zero, and the remaining even number of reflections leaves it there. Thus a surcharge of precisely 36 is required and sufficient when r is even. The bridge remains unmarked by 5 and by 27 for the minimizing choices (it starts nonzero mod 3 and ends nonzero mod 5).

## Lifting the templates

Write the initial label mod 5 as zero. The first F at depth two lands in all three residues mod 9 congruent to −s mod 3 as the initial label varies mod 3. For U at depth one, exactly one of these residues gives destination zero mod 27: solve the equation for the U source modulo 9. Hence the required start is one compatible residue modulo 15. The fixed halving word, with a final odd symbol appended, specifies a unique residue modulo its dyadic precision. The CRT gives infinitely many positive starts, on either sign, and the marked recurrence verifies the full itinerary.

For a nonrepeating fixed orbit, let f count F hops, p count P hops, and b count even runs between the indicated F boundaries. Since their unmarked bridges and P interiors cannot overlap, the extra halving budget is at least f+8p+36b. Thus f+8p+36b ≤ (log₂3−1)N+O(1) over N odd hops by the convergent signed carry. This is an ordered restriction on a named return, not a proof that any fixed orbit repeatedly supplies such runs.

## Every depth h≥2 alternates between rotation and reflection

Put q=3^(h−1) and let P mean a hop marked at 3^h instead of 27. Its depths are odd multiples of q. The two U types are still 1 and 7, with costs 0 and 6 above baseline; reduction modulo 9 forces these types, and each can be lifted to a bridge entering 0 modulo 3^h. Indeed with the first F depth 2, the composite F,U label transport has linear coefficient 9 times a dyadic unit. Its constant term is zero mod 9 because a_U≡1 mod 6. Thus one initial class modulo 3^(h−2) (trivial for h=2) suffices, independently from mod 5 and the parity word.

The minimum is 5+qr plus the following surcharge:
- **h odd:** 0 for odd r, and 4q for even r. The same reflection proof applies, with rotation cost 2q rather than 18.
- **h even:** 0 for r≡2 mod 5, 6 for r≡4 mod 5, and 2q otherwise. Here the cheapest P rotates, and the first alternative reflects for 2q extra. With only rotations, the two bridge choices reach zero precisely in the two named residue classes. For the others a single reflection suffices: place it after i rotations with 2i≡r−1 mod 5 and 0≤i<r. For r odd take i=(r−1)/2; for r even apart from the already covered 2,4, take the least nonnegative solution (which is <r).

These charges are beyond the baseline of the named block; no surcharge is forced just by counting marginal deep marks. The formulas specialize to the earlier 5/9 and 5/27 returns.
