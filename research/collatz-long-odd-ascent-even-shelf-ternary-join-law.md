# Long Collatz joins after an odd ascent: the ternary valuation law

Use the signed shortcut maps E(n)=n/2 and O_s(n)=(3n+s)/2, s=±1, on positive integers n>1. Put a=3/2 and c=log₂ a. A word of r odd steps followed by e even steps has endpoint
```
y = 2^(−e)[a^r(n+s)−s].
```
For each r,e≥1 this is a genuine cylinder with infinitely many seeds: write n+s=2^r q and impose 3^r q≡s (mod 2^e). The preceding r inputs are all odd, and the following e inputs all even. No statistical independence is used.

## Exact alternate ascent to the same destination

Ask whether the meeting point y also has a pure odd predecessor route of length h, with 1≤h≤r. That route exists exactly when 3^h divides y+s. Its start is m=(2/3)^h(y+s)−s; when positive the intermediate states are integral and have the required odd input parities since they have the form 2^j times an integer minus s for j≥1. Multiplying the marked endpoint by 2^e proves
```
2^e(y+s) = a^r(n+s)+s(2^e−1)
3^h | y+s  iff  3^h | (2^e−1)        (h ≤ r).
```
Thus there is no such route at odd e. At even e the longest such route within depth r has length min(r,1+v₃(e)); this is the elementary lifting of v₃(4^j−1)=1+v₃(j) at e=2j. The alternative arc is a *legal* integer transport, not merely a congruent endpoint label. Longer routes beyond r are not classified by this statement.

At fixed r,e,h and for every sufficiently large seed in the cylinder, the entire original tape stays at or above n while the alternative starts strictly below n precisely in the slope window
```
0 < rc−e < hc.
```
Here neither endpoint equality can occur for e≥1, by irrationality of c. The original odd ascent increases and the subsequent even shelf decreases, so the test y>n controls the entire tape. Meanwhile m/n tends to a^(r−h)/2^e. The two strict slope comparisons absorb the signed constant terms uniformly within the large tail of the cylinder.

For r=4, e=2, h=1 this gives an immediate family, not a search: both signed odd ascents admit a smaller-source join while still above the start. For example on the plus rail, n=15 reaches y=20 after six shortcuts, and the smaller m=13 reaches y in one odd shortcut.

## Arbitrarily long joins and their sharp lead order

The first homogeneous drop on the even shelf would occur at e₀=⌊rc⌋+1. Among the pure-odd alternate routes of depth h≤r an eligible join leads that position by at most c log₃ r+O(1), since e≤rc and h≤1+log₃(e/2). This leading constant is attained infinitely often. Take e=2·3^(h−1), and choose r=⌊e/c⌋+h. Then
```
(h−1)c < rc−e < hc,
```
so the route is valid before any original drop, has exactly h alternate odd steps within the tested depth, and leads e₀ by c h+O(1)=c log₃ r+O(1). If desired append further forward steps at the common destination to lengthen the common tail without changing the certificate. This is a sharp bound for the pure-run construction, not a bound on arbitrary Collatz joins or a proof of universal descent.

## Where the first three odds and the table graph fit

Before the first 111, the parity word parses uniquely into completed blocks 0,10,110 and a terminal unfinished piece. This is a bounded-run address space: a ternary choice of one of three block lengths, with the terminal mark retained. It is analogous to a guarded Fibonacci/Ferrers address, not the same encoding. The three affine block maps are n/2, (3n+s)/4, (9n+5s)/8. In the centered coordinate n+5s the last one multiplies by 9/8. Consequently an initial tape (110)^j followed by 111 never has a descent before that first triple, for any sufficiently large legal seed, and j is unbounded. A universal before-111 crossing is therefore false; mark it as an exit of the first-hit board rather than treating it as descent. The ternary valuation law gives a constructive later join on a different open family of exits.

Label n on the sign-s rail by the odd modulus m=4n+s, and its outgoing arc by the full centered multiplication table of order m. The half-step goes to modulus (m+s)/2; the full odd step 3n+s goes to 3m+2s. The shortcut transports through the forced following even step, producing (3m+3s)/2. The order-one table is the zero self-loop. The positive signed rails are disjoint by residue mod four and sign of the integer model. At a join, identify the **named destination table**, not just a visually common patch. Two centered grids share exactly the cells where their centered product residues agree; in particular they share every cell whose raw product has absolute value at most (min(m₁,m₂)−1)/2. This supplies reusable literal overlap, while the congruence above certifies actual shared height. None of this assumes uniqueness of a cycle on either rail. Compare the [signed table construction](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md).
