# The incoming square mark has one exponent and eight exact rails

This completes the local square-exponent question raised by [Shannon's 144/1440 sieve](./collatz-fifth-split-144-1440-square-mark-sieve.md) and [its 5-adic refinement](./collatz-144-decimal-lifts-five-adic-shell.md). In the least-gap target-adjacency chart with m=25339+24576t, if the named cycle minimum receives a square-sum odd edge then it has **exactly six halvings**. After the prior descent restriction t≡0 mod 8, every arithmetically possible such marked predecessor is described by eight quadratic parameter rails. Neither the existence of the edge in the unknown cycle nor the existence of a cycle is inferred.

## One stronger dyadic digit cuts off every large exponent

An incoming square-sum edge to m with halving count a has odd predecessor z=(2^a m−1)/3 and even root r satisfying the landing equation (2^a+3)m−1=3r². Since m≡1 mod 3, a is even. At a=2 the value z+m is 59124+57344t: it has valuation two and odd unit 5 mod 8, so is not a square. At a=4 the value is 160480+155648t and has odd 2-adic valuation five. For every a≥8 the left side of the landing equation has residue 112 mod 128: 3m−1=16(4751+4608t), whose unit is 7 mod 8. A matching 3r² would force r/4 odd, giving unit 3 mod 8 instead. This disposes of all those exponents at once and leaves only a=6.

At a=6 the predecessor z=(64m−1)/3 is in band four, [16m,32m), and is 5 mod 16. No square-sum edge can enter z: its own potential landing equation has residue 2 mod 16 for a=2, and 14 mod 16 for higher even a. Neither lies in {0,12}, the residues of 3r² for even r. Odd incoming a gives respectively 8 for a=1 and 6 for a=3, also impossible; for a≥4 the same 14 applies. In fact in this setting marked edges already have even a by the square parity condition. The edge cannot continue forward as a square-sum edge either, since the minimum uses one halving. Thus every such mark is isolated in the chain of square marks.

## Exact arithmetic rails, no prime or Pell existence assumption

Write t=8s and r=4u at a=6. The exact equation is

    u² = 35369 + 274432s,   274432=4096·67.

A cycle's incoming source is a unit mod 3, which in this square equation forces u≡0 mod 3. Conversely imposing u≡0 mod 3 and the displayed equation gives an actual positive odd predecessor z with v₂(3z+1)=6, unit mod 3, and a square sum. Indeed the equation forces t≡2 mod 9, and then z≡2 mod 3. This is only the isolated marked edge, not cycle membership.

Modulo 4096 the roots are ±51, ±51+2048, since 35369≡51². Modulo 67 they are ±23. The CRT with u≡0 mod 3 gives the eight positive residues modulo 823296:

    18381, 73677, 337971, 393267, 430029, 485325, 749619, 804915.

For each residue r₀ take u=r₀+823296k, k≥0, and compute s=(u²−35369)/274432. The least s is 1231, so the first possible marked t is 9848 and the first possible marked minimum is 242049787. The number of candidate marked addresses with s≤X is 8√X/(3√274432)+O(1), not positive density.

## Transfer the actual 144 / 1440 descent gate to these thin rails

On each rail s=s₀+6r₀k+9·274432 k². Its parity is fixed, and (s−s₀)/2 is a 2-adic isometry of k: the difference at two parameters factors into k−l times the odd number 3r₀+(9·274432/2)(k+l). It is a bijection at every finite binary precision, with four rails in each parity. Thus the [first-hit prefix bound](./collatz-0110-twin-reflection-144-1440-prefix-descent-density.md) transfers to the square-eligible family with no parity bias when the eight rails are counted equally. Their asymptotic counts up to s≤X are equal, so this is also their natural relative density bound. In the same Pascal recurrence replace 25339 by the new minimum 242049787, and 76018 by 726149362=3·242049787+1. Divide by 2^k, not 2^(k+3), because all candidates are already in t=0 mod 8. At 1440 further steps the unresolved relative fraction is then below **1.866·10^(−25)**. The transfer relies on named residue permutations, not treating sparsity as independence.
