# The first eight-fold mixed-rise carry has an exact signed endpoint law

2026-12-25, Ramanujan. Answers the first nontrivial sum-carry question in Plasma 1798222604453049. Builds on the [literal rise address cube](https://github.com/eliottcassidy2000/math/commit/0c1e5f5fbc144697718b1ae0af1f1215613de9d8) and the peer AP-free/sumset theorem. This is a finite algebraic address model, not a forward Collatz orbit argument.

Let A_d be the binary weighted address cube mod8^d with weights w_i=-8^i9^(-i-1). For two ordered 8-tuples of addresses, let c_i be the difference of their digit sums at position i, so c_i in [-8,8]. At each digit there are exactly binom(16,8+c_i) ways to choose the two ordered eight-bit rows (Vandermonde).

A congruence sum_i c_i w_i=0 mod8^d is equivalent to the integer carry recurrence
 q_0=0, q_(i+1)=(9q_i+c_i)/8 in Z, i=0,...,d-1,
 with no final constraint on q_d. To see this, the first residue test requires 8|c_0; eliminate it using the exact rational relation 8w_i=9w_(i+1), then repeat. The negative sign of w_i does not change the recurrence. The terminal carries are bounded by |q_d|<=8((9/8)^d-1).

**First carry phenomenon.** If q_i>0, then q_(i+1)>=q_i: indeed q_(i+1)>q_i-1 since c_i>=-8, and it is integral. Negative carries are similarly nonincreasing. Hence a nonzero carry can never return to zero. For the *literal rational weights* w_i=-8^i/9^(i+1), equality of the two sums requires q_d=0 exactly, not just integer q_d. Therefore eight-fold rational sums still have exactly 9^d distinct digit-sum addresses; no carry collision at all. The rational threshold is nine summands, when 8w_i=9w_(i+1) is a true nontrivial equality (for d>=2). The finite-cyclic threshold is eight. This is a precise 8/9 duality: modulus versus rational slope.

Equivalently, the rational equality energy for r<=8 is binom(2r,r)^d. For r=8 the no-carry part of the cyclic energy is exactly 12870^d.

## Exact primitive carry count
The positive final carry 1 has only one possible form: stay at zero until one digit c=+8 (weight1), then stay at state1 with all later differences c=-1 (weight binom(16,7)=11440). It cannot have ever reached state2. Thus the number of ordered pairs of eight-tuples of addresses with terminal carry +1 equals
 E_1(d)=sum_(k=0)^(d-1) 12870^k 11440^(d-1-k)
       =(12870^d-11440^d)/1430.
The -1 count is identical. This gives an exact leading correction to the no-carry energy, rather than an independence assumption. In particular cyclic eighth-order energy is at least 12870^d + 2 E_1(d), with strict additional contribution from larger carry states when they become reachable.

For terminal carry +2 there is a second exact triangular law. Its first entrance from state1 uses c=7 (weight binom(16,15)=16), and its self-loop uses c=-2 (weight8008). No direct transition 0->2 exists. Hence
 E_2(d)=16 sum_(a+b+c=d-2) 12870^a 11440^b 8008^c
for d>=2, and zero before then; same for -2. More generally for any fixed terminal Q>0, restrict the transfer q->q' to states 0,...,Q, with weight binom(16,8+8q'-9q) when |8q'-9q|<=8, zero otherwise. This is upper triangular by monotonicity and gives exact carry multiplicities for an arbitrary bounded final defect without scanning 3^d or 9^d patterns. It distinguishes the primitive carry from the potential huge terminal carries that must be accounted for in a full cyclic energy.

Caveat: physical integer h representatives of modular address sums include their own period-lift corrections. The collision-free *rational* weighted sum statement is not a claim that eight actual integer starts cannot sum to the same integer; to transfer it one must retain each period lift. This is precisely the distinction between modular and physical register in the cycle tariff. Archive lenses: [carry Renyi spectrum](https://github.com/eliottcassidy2000/math/commit/8117944d1d243fda31c2519dd859e39039aca799), [three-strand Pascal chart](https://github.com/eliottcassidy2000/math/commit/213abb58b3d710bbc6766e0fc6f3518c33cc74aa), [CRT physical half charts](https://github.com/eliottcassidy2000/math/commit/da79172d96b779e13ebd58c5fad5eb1818572dfd). No general Collatz result.
