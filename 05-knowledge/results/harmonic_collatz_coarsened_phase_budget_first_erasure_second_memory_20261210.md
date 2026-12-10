# One odd step forgets both time colors; two remember their order

The [fixed odd-budget clock](https://github.com/eliottcassidy2000/math/commit/99207f284caa2c69a764092b0d05c05fe6022930) erases the starting residue at a full period, and [Gauss's phase-resolved clock](https://github.com/eliottcassidy2000/math/commit/08671a3c426500e563ea425a0206ebd225c932e9/05-knowledge/results/collatz_phase_resolved_budget_clock_and_three_divisibility_plateau_20261210.md) shows how keeping the phase can restore it. Coarsening the phases gives a separate effect: **both color-resolved one-odd distributions can erase exactly, while the two-odd distribution remembers the starting residue**. A single swap of two time positions suffices, and the same mask works at every depth a>=4.

On the 45-step time register mark the positions
```
1,2,3,4,5,6,7,8,18       (zero-based indices).
```
This is the interval 0,...,8 with 0 replaced by 18. Each residue modulo 9 is still marked once. Use the fair affine branches U:x->x/2 and V:x->(3x+1)/2 on Z/3^a, and condition on the respective counts of odd branches at marked and unmarked positions. At one complete length K=lcm(45,2*3^(a-1)), either choice of the color of a single odd branch gives the same output distribution for all starts. But conditioning on exactly two odd branches, both unmarked, distinguishes starts 0 and 1.

## Exact first-order erasure

The address of the single odd branch in position j is 2^j, and its output is 2^(-K)(3x+2^j). Put L=2*3^(a-1). For a>=4 the gcd of 45 and L is 9. As j runs through a full K-step block, for each fixed residue j mod L the five possible time residues mod 45 are exactly its class modulo 9. One is marked, four are unmarked. Thus in either color every unit address occurs equally often. Translation by 3x permutes the units, proving the claim without averaging the two colors together.

## The second-order witness

For a=4, modulus 81 and K=270, multiply the output by 2^K (which is 1 modulo 81). Two odd branches at unmarked positions i<j then give offset 3*2^i+2^j. In its count vector the entry at address 2 is 430 and the entry at address 11 is 428. Changing the start by 1 shifts the offsets by 9, so the outputs are distinguished. This small exact replay suffices:
```python
q,K=81,270
M={1,2,3,4,5,6,7,8,18}
J=[j for j in range(K) if j%45 not in M]
C=[0]*q
for h,j in enumerate(J):
    for i in J[:h]:
        C[(3*pow(2,i,q)+pow(2,j,q))%q]+=1
assert len(J)==216 and (C[2],C[11])==(430,428)
```

For any a>=4, the new full length is 270*m with m=3^(a-4). Project its output back to modulus 81, retaining the color budgets. In the quotient of functions by constants, the one-block operator for 270 steps is the identity at budget zero, since all-even transport has period dividing 270. Its full degree-one part vanishes by the exact first-order erasure, in both variables marking odd choices. Thus the degree-two part of its mth power is exactly m times the degree-two part of one block. The color mask repeats across blocks. The difference of two at address 11 therefore becomes 2m in the unnormalized count, so it never vanishes. At the higher modulus an initial distinction must remain, since its projection is distinct.

The missing mark in this example is not the number of available addresses of each color; those agree in the relevant cosets. It is the ordering of the two odd positions. This is an exact statement about the random residue chain with marked budgets, not a deterministic Collatz result.
