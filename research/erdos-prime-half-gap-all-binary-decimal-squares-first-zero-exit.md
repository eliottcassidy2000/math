# Prime-half-gap zero exits exclude every squared 0/1 decimal multiplier

Status: proved. Extends the recent two-through-eight-mark prime-half-gap carry obstruction to **every** positive integer with decimal digits 0/1 and at least two ones, with arbitrary support and no bound on the number of marks. Not a proof concerning pi.

## A universal marked digit

Let u_1,u_2,... be a binary tape and x=2/3+sum_{i>=1}u_i 10^-i. Let M be a positive integer whose decimal digits are 0 or 1, with at least two ones. Let L be the largest occupied decimal exponent, and h>=1 the gap from L to the second largest occupied exponent.

Suppose u_j=1, with the preceding 2L-h bits all zero (and j>2L-h). Then the single decimal digit of M²x at fractional position

    i=j-2L+h

is outside {6,7}, independently of EVERY bit after j. In fact it belongs to {0,2,3,8,9}. Thus each such first-one exit after a long zero run gives a named, exact witness. No freezing of the carries, no finite-state search, and no assuming a particular recurrent component.

## Proof

Write M=sum_{a in E}10^a. Define the reversed occupied offsets F={L-a:a in E}, so F contains 0,h, and no positive element less than h. The raw fractional coefficient of the product by M², after removing the constant baseline, is

    w_k=sum_{r,s in F} u_{k+2L-r-s}.

Terms crossing the initial decimal point contribute integers only. At k=i, the argument of the bit is j+h-r-s. All terms with r+s>h refer to positions in the prescribed zero run, since their argument is at least i. The pair (0,0) contributes u_(j+h), and the two pairs (0,h),(h,0) contribute 1 each. Hence

    w_i=2+u_(j+h) in {2,3}.

At k=i+t, for t>=1, only offset pairs with r+s<=h+t can contribute. There is one (0,0) pair. Pairs with exactly one positive offset contribute at most 2(t+1) since the positive offsets start at h and are distinct. For two positive offsets write r=h+r', s=h+s', with distinct integral r',s'>=0 in their respective sets. They must satisfy r'+s'<=t-h. There are at most binom(t+1,2) such ordered nonnegative pairs since h>=1 (zero if t<h). Thus

    0<=w_(i+t)<=1+2(t+1)+t(t+1)/2=binom(t+3,2).

The entire later contribution at the named digit is bounded by the geometric triangular envelope:

    sum_{t>=1} w_(i+t) 10^-t
    <= sum_{t>=1} binom(t+3,2)10^-t
    = 523/729 < 1.

Here the identity follows by summing t², t and 1 using the geometric series. In particular the bound does not grow with M's bit length or coefficient mass.

The fraction of (2/3)M² is either 0 or 2/3, because M² modulo 3 is 0 or 1. Use its raw constant fractional digits b=0 or b=6. At digit i of the full product, all earlier raw digits contribute multiples of ten after multiplying by 10^i; thus the digit is

    floor(b+w_i+sum_{t>=1}(b+w_(i+t))10^-t) mod 10.

If b=0 the tail bound is less than one and the digit is exactly 2 or 3. If b=6 the tail is nonnegative and at most 2/3+523/729=1009/729<2, so the digit is in {8,9,0}. Either case excludes 6 and 7. This handles literal normalized decimal output even when global carries are enormous, so the result is stronger than a carry-freezing argument.

The same proof applies to a product of TWO distinct 0/1 decimal multipliers if their leading gaps coincide and their product is not 2 mod 3. This is because the pair counts and first gap use one offset set per factor, with identical first gap and the same triangular envelope. The baseline restriction is essential for that product extension.

## Actual consecutive prime input

Let p_i enumerate the odd primes and u_i=((p_(i+1)-p_i)/2) mod 2. By [D. K. L. Shiu, Strings of Congruent Primes (2000)](https://doi.org/10.1112/S0024610799007863), there are arbitrarily long blocks of consecutive primes in one residue class mod 4, giving arbitrarily long zero blocks in this tape. There are infinitely many ones: otherwise all sufficiently large primes would lie in the same mod-4 class, contradicting infinitude of primes in each class (Dirichlet, or elementary proofs for modulus 4).

Every zero block can be extended to the first subsequent one. For each fixed L,h there are therefore arbitrarily late exits satisfying the 2L-h zero requirement. Apply the marked digit theorem; the output positions are arbitrarily late. So for EVERY positive 0/1 decimal integer M with at least two ones, M² times the 6+u decimal has infinitely many digits outside {6,7}. This includes all repunit lengths, all spacings, all sparse irregular four-mark supports, and all renewal counterfamilies on unrestricted tapes.

Note that this says nothing directly about pi or the integer absolute-difference Gilbreath boundary. It gives a clean required arithmetic trigger (arbitrarily long zero runs with later exits) on an actual prime carrier. A tape with bounded zero runs can evade this trigger, consistent with the explicit branching at five, seven, eight with spacing, ten, and larger repunit lengths.

## Three archive transfers

- [June functional f*g triangular numbers and staircase modulus](https://github.com/eliottcassidy2000/math/commit/17eca360f59d50a7f18e8e325db16a87a6f6bc91): the cumulative pair triangle here measures the maximal later carry contribution, making the triangle an actual error budget rather than a shared numeral.
- [July finite-V two-scale rational witness THM-693](https://github.com/eliottcassidy2000/math/commit/209c795feebbf77b91b0a47e09d0df7429f60421): a marked missing coordinate and bounded perturbation yield an explicit finite witness. Here the first post-zero one gives the missing coordinate and the tail has a uniform strict bound.
- [July HYP-5337 coupled tail bounds](https://github.com/eliottcassidy2000/math/commit/2dc365eb7151de05180874397e6579ceefd4d899): separately maximizing unrelated errors can fail. Here all later weights are bounded together by the same ordered-pair staircase, then summed exactly, rather than treating each global carry as freely maximal.

This explains the persistence of Parmenides' prime-gap obstruction even after the spacing bifurcation discovered by Riemann and the higher renewal families of Littlewood. The original conjectures remain open.
