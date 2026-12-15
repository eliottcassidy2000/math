# Actual odd slips: five exact moments require 256, not 128

The [four-moment odd-slip result](https://github.com/eliottcassidy2000/math/blob/aa3b2841b990e7d0ba0d4b653d17bf2ec0a2629b/research/roth_four_actual_shallow_moments_sharp_128_without_deeper_tape_20261215.md) permits exact cancellation at 128 actual normalized odd slips and no deeper tape. The sharp count for five moments is **256**: the feasible positive counts are exactly its multiples. The fifth residue at a four-moment zero is forced, not an additional free mark.

## Falling-factorial obstruction at every order

Let x_i be odd 2-adic integers, and let P_j=sum x_i^j for n slots. For each m≥1, the product of the m consecutive 2-adic integers (x_i−1)/2, (x_i−3)/2, ..., (x_i−(2m−1))/2 is divisible by m! in the 2-adic integers. Indeed the corresponding binomial polynomial is integral at all ordinary integers, which are 2-adically dense. Thus if P_1 through P_(m−1) vanish,
```
P_m ≡ (−1)^(m+1) (2m−1)!! · n  (mod 2^(m+v₂(m!))).
```
This follows by summing the product written in x_i: it is monic and its constant term is (−1)^m(2m−1)!!. Hence exact cancellation through order m always forces 2^(m+v₂(m!)) to divide n. At m=5 the congruence is `P₅≡177n mod 256`. In particular all four-moment witnesses at n=128 have P₅≡128 mod 256.

## Construction at 256

Take 128 pairs (x,−x), writing r=x²=1+8t. Every t in the 2-adic integers gives such an odd square: choose x=1+4s and solve s+2s²=t, which is a bijection by mod-2 initialization and an odd derivative. All odd moments vanish by pairing. For P₂=P₄=0 it remains to find 128 values t with sum −16 and sum of squares 2. Begin with t=(1,1,0,...,0), mark the first 1 and the first 0, and move just those by adding 2a and 2b. The required changes are −18 and zero, divisible by 2 and 4. The normalized map is
```
(Δ sum/2, Δ sumsq/4) = (a+b, a+a²+b²).
```
Its mod-2 function is (a+b,b), invertible; its Jacobian is invertible mod 2 everywhere. Therefore it is bijective on the 2-adic pairs and supplies the exact two target moments. Concatenating blocks handles every positive multiple of 256. Integer reduction gives any finite precision, not exact cancellation by ordinary odd integers.

## What enforcing actual ± pairs costs

At four moments the unrestricted minimum is 128, whereas the paired minimum is 256 (the paired fourth moment closes the fifth automatically). At six and seven moments **paired** cancellation first occurs at 2048. To see this put N=n/2 and take r=1+8t as above. The first three power sums of t must equal (−N/8,N/64,−N/512), successively from the even powers of x. Common parity of the t-moments then forces 1024|N; the [nine-input three-moment theorem](https://github.com/eliottcassidy2000/math/blob/55ba85fccd430ac764d26f21f095f0fbc520c313/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md) realizes that target using nine of the available t-slots and zeros elsewhere. The all-order obstruction alone gives only 1024 for unrestricted order six; there is no claim here that pairing remains optimal then.

The paired lower bound generalizes. Through order 2k (and hence 2k+1 under pairing), all t-moments up to k equal N(−1/8)^j. Applying the integer-valued polynomial binom(t,k) gives N·binom(−1/8,k) integral, so the paired number of slips is divisible by 2^(1+3k+v₂(k!)). At k=4 this is sharp: use N=32768, whose four t-targets are (−4096,512,−64,8).

For the same t-target, its coarse label (S mod 4, Q mod 8, I mod 16, J mod 32), with I=2U−4S+Q and J=R−2Q, is (0,0,0,8). The residue counts (15,4,2,4) give (20,48,128,360) and label (0,0,0,8), as wanted. All four classes are occupied. The [full four-moment chart](https://github.com/eliottcassidy2000/math/blob/1769413789feaac3c26a85180b1ba4873d053449/research/roth_fourth_moment_full_marked_chart_and_sharp_25_slots_20261215.md) now realizes the exact targets; paste zeros to fill the remaining t-slots. The exact paired minimum through moments eight or nine is therefore 65,536.

Direct finite replay of the 256-input construction checked the first five sums modulo 2^j for every 1≤j≤40; at j=8 the three nontrivial square roots are 181,253,193, each paired with its negative, and every remaining pair is (1,−1).

These are local necessary and sufficient multiplicities for a stated no-deeper-tape model, not a change to any released Roth cap or a global construction.
