# Average address height extends the delay-energy law to every sublinear budget

2026-12-11. Strengthens [Euler's all-delay estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797001714388849) using the same rational backward decoder but charging collisions to the *actual height* of each address. The previous error was O(2^d d²/k); the new relative error is O(d/k), with no exponential factor. This is a finite-clock Fourier law, not a proof of Collatz descent for all seeds.

Put t=3/2 and take the uniform weakly increasing words 0≤a_1≤...≤a_d<k, numbering M=binom(k+d−1,d). The weighted address is A(a)=sum_(j=1)^d 2^(d−j)t^(a_j), read modulo 3^k. Let E_prim be the average squared modulus of its Fourier amplitude over the primitive additive characters modulo 3^k. If 3d<k then
```
| M E_prim − 1 | ≤ 6d/(k−3d).
```
In particular E_prim∼1/M throughout d=o(k), even across the true full-conductor aliases at d≥4. Also the fraction of words belonging to any repeated fiber already at modulus 3^(k−1) is O(d/k) in the same regime.

## Charge every pair to its larger integer address

Multiply by 2^(k−1): B(a)=2^(k−1)A(a) is a nonnegative integer, and this conversion changes neither congruence collision test because 2 is invertible modulo all powers of 3. The B(a) are distinct as integers. Euler's backward proof is exact: the last summand of A has unnormalized 2-adic valuation −a_d, strictly below the valuation of every earlier summand even if their exponents coincide. It reads a_d; subtract that term and divide by two, then repeat. Thus a word with integer address B can have at most floor(B/3^(k−1)) smaller words sharing its residue, by spacing alone. The total number of unordered pairs colliding at that modulus is at most
```
M · E[B/3^(k−1)].
```
This is an average-height bound, not the maximum fiber size bound that costs 2^d.

## Average height from trailing occupation

Let r=2/3 and let N_L count the delay entries falling in the final L slots (take N_L=d if L≥k). The corresponding coefficients are exactly 1,2,...,2^(N_L−1) in powers of two, with total 2^N_L−1. Geometric summation by distance from the last slot gives
```
E[B/3^(k−1)] = (1−r) sum_(L≥1) r^(L−1) E(2^N_L−1).
```
For the uniform weak compositions of d into k slots,
```
E binom(N_L,j) = binom(d,j) L^(overline j)/k^(overline j)  (L≤k).
```
For example this follows by marking the tail slots in their generating function (1−v x)^(−L)(1−x)^(−(k−L)), differentiating j times in v at 1 and taking coefficient x^d. For L>k the right side bounds the moment above. Expand 2^N_L−1 in binomial moments and sum the positive terms. The identity
```
(1−r) sum_(L≥1) r^(L−1) L^(overline j) = j! (1−r)^(−j)
```
then yields
```
E[B/3^(k−1)] ≤ sum_(j=1)^d 3^j d^(underline j)/k^(overline j)
             ≤ 3d/(k−3d).
```

Finally the normalized Ramanujan sum is 1 for a full-conductor coincidence, −1/2 for a coincidence only at the previous digit, and zero otherwise. The diagonal contributes exactly 1/M and each unordered collision changes the numerator of E_prim by at most 2. Applying the pair bound proves the inequality. Each colliding word is incident to a collision pair, so the same bound controls the exceptional fraction. The estimate does not forbid aliases; it says how rarely they affect the uniform weighted bank.
