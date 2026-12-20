# The greedy CRT budget deficit is localized in its first jump

For a branch in the [effective finite roster](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md), let S be its present prefix mass and t its fractional cap. Write X for its infinite greedy limit. Let a be the next greedy prime weight, r the new fractional cap, and V,W the present exact slope coefficients. Then
```text
S+t−X = (−W/V) a r · [1 + O(t^(7/9))].
```
The estimate is uniform over the explicit cube entrance regime and does not assume a lower bound on r. In particular there is a rational interval for X of width at most 3072 r^(7/3) once a is found. This sharpens the interval oracle for the roster; it does not resolve exact equality of competing branches.

## Exact telescoping of the upper budgets

Use the notation of the [two-slot criterion](https://github.com/eliottcassidy2000/math/blob/a7e7ab69eca879f3b3b80274ceaacd4630c8a0d6/research/gilbreath-crt-asymptotic-forced-prime-recursion.md). At step i write t_i,a_i,V_i,W_i for cap, chosen weight, slope, and second coefficient, and B_i=S_i+t_i for the upper mass budget. The exact recursion is
```text
t_(i+1) = V_i(t_i−a_i)/(V_i−W_i a_i).
B_i−B_(i+1) = (−W_i/V_i) a_i t_(i+1).
```
All budget changes are positive, and B_i decreases to the branch's attained infinite mass X. The [explicit cube estimates](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/research/euler-gilbreath-crt-greedy-explicit-cube-entrance.md) give t_(i+1)<=32 t_i^(4/3)<=t_i/4 and a_i>=t_i/2 throughout this regime. Also 0.4<=V_i<=16 and 1/8<=−W_i<=36. Hence
```text
(1/256)t_i t_(i+1) <= B_i−B_(i+1) <= 90 t_i t_(i+1).
```
Successive products t_i t_(i+1) decline by at least a factor 16. The deficit after the first jump is therefore bounded by 96 r t_2 <= 3072 r^(7/3). Relative to the first jump, this is O(t_2/t)=O(t^(7/9)), since t_2<=32(32t^(4/3))^(4/3). In particular the leading approximation is valid even if the strict prime cutoff is almost attained and r is unusually small.

## An exact rational interval and depth guarantee

The two rational endpoints
```text
B_1 − 96r u     and     B_1,
u = 32·2^(−floor(4k/3)),  k=floor(log_2(1/r)),
```
bracket X; more tightly the true error is at most 3072r^(7/3). Here r<=2^(-k) gives t_2<=u and u<=2·32·2^(4/3)r^(4/3). Compute k by integer comparisons, not floating-point logs. After j greedy slots, putting y_j=32³ t_j gives y_(j+1)<=y_j^(4/3), hence y_j<=y_0^((4/3)^j). Consequently under these entrance assumptions O(log N) greedy slots suffice for N certified binary digits of each branch's mass, as a bound on number of slots, not on the time to locate their primes. There is no asserted separation between the masses of two different branches.

This is an effective refinement of the fixed-carrier CRT relaxation, not a statement about actual consecutive-prime gaps or the left edge.
