# Exact primitive Fourier energy with two extra Syracuse delays

The [fixed-clock mixing note](https://github.com/eliottcassidy2000/math/commit/17ea2633148cbe19b413d99d05bee9845771ecca) handles a binary alphabet exactly. Here the whole unrestricted layer S_k=k+2 is included, even when both delays fall at the same position.

Put t=3/2 in the 3-adic ring and D_i=S_i-i, D_0=0. For any fixed excess d, summation by parts gives the exact address
     
    2^d(Y_k+1) = t^k + sum_{i=1}^k (2^(d-D_(i-1))-2^(d-D_i))t^(i-1).

The normalized address modulo 3^k is obtained by dropping t^k, with no change in pairwise valuations. A unit delay spends a binary digit of the coefficient; a cluster of m delays spends m consecutive digits at one site. This is the carry rule, valid for arbitrary d.

At d=2 the two types have addresses

    B(i,j)=2t^(i-1)+t^(j-1), 1<=i<j<=k;
    C(i)=3t^(i-1)=2t^i, 1<=i<=k.

Distinct B words have valuation below k-1: first compare the smallest exponent i-1, then compare the secondary exponent j-1. Distinct C words have different valuations, and only C(k-1),C(k) collide at level k-1. For mixed words the only possible matching leading valuation requires B(i+1,j) against C(i); their difference is t^(j-1). Hence the other level-(k-1) collisions are C(i) with B(i+1,k), 1<=i<=k-2. These are k-1 disjoint pairs total, all resolved at level k (including k=1 with no pair). No other pair contributes at primitive frequencies.

**Exact energy.** For arbitrary probability weights w on this full layer the normalized primitive Fourier energy is

    sum_w w^2 - sum_{paired u,v} w_u w_v.

The factor is -1 per unordered pair, because the primitive Ramanujan average is -1/2 at valuation k-1. For the uniform conditioned law, M=binom(k+1,2), this gives

    ||H_(k,k+2)||_2^2 = (M-k+1)/M^2.

The norm itself is asymptotic to sqrt(2)/k. The clustered words did not produce arbitrary noise of size O(1/k): they produce a precisely recorded negative correction to the independent collision energy.

A residue replay through k=12 checked distinctness at full precision and exactly k-1 disjoint pair identifications at one digit less. This concerns the geometric Syracuse law, not convergence of integer trajectories.


## A full-precision alias with four delays

The exact same carry compiler identifies an obstruction to finite-conductor injectivity for unrestricted delays. Use zero-based positions, k>=3 and 0<=a<=k-3. Compare the sorted delay multisets

    (a,a,k-2,k-2)   and   (a+1,k-2,k-2,k-1).

Their normalized addresses (weights 8,4,2,1 in order) are

    12t^a + 3t^(k-2)   and   8t^(a+1) + 6t^(k-2) + t^(k-1).

The leading blocks coincide because 12t^a=8t^(a+1). The difference of the trailing blocks is 3t^(k-1), with valuation exactly k. So these genuinely distinct words agree at the full stated conductor 3^k, and the very next digit separates them. This is an all-height family and does not claim that four is the first excess with such an alias. The two-delay negative correction and four-delay positive collision are distinct phenomena of the same address rule.
