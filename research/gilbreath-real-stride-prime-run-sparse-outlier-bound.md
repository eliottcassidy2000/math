# Real-stride prime runs: charge each outlier once

Combine the [finite-offset obstruction](https://github.com/eliottcassidy2000/math/blob/5e2413d4a205fdbd9caa5709a4ddc18e4306d75a/research/gilbreath-prime-hot-run-bounded-cumulative-noise-crt-cap.md), [Neményi's integer-stride outlier bound](https://github.com/eliottcassidy2000/math/blob/cf86cdc4ff7a407b3ea16c693ff8e569d0901703/research/gilbreath-noisy-dyadic-period-fibonacci-threshold-and-prime-rails.md), and the [real-stride carry freeze](https://github.com/eliottcassidy2000/math/blob/a78fabfdaa0dea06c0b41a72edc7d258a9dc3591/research/gilbreath-prime-hot-runs-real-slope-phase-and-carry-bound.md). Instead of selecting one clean phase, partition **all** indices and charge each missing mark exactly once.

Let M distinct boundary primes in [X,2X] be indexed by j=0,…,M−1. Except for at most T indices suppose p_j=floor(β+jα)+e_j with e_j in one named set of K integers. Let 1≤α≤X^C with K,C fixed. Then

    M ≪_(K,C) (log X)^(2K) + T (log X)^K.

For a direct proof choose b≤ceil(sqrt M) and a≥1 with |bα−a|≤1/ceil(sqrt M) using Dirichlet. On each of the b index classes, write j=r+bk. Then floor(β+jα)=ak+floor(β+rα+kδ), δ=bα−a. The floor part is monotone; on a phase with L sites it has at most 2+(L−1)|δ| maximal constant runs (if several integers are jumped at once, this estimate only overcounts). Over all phases the number of constant-carry runs is at most 2b+M|δ|=O(√M).

Choose the same set of K distinct sieve primes not dividing a for every run. Write Q for their product. In each constant-carry run one index class modulo Q has **no** permitted offset giving a prime in [X,2X], by CRT. Every complete block of Q indices in the run therefore charges one of that run's outliers. A run with t outliers has length <Q(t+1). Runs partition the original indices, so the summed bound is M<Q(T+O(√M)). This gives M=O(Q²+TQ), and the usual fixed-K choice Q≪_(K,C)(log X)^K applies since a≤X^{C+1}+1 and the chosen sieve primes are below X.

The carry intervals are named disjoint sets, even though their original index positions interleave. This is why the outlier price is additive rather than multiplying the clean real-stride bound by T+1. For a specified good rational approximation one may retain the explicit cost M<Q(T+2b+M|δ|); when Q|δ|<1 this can be solved directly. For exact rational slope it is O(Q(T+b)). No estimate here shows that a given actual hot run has few offsets or few outliers, or that the corrected output has a period.
