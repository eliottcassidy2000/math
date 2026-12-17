# An unconditional log-star growth bound for the rooted parity budget

Fix a depth T. On the actual Gilbreath half-gap right edge ending at odd prime q, the number of odd drivers at depths at least T is

    ≥ (log₂* q)/3 − O_T(1).

Here log₂* q counts iterations of the base-two logarithm until the result is at most one. The same bound, in terms of the largest **true prefix prime already supplied**, holds on every longer positive-integer completion of that prefix. This is a very slow bound, not one that beats actual next gaps or late hot drivers. It quantifies the qualitative [divergence theorem](https://github.com/eliottcassidy2000/math/blob/7860fadcb3221dc18d14f52fc2439b936651ba24/research/gilbreath-prime2-right-edge-odd-budget-diverges-unconditionally.md).

## A bounded-height source for opposite runs

Use [Maynard, *Dense clusters of primes in subsets*, Theorem 3.3](https://arxiv.org/html/1405.2593#S3) with modulus 4 and fixed ε=1/2. For any run length m+1 in the stated uniform range, each class 1 and 3 has ≫ π(X)·8^(−exp(Cm)) eligible starting primes up to X. Fix k large, let m=2^k−1, and set X=exp(exp(A·2^k)) with an absolute A large enough. Then the theorem applies at X²,X⁴,X⁸,X¹⁶. At an upper endpoint Y in this list, its lower bound on starts exceeds π(2√Y): by the prime number theorem the ratio π(Y)/π(2√Y) has order √Y, and the chosen A makes log √Y overwhelmingly larger than exp(Cm). The implicit constants and starting thresholds of the theorem are uniform in m here. Hence in each of the four respective ranges one can select a run of the prescribed class starting above twice the preceding scale and at or below Y. The length in prime **values** of such a run is at most (log Y)/2. Thus the four runs, with classes alternating 1,3,1,3, are disjoint and in order, and the last ends below 2X¹⁶.

In particular their span in prime **indices** is less than 2X¹⁶, so it is less than 2^ell for

    ell = ceil(log₂(2X¹⁶))+1 = O(exp(A·2^k)).

This bound matters: using Shiu alone gives no such uniform relationship between k and the next shell boundary. The prime number theorem is only used to select starts in separate ranges, not to estimate actual next-gap maxima.

## Stack disjoint dyadic shells

Apply the [opposite-run shell lemma](https://github.com/eliottcassidy2000/math/blob/d0dcee201eea24e42e2f4b9e37a5247174c9e865/research/gilbreath-prime2-shiu-forces-named-dyadic-shells.md) to the two ordered pairs from these four runs. On every completion past the last run it forces one odd driver at depth j with k≤v₂(j+1)<ell. For sufficiently large k the number ell is less than

    E³(k) = 2^(2^(2^k)),     E(u)=2^u.

Set k₀ large enough for these estimates and 2^k₀−1≥T, and take k_(r+1)=E³(k_r). The r-th shell [k_r,ell_r) is disjoint from every other shell. It is certified by a true prime prefix ending below 2^(k_(r+1)), since the four runs end below 2X¹⁶. The forced driver lies at depth at least 2^k_r−1≥T.

If q≥2^(k_R), all shells numbered 0 through R−1 have been forced. For a q between 2^(k_R) and 2^(k_(R+1)), monotonicity of log₂* gives log₂* q≤1+3(R+1)+log₂* k₀. Hence the number of forced drivers is at least (log₂* q)/3−O_T(1), as stated. The same proof applies if later appends are synthetic, since the shell lemma only tests the literal initial prime runs.

The result turns the unbounded anchored budget into a uniform quantitative statement, but log-star growth is far below the scale needed to control the actual next gap. It also gives no bound on the height of the drivers in the unsettled shells.
