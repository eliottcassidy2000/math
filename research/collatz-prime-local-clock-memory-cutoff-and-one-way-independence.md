# Exact memory of the 3-adic table mark, and one-way independence

This extends the [exact mod-5/mod-9 lag law](https://github.com/eliottcassidy2000/math/blob/ae77fc25d6f5f4345c88423079cd9873a3e41c48/research/collatz-exact-joint-five-nine-clock-lag-law.md) to arbitrary 3-powers and coprime odd moduli. Probability here means natural density over odd positive starting seeds, on either sign rail. It gives exact finite-dimensional density laws, not frequencies along a single fixed integer orbit.

Let a_i be the number of halvings at the i-th odd-to-odd hop, and m_i=4n_i+epsilon. Then
```
m_(i+1) = 3·2^(-a_i) m_i + epsilon(1+2^(-a_i)).
```
Use the formula over any odd modulus. A mark at hop i for modulus q means m_i=m_(i+1)=0 mod q.

## The independent input clocks

Any finite prescribed exponent word (a_0,...,a_(t−1)) specifies exactly one initial class modulo 2^(A+1), A=sum a_i: the shortcut parity word is 1 followed by a_i−1 zeros for each i, with one final odd bit. There are 2^A odd residue classes at that level. This gives probability 2^(-A), i.e. the exponent variables are independent with law Pr(a_i=a)=2^(-a), a>=1. CRT shows that the initial mark modulo any odd modulus is uniform and independent of the word; residues modulo coprime odd moduli are likewise independent. Statements involving an unrestricted finite number of exponents follow by truncating them and bounding the leftover probability by a geometric tail.

## Exactly h clock steps erase initial 3^h information

After r hops the coefficient of the old mark in the displayed affine equation is 3^r times a unit. Thus **m_(i+h) mod 3^h is a function of only a_i,...,a_(i+h−1)** and does not use m_i. The h bound is sharp as a full-residue read: with r=h−1, choose two old marks differing by a 3-adic unit and use the same finite exponent word, possible by CRT. Their endpoints differ by valuation exactly h−1.

Consequently, in the stationary regime i>=h, the 3^h mark event at hop i is a function of the h+1 independent exponents in the window [i−h,i]. Startups i<h additionally use the uniform initial 3^h residue. Events at lags >=h+1 are independent, and any event determined up through hop j (known initial residues and all past exponents, including a_j) is independent of 3^h marks at hops >=j+h+1. No assumption is made about windows that overlap. For h=2 this proves that the observed mod-5 enhancement can only occur at lags 1 or 2, not at any later lag.

## Reverse direction: no lag effect at any positive lag for coprime marks

If q is odd and not divisible by 3, m_i mod q is a bijective affine function of the uniform initial mod-q residue for every fixed past exponent word. Thus it stays uniform even after conditioning on any finite history of the 3-power residues and the exponents *before hop i*, with no condition on the initial mod-q residue. The exponent a_i is independent of this history. A q-mark at i is exactly
```
m_i=0 mod q, 2^a_i = -1 mod q.
```
This proves that earlier 3-power marks cannot change its probability, for **every** positive lag. If the congruence is solvable and h_q is the first positive exponent giving -1, its probability is exactly 1/[q(2^h_q−2^(−h_q))], equivalently (1/q)·2^(-h_q)/(1−2^(-2h_q)). If it is unsolvable the probability is zero. A simultaneous mark can depend on the common a_i, which is why this reverse independence is only asserted at positive lag.

Thus the two sides are structurally different. The mod-3^h sector forgets its initial address after precisely h hops, but remembers a bounded trailing exponent word. The prime-to-3 sector keeps an independent uniform address over any such word. The asymmetry is an exact statement of what the local clock retains; replacing density over seeds by a deterministic fixed-orbit assertion would require further work.
