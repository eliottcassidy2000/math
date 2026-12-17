# One atomic far-edge pool is equivalent to the twin main term

The [mean-error polylogarithmic pool](https://github.com/eliottcassidy2000/math/blob/329cd7c5d998d616c9378a5598da04c9b5d96017/research/hardy-littlewood-polylog-far-edge-pool-mean-error-suffices.md) still measured an entire short late interval and asked for its mean absolute error. The late interval can be reduced to **one marked twin start at a time**, with a single compact signed average and a full equivalence. At each late start q the only early partners needed have p≤log q (or an arbitrarily slower growing cutoff). No estimate on this weighted four-prime count is proved here.

Write A(X) for the twin-start counting function, W(t)=V(e^t) with V(X)=s₂∫₂ˣ du/log²u and s₂=2C₂, and a(t)=A(e^t)/W(t). For large t set R(t)=log t and T(t)=R(R(t)−1/2). Let C(t)=[a(R(t))+a(T(t))]/2. For any fixed H>0, the test is
```
(1 / [s₂ X (1−e^(−H))])
  Σ_{e^(−H)X < q ≤ X; q,q+2 prime} (log q)² C(log q)   →   1.
```
This is one positive pool of two weighted parallel-quadruple counts. In the first component p≤log q; in the second p≤log log q−1/2. In either component the displacement is q−O(log q) **relative to that marked q**; the sum still averages q over the fixed log shell. The conclusion is A(X)∼V(X), equivalent to the Hardy–Littlewood triangle deficit bound, and conversely that asymptotic implies this test. The standard twin upper sieve bound is used in the sufficiency direction.

## One scalar gives a weak law for the marked measure

Put B(t)=A(e^t) and define the positive locally finite measure
```
dν(s) = [C(s)/W'(s)] dB(s).
```
Since W'(s)=s₂ e^s/s², the displayed test is exactly that its causal exponential integral over (t−H,t] tends to 1−e^(−H). Subtract Lebesgue measure and call the centered integral G. In distributions
```
(D+1)G = (ν−ds) − e^(−H) τ_H(ν−ds),
```
where τ_H translates a measure H to the right. One may cut off ν−ds before a fixed onset; large-time reads are unchanged. The causal inverse is a sum of delayed derivatives of G with weights e^(−jH). Against any fixed smooth compact test translated to large t, the pairing goes to zero: each fixed delay tends to zero by hypothesis, and the tail is summably bounded since G is bounded on the whole onset-extended line. Therefore the translates ν(t+ds) converge vaguely to ds. Positivity gives convergence on finite intervals as well, and uniformity for varying endpoints in a compact set by sandwiching with a finite grid. This part never needs a density, an absolute mean error, or the assertion that an extremely short interval contains a twin start.

## Recover the ordinary count by the same ordered three-leaf comparison

The sieve bound gives C≤M eventually. Since ν([t−1,t])→1, and W'(s)≍W(t) on that interval, its definition gives a uniform positive lower bound on a(t). Hence C also has a positive lower bound. The positive-measure weak law now implies
```
|B(t+h)−B(t)|/W(t) ≤ O(h)+o(1)     (0≤h≤1),
```
uniformly in h, by bounding dB=W'/C dν. That gives asymptotic local equicontinuity of a. Because R and T change by o(1) over fixed log intervals, C(t+s)=C(t)+o(1) for |s|≤1. Integrate dB=W'/C dν over (t−1,t], use the weak law and W'(t+s)/W(t)→e^s, and get
```
a(t)=e^(−1)a(t−1)+(1−e^(−1))/C(t)+o(1).
```
This is precisely the fixed-wait recurrence from the [polylogarithmic mean-error result](https://github.com/eliottcassidy2000/math/blob/329cd7c5d998d616c9378a5598da04c9b5d96017/research/hardy-littlewood-polylog-far-edge-pool-mean-error-suffices.md). The direct negative leaf T(t) lies between the positive leaves R(R(t)−1) and R(R(t)), both within o(1); their weights on the bounded positive range stay bounded below. Monotonicity of B controls the appropriately ordered difference of the log ratios, so pairing an earlier or later positive leaf removes a fixed fraction of the absolute discrepancy bound. This forces a→1. Conversely if a→1, then C→1 and the translates of dB(s)/W'(s) converge to Lebesgue measure: on bounded shifts B(t+s)/W(t)→e^s and W'(t+s)/W(t)→e^s uniformly, so use Stieltjes convergence and divide by e^s. Then the compact interval test follows, including its jumps at the endpoints since the limiting measure has none.

One can replace R(t)=log t by any smooth eventually increasing R(t)→∞ with R'(t)→0 (for large t, R(t)<t), keeping T(t)=R(R(t)−1/2). The equicontinuity and the ordered-leaf argument are unchanged; the largest early cutoff is e^R(t), which can grow as slowly as desired but must diverge. This separates the *partner displacement at each marked start* from the size of the shell on which the test is averaged.

The [Armstrong base analysis](https://github.com/eliottcassidy2000/math/blob/02ffd19c63e56ab3d696bd538984723cb65483e1/research/narcissistic-base-counts-gaussian-fibers-and-prime-readout.md) offers a literal toy comparison: after fixing the digit-length stratum, terminal 0/1 partners cancel in a signed count except where interval boundaries cut the pair. Here the analogous useful move is keeping the individual late mark q, then transporting its exact weight before taking the shell limit. This does **not** import Armstrong cancellation into the primes. The [compact exponential taper](https://github.com/eliottcassidy2000/abstract-structures/blob/70512d116526b2912face3c5a870b9c5044be88b/abstract-concepts/hardy-littlewood-single-compact-exponential-window.md) supplies the causal inverse on the new atomic input; the [moving singular-series window](https://github.com/eliottcassidy2000/abstract-structures/blob/6e2387c05390d0ac5fd81786da54b2814d4cab5a/abstract-concepts/hardy-littlewood-moving-window-exact-single-spike.md) quantifies a separate weight-side effect. Neither establishes the asymptotic for the atomic four-prime pool.
