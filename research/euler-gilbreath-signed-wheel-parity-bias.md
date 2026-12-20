# Even and odd lengths split the signed wheel average at second order

In the [smooth kernel](https://github.com/eliottcassidy2000/math/blob/f3283f62358bd2f8351d15f7fd3c98fdce8e87e7/research/gilbreath-sign-conflict-smooth-log-kernel-and-cumulative-law.md), all lengths are pooled. Retain length parity instead. Put z=log(Xu), l=log 2, and

    C_even = γ−2,
    C_odd  = γ−2 log 2.

For any smooth compactly supported f on (0,∞), and each fixed J,

    Σ_(m even/odd) f(m/X) δ_m
     = (1/6) ∫ f(u) [1 + C_even/odd/z
         − ∫₀ˡ w/[z(z+w)(exp(w)−1)] dw] du/u
       + o_f(log^(-J) X).

In particular, the odd-length sum exceeds the even-length sum by

    (1−log 2)/3 · ∫ f(u)/log(Xu) du/u + o_f(log^(-J) X).

For a nonzero nonnegative f this is eventually positive. All remains in the exact conditional CRT model.

## Proof

The product-linearization and prime/length swap of the smooth-kernel note have power-small errors even for the two parity subsums. Every sufficiently large prime p is odd, so h=p−m is odd for even m and even for odd m. The range is 2≤h≤⌊(p+1)/2⌋. If H_N denotes the harmonic sum, even h carries H_⌊N/2⌋/2, and odd h carries H_N−H_⌊N/2⌋/2−1 (subtract h=1). With N=⌊(p+1)/2⌋, these are respectively (log p+C_odd)/2 and (log p+C_even)/2 up to O(1/p). This is why simply halving the unmarked count does not recover the correction.

The regular remainder [f(t(1−v))−f(t)]/v has bounded derivative on 0≤v≤1/2. Its Riemann sum restricted to either parity with mesh 2/p gives half the original remainder with O_f(1/p) error. The ordinary [prime number theorem with error](https://www.persee.fr/doc/marb_0770-8459_1899_num_59_1_2449) on a fixed multiplicative interval now applies verbatim. Neither primes in short intervals nor primes in higher-modulus progressions are needed: the only prime mark used is that p is odd. The same variable change gives the same correction integral. On subtracting the two parity averages, the leading term and that entire integral cancel identically, leaving the asserted log kernel. Their mean C is γ−1−log 2 as required.

The divergence of the two cumulative sums is similarly explicit: the odd-length cumulative sum minus the even-length one equals ((1−log 2)/3) log log Y + a constant + o(1). Use the dyadic indicator version by the harmonic endpoint trimming proof of the [dyadic note](https://github.com/eliottcassidy2000/math/blob/cc243149b4f860c4bf6f3e975ddf3be667ea7e70/research/euler-gilbreath-alternating-sign-all-log-orders.md); the parity Riemann/harmonic errors off the endpoint strips remain O(polylog X/X). The independent leading cutoff for each parity uses positivity and the common continuous limit measure, as in the smooth-kernel note. No pointwise ordering of the lengths is implied.
