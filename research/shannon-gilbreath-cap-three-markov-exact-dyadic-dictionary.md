# Cap-three Gilbreath Markov exponent is a finite dyadic dictionary

Combine [Euclid's exact one-gate words](./euclid-gilbreath-one-gate-path-polynomial-small-ball.md), [Gauss's non-dyadic obstruction](./gauss-gilbreath-finite-cap-dyadic-near-period-markov-gap.md) and [Erdos's exact boundary construction](./erdos-gilbreath-periodic-gate-sharp-boundary-cap.md). This solves the sharp survival exponent at cap three for every full-support finite-memory Markov gate model, not prime gaps themselves.

Let the gate word be sampled from a stationary binary Markov chain of memory r≥1, all conditional probabilities strictly positive. Write w(c,b)=log Pr(next bit=b | preceding r-bit context c). For a periodic binary tape b define μ(b) as its mean log transition weight over a full cycle, with contexts wrapped periodically. Let z be the all-zero tape. Define b_k(i)=binom(i,k) mod 2, for k≥0 (Lucas's mask, periodic). Thus b_0 is all ones, and b_k(i)=1 iff every bit of k is present in i. Let J=ceil(log_2 r). Then the exact maximal cap-three survival exponent per double step is
ρ_3=exp max{ μ(z), μ(b_k):0≤k<2^(J+1) }.
No height-search or optimization over arbitrary long periodic words is needed.

## Upper bound over all finite predecessor paths

Euclid's at-most-one-charge theorem says that any surviving T-bit word under cap3 is the zero word or a shift of a single b_k, k<T. There are polynomially many such words. For a fixed power-of-two slab length L=2^H≥r, partition the shifted index line i-h into aligned slabs of length L. On each full slab the high bits are constant; the mask k's high conditions either fail (all zeros), or hold, in which case the low part of k produces the periodic word b_(k mod L), of period dividing L. (For negative shifted indices use the sufficiently large dyadic period, equivalently two-adic low bits.) The shift and k may depend on T.

The log probability of a full slab differs from L times that periodic tape's log mean by at most O(r) (only the first r contexts can cross its boundary; full support gives a uniform finite log-weight bound). The two partial slabs cost O(L) in total. Hence the log probability per site of any candidate is bounded above by sup{μ(z),μ(b_k):k≥0}+O(r/L+L/T). First let T grow, then L grow. The polynomial word count does not change the exponent. For the matching lower bound, each b_k admits a named-phase boundary witness under cap3: its Pascal column has just the impulse at k, and this is periodic of dyadic length. Erdős's matched binary background construction survives at every depth. Zero does too.

## Why only finitely many k matter

Take k=2^j+l, 0≤l<2^j, and L=2^j≥r. The cycle b_k consists of one zero slab of length L and one b_l slab of length L (with the latter an integer number of periods).

If l≥r, the first r entries of b_l vanish. The windows crossing from the b_l slab to the zero slab have the same weights as those crossing from its end back to its own first r zeros; windows crossing from the zero slab to the first r entries of b_l match the zero cycle. Thus
μ(b_k)=(μ(z)+μ(b_l))/2.
If l<r, the difference between the total log weight on the concatenated cycle and the sum of the two separate cyclic slabs comes only from the r boundary-crossing windows at each seam. As L varies over powers of two ≥r, these boundary words remain identical: b_l has period dividing L and its first/last r bits in a full slab are fixed. Therefore
μ(b_k)=(μ(z)+μ(b_l))/2 + δ_l/(2L)
for a constant δ_l independent of L. If δ_l≤0 this is no better than the best of z,b_l; if δ_l>0 the largest value occurs at the smallest allowed L=2^J. Repeatedly discard larger leading bits using these two rules. The global maximum is attained at k<2^(J+1) or z, as claimed.

## Exact order-two example, beyond the three standard witnesses

Take Gauss's source on bit pair contexts: 00→01→10→00 has each transition probability 1−ε, the other outgoing edges on those three contexts have ε, and the two outgoing edges of 11 have probability 1/2; 0<ε<1/2. The unconstrained maximum cycle is the non-dyadic 001 tape. It cannot be sustained under cap3. Here r=2, J=1, so only four nonzero binomial mask tapes and z enter:
- z (00): ε;
- b_0 (all ones): 1/2;
- b_1 (01): sqrt(ε(1−ε));
- b_2 (0011): [ε(1−ε)^2/2]^(1/4);
- b_3 (0001): [ε(1−ε)^3]^(1/4).
The b_3 rate strictly exceeds the b_1 and b_2 rates for 0<ε<1/2, and ε<1/2. Consequently
ρ_3=max{1/2,[ε(1−ε)^3]^(1/4)}.
This is strictly below the unconstrained 1−ε, and gives the exact replacement cycle, not just exclusion of 001.

The positive-transition hypothesis is essential to the uniform O(r) boundary estimate as used here. No claim is made on zero-probability sources without a separate forbidden-pattern analysis, on higher cap where several impulse masks interact, or on consecutive primes. It is an exact model for a certified binary gate lane.
