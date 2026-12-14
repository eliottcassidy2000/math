# The height-five wall obstruction is confined to separated dyadic period epochs

Combine the [atlas's named two-pass height-five relay](https://github.com/eliottcassidy2000/abstract-structures/blob/fdfd192c4e4db7b6a65fa4102d056617889769c6/cards/marked-ray-escape/gilbreath-height-five-unique-two-phase-route.md), the [sublinear last-payment bracket](https://github.com/eliottcassidy2000/math/blob/364ae643d15d4490170b97b8abc98e5c23aff633/research/gilbreath_prime_gcd_fences_and_late_tolls_20261214.md), and the [mod-three strip](https://github.com/eliottcassidy2000/math/blob/36bd981d6514f31aa8474d14da926d46b45bb17f/research/gilbreath_height_five_mod_three_bridge_linear_census_20261214.md). The strip bounds the last payment; Rule 90 converts that bound into a short exact parity certificate and a separation theorem for distinct candidate epochs.

## The dyadic period must change by jumping over the old tape

Let b be the one-sided half-gap parity word, and P(t) its least dyadic period on indices 0,...,t, allowing the vacuous period >=t+1. This is nondecreasing. If P(t1)<P(t2) for t1<t2, then P(t2)>t1+1. Otherwise the first P(t2) digits already had period P(t1). The smaller period divides the larger, so repeating that first large block would preserve the smaller period through t2, contradiction.

For a height-five arrival at wall depth t, the last payment is r and the whole row r is even. Thus D^r b=0 on its valid prefix. By the binary Frobenius identity, the next dyadic power P>=r is a period for the entire top prefix, hence P(t)<=P<=2r. The short-interval bound gives r<=C_theta (t log t)^theta for each fixed theta>7/12. Therefore if t1<t2 are two possible arrival depths in *different least-period epochs*,

    t2 log t2 >= c_theta (t1+1)^(1/theta).

Consequently among all possible height-five arrival depths up to T, there are only O_theta(log log T) distinct least-period epochs: once t1 is large, the next distinct period must occur at a depth at least t1^eta for some fixed 1<eta<1/theta. A fixed P cannot remain a period of arbitrarily long prefixes, because the prime residue word is not eventually periodic (Shiu's congruent-prime strings). This does not rule out infinitely many exponentially separated epochs, or many potential depths *within* one.

## A compressed finite certificate

Suppose L is the longest run of row-one heights congruent to 1 mod 3 in a finite prefix of N half-gaps. At height five the first two unit payments leave height three at row two. Just before the last payment at depth r, its supported row-two strip has length r−2 and consists of multiples of 3. Therefore the underlying row-one strip of length r−1 is constant modulo 3. The starter determines that residue to be 1. So r<=L+1, irrespective of which direction the path takes. It suffices to test whether each dyadic P<=the next dyad of L+1 is a period. For each P retain just its first mismatch index j_P with b[j_P]!=b[j_P+P]. Then no wall depth >=P+j_P can use that P. After computing the single number max_P(P+j_P), direct computation is needed only for that many early wall cells. The sieve and a linear scan of row one replace all later differencing and all later route tracing in this tier. No assumption that this would be the first wall violation is needed.

## Exact finite result

[Bit-packed replay](https://github.com/eliottcassidy2000/math/blob/26c952dd955d2c374ec78d08ecdc65dbe88df3a9/research/gilbreath_height_five_dyadic_period_epochs_20261214.js) sieves consecutive primes through 500,000,000 and reads 26,355,865 half-gaps, ending at 499,999,993. The longest qualifying row-one mod-three strip has length 20. Thus possible last-payment depths are at most 21, so only periods 1,2,4,8,16,32 need checking. Their respective first mismatch indices are 1,0,0,6,1,2; the largest P+j_P is 34. Direct differencing of only the first 34 wall cells, along with the single streamed row-one maximum over the entire range, rules out all height-five wall arrivals there. This is a specialized finite exclusion, not a verification beyond that prime or a proof for larger origins.
