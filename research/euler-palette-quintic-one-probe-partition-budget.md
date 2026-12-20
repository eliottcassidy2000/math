# The quintic one-probe budget has zero, one, or two discounted codes

Combine the [quintic orbit census](https://github.com/eliottcassidy2000/math/commit/6d42126b873ca38246e96d7d2ca111eba9b0d028) with the [quartic one-probe rule](https://github.com/eliottcassidy2000/math/commit/3da68c946c780444eea802e5558aca83d0069abf). In the same two-central-relator Fourier pencil model, one exact probability distinguishes all quintic palette types with minimum generator count \(10B\), where the finite partition budget \(B\) below has **at most two** exceptional terms.

Let \(f=f_p\) be the number of exceptional quintic types (0, 1 or 2), and \(N=(p^2+1+4f)/5\), \(s=N-f\). Let the multiset of all partition weights, including the empty partition, be \(w_1\le w_2\le\cdots\), and \(W_s=\sum_{i=1}^s w_i\). Then:
- If \(f=0\), \(B=W_s\).
- If \(f=1\), \(B=W_s+\lceil w_{s+1}/5\rceil\).
- If \(f=2\), use the exact minimization below, which includes the small-weight distinctness exception.

## Uniform exact rule and proof

For \(f=2\), minimize over two distinct physical partitions \(H_1,H_2\), of weights \(h_1,h_2\), the sum \(h_1+h_2\) plus the \(s\) cheapest ordinary partition weights after excluding the two particular partitions \(5H_1,5H_2\). Here \(5H\) means repeating each part five times. This optimization becomes a one-dimensional list calculation: use the first \(s+2\) partitions with any fixed tie order, evaluate the exclusion cost using that list, and search only pairs with \(h_1+h_2\le \lceil b/5\rceil+\max(2,\lceil b/5\rceil)\). This range suffices because at weights \(h=\lceil b/5\rceil\) and \(\max(2,h)\) one can choose two distinct partitions with encoded weights at least \(b\); an exclusion at a tie at \(b\) cannot raise the first-\(s\) sum. Since the ordinary cost is always at least \(W_s\), no larger exceptional weight sum can improve the answer.

In the Fourier pencil, an irreducible quintic with half-drop \(u\) contributes a part of size \(u\); the generic rank requires \(10u\) generators per part by the principal Pfaffian divisibility argument. Conversely an alternating companion block realizes that cost. Each exceptional orbit sees five roots and each ordinary orbit sees one, so after the usual geometric-series normalization the ordinary code is its partition and the exceptional code repeats each part five times. The base used for the encoding has no carry, as in the quartic proof. Each class has at least \(|\mathrm{PGL}_2(\mathbb F_p)|/5\) irreducible quintics, enough for attainment: the maximum needed partition weight is at most \(b\), which is at most \(s+1=O(p^2/5)\). Distinct irreducibles within one type supply its distinct part instances. This is an exact probability oracle budget, not a sampling or arithmetic primality result.
