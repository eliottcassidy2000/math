# The largest meet-closed bank inside consecutive Lucas time labels

The [exact meet-closure theorem](https://github.com/eliottcassidy2000/math/commit/6432c85b2af8cd0d39ceb7bbe8035dc07655fd56) says a prescribed bank separates into disjoint pulse prices iff its time labels are closed under bitwise AND. Hardy's [consecutive closure formula](https://github.com/eliottcassidy2000/abstract-structures/blob/b753246d175e165ab816b2e052af55f33328d453/cards/marked-ray-escape/lucas-consecutive-meet-closure-exact-size.md) tells how much is missing if we complete the whole bank. Here is the dual option: **discard as few observed labels as possible** to get exact separation without any unknown coordinates. This is a structural budget, not a numerical prime toll bound.

For an interval \(I=[a,a+K-1]\) of nonnegative integers, the largest cardinality of an AND-closed subset is
\[
 F(I)=\max_{t\in I} \#\{x\in I:t\subseteq x\},
\]
with bitwise subset notation. The maximizing set can be found in \(O((\log(a+K+1))^2)\) bit-DP arithmetic operations from the endpoints, without enumerating all subfamilies. The exact worst-case guarantee for \(K\ge2\) is
\[
 \min_a F([a,a+K-1])
 =\min_{1\le u<K}\max\left(2^{\lfloor\log_2 u\rfloor},\,K-u\right)
 =\min_{d\text{ dyadic}}\max(d,K+1-2d),
\]
and for \(K=1\) it is one. In particular the guarantee oscillates between one third and one half of the bank size, up to rounding. For \(K=3,8,11,12,16,23,31,32,47,64\) the exact guaranteed sizes are \(2,4,4,5,8,8,16,16,16,32\), respectively.

## The least label determines a maximal bank

Any nonempty meet-closed subset contains its total AND \(t\) and consists of supermasks of \(t\). Conversely all supermasks of \(t\) in the interval form a meet-closed bank: the meet is numerically at least \(t\ge a\) and at most either input, hence remains in the interval. This proves the formula, and also works for maximizing a sum of *nonnegative* label weights rather than cardinality.

To find \(t\), first strip the common high prefix of the interval endpoints. It suffices to try \(a\) and the following \(O(\log(a+K+1))\) candidates: copy the bits of \(a\) above a zero bit, set that bit, and clear all lower bits; discard candidates outside the interval. Indeed for any \(t>a\), clear the bits below its highest differing bit from \(a\). The result is one of these candidates, is still \(\ge a\), and is a submask of \(t\), so its bank contains that of \(t\). Count supermasks at most \(a+K-1\) by the usual binary digit DP: at each bit keep whether the prefix equals the upper bound, allow only 1 at compulsory positions, and both choices at the others. No lower-bound state is needed because every supermask of the candidate is already \(\ge a\).

## Sharp worst interval and the two overhead prices

Split at the highest differing bit of the endpoints; after stripping the common prefix this gives a suffix of the lower half of length \(u\) and a prefix of the upper half of length \(v=K-u\). The prefix is meet-closed: its low-bit suffix is an interval starting at zero, and meets keep the common leading bit. The lower suffix has best closed bank of size \(d=2^{\lfloor\log_2 u\rfloor}\). It contains the last dyadic block of length \(d\). For the upper bound, restrict to the smallest aligned dyadic block containing the suffix. If \(u=d\), there is nothing to prove. Otherwise that enclosing block has size \(2d\), and its relative zero is absent. The minimum of a nonempty closed subbank must then require at least one of these low bits, leaving at most \(d\) supermasks in the enclosing block.

So at least \(\max(d,v)\) labels can always be separated. For each \(u,v\) realize equality by choosing a split bit \(B\) with \(B-u>v-1\) and taking the consecutive window \([B-u,B+v-1]\). The meet of any lower-half label and upper-half label has low value at most \(v-1\), below the window; no closed bank can cross the split. Thus this lower guarantee is exact, with arbitrarily high split bits allowed. Minimizing over \(u\) gives the stated formula (for a fixed dyadic \(d\) one takes the largest available \(u\le2d-1\)); allowing larger dyads in the second minimum cannot improve it. Equivalently the minimum number of observed consecutive labels that guarantees **some** separable subset of size \(g\ge2\) is exactly
\[
                 (g-1)+2\cdot 2^{\lfloor\log_2(g-1)\rfloor}.
\]

There is a different overhead for keeping **all \(K\) labels consecutive** inside a larger bank. A \(K\)-interval is itself meet-closed iff its first label \(a\) is divisible by \(L=2^{\lceil\log_2 K\rceil}\). The forward direction follows by contraposition: if \(a\) has a smaller lowest set bit \(d<K\), the pair \(a,a+d\) is in the interval but its meet \(a-d\) is not. The backwards direction stays within one aligned \(L\)-block and starts at low zero. Thus a consecutive block of \(K+L-1\) observed labels always contains a closed consecutive length-\(K\) interval, and \(K+L-2\) does not guarantee it. Here alignment of prime-phase reads and all other pulse constraints still need to be checked; the two overhead numbers price only the Lucas/AND-label banking choice.

For a selected bank, invert its zeta matrix on the measured low-phase words. Every physical pulse restricts to zero or to exactly one retained meet coordinate, even if it was supported on omitted blocks too. Therefore the sum of the retained disjoint low-word prices is a legal lower bound. Largest cardinality need not maximize measured pulse price; the result supplies the best possible size guarantee without inspecting the data.

Archive routes: [the dyadic electrical metagraph](../05-knowledge/results/session36_information_curl_contexts_20261023/metagraph/DYADIC-ELECTRICAL-METAGRAPH.md) groups support by its actual dyadic address; [boundary-state gluing in AP shells](../01-canon/theorems/THM-4116-boundary-state-gluing-and-ap-odd-shell-tree-synchronizers.md) keeps ordered boundary support rather than assuming independent interiors; [the level-11 space–iteration exchange](../05-knowledge/results/cauchy_level11_exact_space_iteration_frobenius_palette_20261211.md) distinguishes buying more physical states from spending more phase depth. Exhaustive integer intervals with \(0\le a<256\), \(1\le K\le64\) agree with the worst-case formula by direct supermask count.
