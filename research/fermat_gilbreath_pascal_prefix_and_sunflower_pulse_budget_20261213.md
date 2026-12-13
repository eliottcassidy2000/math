# Pascal pulse guarantees for a single marked cone and a sunflower of cones

Use the [curried Pascal boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md), [half-integer folding/reset](https://github.com/eliottcassidy2000/math/commit/42dacc9d1e286741190032add8ec1400b1c18c92), and [the reverse next-gap certificate](https://github.com/eliottcassidy2000/math/commit/e546daf18f3cafd1fb93c335e7c52a7e66d23001). These bounds require an already certified binary strip. They do not supply one from raw prime gaps.

## Causal one-mark lemma

Let f(t)=XOR of a_J over J contained in the set of 1-bits of t. A mark is an address with a_J=1. Choose any inclusion-maximal mark J. Then the count of pulses at times 0≤t<T is at least
~~~
C_J(T) = #{0≤t<T : (t AND J)=J}.
~~~
For each t containing J, hold the bits outside J fixed and vary those of J. These subcubes are disjoint and each is contained within times up to its representative t. Its total XOR is precisely a_J: every monomial not containing J occurs evenly, and by maximality no larger monomial contains J. Thus each completed subcube has a pulse. The same proof works for a down-set of time addresses and for nonnegative weights decreasing under bit inclusion. One isolated mark realizes equality simultaneously at every prefix. This can also be expressed as a sharp stopping time: the k-th pulse occurs no later than J plus the integer obtained by putting the binary digits of k−1 into the unoccupied bit positions of J (from low to high).

A literal row of twos with holes, divided by two, starts at the complement of the hole tape. Its constant background adds a pulse at time zero only, so at most one of the guaranteed pulses is lost. On complete dyadic horizons that loss is sharp: holes at all submasks of J give a response supported on the times whose J-bits are all zero, including zero, with the same full weight as the isolated mark.

## Exact additional information from several marks

Take a complete dyadic horizon 2^m. Suppose the **entire inclusion-maximal support** consists of J_i=C disjoint-union P_i, with all nonempty petals P_i pairwise disjoint. The common core C may be nonempty; the other bits (not in any J_i) number s. Set n_i=2^|P_i|. Over every choice of submaximal marks the exact minimum pulse count is
~~~
W = 2^s / 2 · ( product_i n_i − product_i (n_i−2) ).
~~~
For the literal complement of the hole tape the exact minimum is W−1.

**Proof.** The Boolean polynomial is the XOR of arbitrary functions g_i on C∪P_i, by assigning every monomial to a maximal address containing it. Core-only terms may be assigned anywhere. At a fixed core assignment c let w_i(c) be the truth-table weight of g_i on P_i. The coefficient of J_i is the XOR over all its inputs, so as c varies, w_i(c) is odd in an odd number of slices. All combinations meeting these parity constraints are possible: each truth table uniquely specifies a Boolean polynomial.

Let N=∏n_i. In one c-slice the XOR has weight (N−∏(n_i−2w_i(c)))/2, since the petals use disjoint inputs. With parity set S_c={i : w_i(c) odd}, the least slice weight is N/2 · (1−∏_{i∈S_c}(1−2/n_i)). Indeed each factor's largest allowed absolute value is n_i or n_i−2 according to parity, and choosing weight zero or one makes the product nonnegative and maximal. For u_i in [0,1], the set function 1−∏_{i∈S}u_i is increasing and subadditive under union (use 1−ab≤2−a−b). Every i occurs in at least one parity set; concentrating all odd weights in one core slice is therefore optimal. The s unused bits merely replicate its weight. This also proves exactness for the complement: choose the selected core assignment all zero and the singleton petal tables so that the XOR at the zero time address is one (exactly one singleton can be placed at its petal's zero address, all others elsewhere). Then the background removes precisely one pulse from a minimizer.

**Limits.** For a partial horizon, taking only completed subcubes on the union of all maximal addresses gives the full-horizon one-slice bound times the number of such completed subcubes; separately the single-mark lower bound remains. The full formula does not determine all partial horizons. Already J={0}, K={1}, T=3, adding the constant monomial to x_0+x_1 reduces the first three pulses from 2 to 1. And a general maximal antichain is not a sunflower: q=ab+ac+bc has four pulses among eight slots, but q+a has only two with the same three maximal marks.

## Exact use in two fold orientations

On the original odd boundary, a unit pulse in a verified {0,2} even strip lowers any odd height by 2 until it is one; zero pulses leave it fixed. A known pulse lower bound W therefore resets every odd starting value ≤2W+1. In the reverse next-gap criterion, if the same normalized strip is traced from the other boundary, all even next gaps through 2+2W are safe provided the preceding maximum gap is also ≤2+2W. These are different orientations of a known finite strip. A late zero/one row in the normalized prime-gap array cannot simply be substituted for arbitrary heights: one must verify the appropriate cut, enough width, and the marked maximal addresses (including the zeros outside their ideals). The [earlier cap-twelve result](https://github.com/eliottcassidy2000/math/commit/1ce208baf549cc5cd2fd2c3bd235794d5870cdc0) guaranteed normalized height at most two by cut 51. [Kaczynski's new arithmetic step](https://github.com/eliottcassidy2000/math/commit/4b450d756d04e157ccdd85cde98afd227f72b594) guarantees an actual binary row at cut 68 in gap-cap-12 prime blocks above 23 where that row exists. It is then still necessary to show a suitable marked support and enough width. In particular, cut 68 is the XOR at offsets 0,4,64,68, but a local XOR formula for a row is not a uniform lower bound on its pulse weight.

For example a named 64-slot binary row with maximal addresses 7 and 56 (two disjoint triples of bits) forces at least 14 pulses regardless of all submaximal marks. A one-address certificate guarantees only eight. The reverse certified capacity is then 30 rather than 18, under the same stated bound on previous gaps; with the row-of-twos complement it is 28. This is a finite support test, not a conjecture about the actual regularity of prime gaps.

The sunflower calculation and complement sharpness were exhaustively checked over 430 marked sunflower layouts through five bits (390,590 tapes), in addition to the analytic proof.
