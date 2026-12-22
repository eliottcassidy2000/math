# Two wrong phases: optimal mean prefix length is 183/32 bits

Use the same six phase reads as in the [exact 52-symbol result](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/research/gilbreath-1440-two-wrong-phases-exact-52-symbols.md), with a separately trusted checksum and two unannounced errors. Give the 128 switch words equal weight, not the 152 possible phase vectors. If checksum symbols are represented by a binary prefix code, the exact minimum expected length is 183/32 = 5.71875 bits. This holds even if more than 52 checksum symbols are allowed.

The compatibility-graph certificate in the linked result gives at most 24 classes of size three and no larger classes. Its partition into 24 triples and 28 pairs maximizes every descending partial sum of class sizes: that sum is at most min(3k, 2k+24, 128) for the first k classes, with equality for this profile. For any rival prefix code first order its lengths from shortest to longest and give them to its classes in decreasing size. Transfer the shortest 52 codewords to the 52-class partition in the same order (all rivals have at least 52 classes). Zero-pad the size profile when necessary. Summation by parts with the nondecreasing lengths proves that this transfer cannot increase the mean. A subset of the rival codewords remains prefix-free. Thus the extremal size profile suffices for the optimization.

For a direct certificate on code lengths, let l be the length assigned to a class of size a, where a=2 or 3. For every nonnegative integer l,
```
    2l + 192*2^(-l) >= 15
    3l + 192*2^(-l) >= 21.
```
The difference between consecutive values of the left side is a−192*2^(-l-1). The first is minimized at length six, the second at lengths five and six. Summing over classes and applying Kraft gives total weighted length at least 28·15+24·21−192=732. For attainment assign length five to 12 triples and length six to the 40 remaining classes; the Kraft sum is one. Divide by 128 to obtain the stated mean.

The optimal XOR-linear checksum has 64 equal-size classes, so its own minimum expected prefix length is 6 bits. The nonlinear saving is therefore 9/32 bits per uniformly drawn word. This is a storage statement for the specific coarse phase certificate, not a new claim about prime realization or Gilbreath's conjecture.
