# Feedback saves a pooled parity read, even with no physical reread at one lie

**PROVED, scoped finite diagnostic.** Use the [twelve-input Pascal rise clock](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md). Distinguish its actual four-toggle word from every word of weight at most three. A pooled query is any binary linear form on the raw input; subtract its known response on the reference word. The invertible Pascal transform makes every linear toggle-coordinate form available. The [fixed pooled analysis](https://github.com/eliottcassidy2000/math/blob/e395ef865d52e259d1bd02d2e850ee55f1cf5663/research/heraclitus-gilbreath-pascal-pooled-noise-exact-griesmer.md) gives the exact fixed budget G(2t+e+1), where G(d)=d+ceil(d/2)+ceil(d/4)+ceil(d/8), t counts silent lies and e announced erasures. The adaptive budget with rereads is exactly **G(t+1)+t+e**. In particular, one lie costs **six**, even if all physical pools on each branch must be distinct. Five is impossible even with rereads.

## General feedback law with rereads

Lower bound: put e erasures first, then follow the all-reference transcript. After G(t+1)-1 non-erased queries, restriction to the four marked coordinates has either a nonzero kernel or a nonzero response of weight at most t by the dimension-four Griesmer bound. This difference is realized by deleting a nonempty subset of the four actual toggles, hence by a genuinely bad word. If the policy halts earlier the same argument applies to its shorter bank. The bad word can report reference answers thus far within its lie budget. From then on, give its truthful responses for at most t further queries. The reference can mimic that suffix with at most t lies, even though the queries now depend on the transcript. Thus e+G(t+1)-1+t attempts cannot suffice.

Upper bound: take the sharp fixed code of distance t+1 on the four marked toggles, retrying erased reports. It detects every bad word since any such word misses a marked toggle. Recheck each reported mismatch until it yields a reference answer; accept only if all mismatches clear within t non-erased rechecks. If the reference is true, j initial mismatches and subsequent repeated mismatches together cost at most t lies, so j successful rechecks fit. For a bad word with h truthful first-bank mismatches, j reported first-bank mismatches, and r in both sets, a false acceptance requires at least h+j-2r lies in the bank and r more during rechecks. Thus it requires at least h+j-r >= h >= t+1 lies. Charge erasures once, in either phase.

## One lie without rereading: keep a marked outsider per report

In the four-coordinate quotient alone, an initial systematic parity-check bank gets stuck: on a unit syndrome, a fresh linear form cannot agree with the disputed check on every weight-two response in its star. Those four response vectors are independent in the even-weight length-five code. But the other eight toggles are still physical coordinates, and five of them supply a sidecar.

Write a candidate's difference from the reference as (x,u), with x its four missing marks and u its outside toggles. Every bad candidate satisfies wt(x)>wt(u). Give five distinct outside coordinates the images 0,e1,e2,e3,e4 in F_2^4, and assign image 0 to the remaining three. Let L be that linear map on outsiders. Query the four coordinates and total parity of z=x+L(u). (On actual input this means subtracting the known reference response.) For bad candidates z is nonzero since wt(L(u))<=wt(u); its five-bit codeword has weight at least two.

With no discrepancy accept; with two or more reject. With one discrepancy, recheck the disputed form **plus** the physical outside coordinate of image ei if the ith systematic report was disputed, or the designated image-zero outside coordinate if parity was disputed. This is a fresh physical pool, distinct from every initial one by invertibility and its marked-coordinate restriction. Accept iff the fresh report agrees with reference. For a bad candidate with just one reported discrepancy, the lie was spent in the first five and its actual codeword has weight two, with a 1 at the disputed position.
- For systematic i, z contains ei and wt(z)<=2. If that designated outsider were present, XOR it first in x=z+L(u): it removes a 1 and leaves at most one. The other wt(u)-1 outsiders can then raise weight to at most wt(u), impossible.
- For total parity, wt(z)=1. A present designated zero-image outsider contributes nothing, so again wt(x)<=1+wt(u)-1, impossible.

The fresh form therefore reads exactly the disputed truth on every surviving bad word, without needing to be the same physical query. On the reference it reads the reference answer and the one lie is already spent. This uses the strictly lower total weight of a bad word, not a parity identity on arbitrary input words. For example a four-toggle nonreference word could trade one marked toggle for its matching outsider and map to z=0; this diagnostic does not separate that larger alternative class.

## Tiny replay

In local ordering put the four original marked toggles first and use outsider images 0,1,2,4,8,0,0,0. Test the 299 alternatives (sum of binomial coefficients for weights 0 through 3) and the reference. The following checks 2,100 reference/candidate and fault-position pairs. Apply the inverse transpose coordinate map as usual if reading original raw input rather than toggle coordinates.

```python
Q = [33, 66, 132, 264, 495]
spare = [5, 6, 7, 8, 4]
p = lambda a, b: (a & b).bit_count() % 2
for y in range(4096):
    if y != 15 and y.bit_count() > 3:
        continue
    for lie in range(-1, 6):
        hit = [i for i, q in enumerate(Q) if p(y ^ 15, q) ^ (i == lie)]
        ok = not hit
        if len(hit) == 1:
            i, = hit
            q = Q[i] ^ (1 << spare[i])
            assert q not in Q
            ok = not (p(y ^ 15, q) ^ (lie == 5))
        assert ok == (y == 15)
```

The proof concerns certifying the finite seed diagnostic from coarse pooled data. It does not make those pools short intervals, establish prime adjacency beyond the inherited tape, or bound Gilbreath at unbounded depth. A further constrained question is how sparse these six pools can be after Pascal inversion.

## Addendum: only one outsider, with all five opening pools fixed

The earlier construction placed a spare on each branch. In fact only **one** is needed, without adapting any of the first five questions. This is a nonbranching-opening variant of the [independent one-spare strategies](https://github.com/eliottcassidy2000/math/blob/eb6fd29fba7dce72c152b9f3b389d0a7b0bfdef8/research/fermat-gilbreath-pascal-six-distinct-pooled-one-lie.md).

Ask for the four named bits (x_i), then their XOR **including** the one designated spare (u). If exactly one report disputes the reference, recheck that same form with (u) toggled in or out. Accept on zero discrepancies, or when the single discrepancy clears on its fresh check; otherwise reject.

When (u=0) a bad input has nonzero (x) and the five truthful responses have even weight at least two. When (u=1) a bad input has |(x)| at least two, and its response weight is the least odd integer not below |(x)|, hence at least three. So any bad input still consistent with a single reported discrepancy must have (u=0), and its lie is already spent. The updated physical query is then truthful and retains the disputed discrepancy. The proof works for any number (k\ge2) of marks, a reference of weight (k), and alternatives of weight at most (k-1). The fixed opening followed by its one fresh repair takes (k+2) reads. The all-zero lower bound gives (k+2) even if rereads are allowed: fewer than (k+1) initial binary forms cannot give a (k)-dimensional distance-two code on the deletion cube.

For the replay above replace Q by [1, 2, 4, 8, 31] and spare by [4, 4, 4, 4, 4]. All 2,100 checks pass. At two lies, an exact enumeration of extensions of the particular seven opening forms [1,2,4,8,7,11,13] by one or two outside coordinates found no nine-query fresh policy with that fixed opening. This is a restricted search, not a lower bound on general adaptive policies.
