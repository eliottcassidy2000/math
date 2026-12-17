# Period 37: XOR erasure repair costs two, six, or nine bits

Use a fixed, perfectly calibrated period-37 sign frame as in the [quadrilateral fault census](https://github.com/eliottcassidy2000/math/blob/ea09b1de99ef6bf00d1091b6872e5c4b3143c732/research/weil-period37-perfect-sheet-gauge-fault-distance-and-vertex-sidecar.md). For one flagged erasure of a sign or a supplementary bit, replace raw vertex membership probes by XORs of memberships. The exact supplementary widths are:

| Constraint on the XOR bank | Minimum |
|---|---:|
| None | 2 |
| Intertwines Frobenius with some linear output action | 6 |
| Frobenius must permute the physical output wires | 9 |

This holds both for ordered cyclic colors and for an unordered color bag, in every clean-perfect frame for the corresponding color mode. The observation is one known fixed calibrated frame, with one read erasure. It is not the [arbitrary shared calibration-drift model](https://github.com/eliottcassidy2000/math/blob/1dcde427c20072f621c5b732c70d9c48d32eca15/research/hardy-period37-common-drift-linear-sidecar.md), the [unknown single-frame phase](https://github.com/eliottcassidy2000/math/blob/ec277856670a43ed7f820e6942f9d3f15f780e6e/research/gilbreath-period37-hidden-frame-equivariant-membership-quotient.md), or a wrong-bit guarantee.

## The three exact obstructions

Let D be the set of vertex symmetric-difference masks of ambiguous color pairs at **sign distance one** in the calibrated frame. All other competing pairs already have full report distance at least two. A supplementary bank takes total distance to two iff its kernel misses D. In particular erasing a supplementary probe does not confuse any pair, because the unchanged four signs already separate cleanly.

By the Frobenius orbit description of the perfect gauges there are only three representative computations: ordered at gauge 29726, ordered at 70844, and bag at 70844. In physical vertex order (bit i−1 for vertex i), explicit two-row banks are respectively (2,81920), (5,202752), and (206,175112). All three sets D contain the masks 25195, 75406, 83173, whose XOR is zero. One XOR would have to give 1 on all three, a contradiction. Transport the argument to the other perfect gauges by the Frobenius permutation.

Now order the vertices around the 18-step Frobenius cycle as

    1,2,4,8,16,5,10,17,3,6,12,13,11,15,7,14,9,18.

The source is the cyclic module F₂[x]/(x^18−1). A linear intertwiner has invariant kernel, hence its rank equals the degree of a monic divisor g of x^18−1, and its kernel consists of multiples of g. In all three cases the physical mask 25195 becomes the polynomial bit mask 57927 in orbit order. It is divisible by x^6+1, bit mask 65. Every divisor of degree less than six divides x^6+1: the other primary factor is the irreducible x^6+x^3+1, since 2 has order six mod 9. Thus every smaller intertwiner misses this same difference. The remainder modulo x^6+x^3+1 (mask 73) sees all masks in D, giving six. This output action need not be a wire permutation.

If the physical wires themselves permute, their cycles of length less than nine have lengths dividing six. Indeed Frobenius on the source has order 18; a longer nominal period on the wire labels still yields a coefficient sequence of period dividing both its orbit length and 18. Every row in a bank with fewer than nine wires is then 6-periodic, and so annihilates the same mask 57927, whose three-block XOR modulo x^6+1 is zero. Nine wires work: in orbit coordinates read the nine antipodal membership XORs (coefficient masks x^j+x^(j+9), 0≤j<9), which rotate among themselves. Their kernel is precisely divisibility by x^9+1 (mask 513), and no member of D lies there.

## Exact certificate for the finite masks

Use the two-candidate fiber rows from the [fault-distance replay](https://github.com/eliottcassidy2000/math/blob/ea09b1de99ef6bf00d1091b6872e5c4b3143c732/research/weil-period37-perfect-sheet-gauge-fault-distance-and-vertex-sidecar.md). For each mode let `rows` have (V,pairs) with V the physical vertex mask and pairs four (m,y) sign-distance equations. Append:

```python
orbit=[1,2,4,8,16,5,10,17,3,6,12,13,11,15,7,14,9,18]
def change(D): return sum(((D>>(v-1))&1)<<i for i,v in enumerate(orbit))
def rem(a,b):
    while a.bit_length()>=b.bit_length():
        a ^= b<<(a.bit_length()-b.bit_length())
    return a
for gauge,bank in ([(29726,(2,81920)),(70844,(5,202752))]
                   if ordered else [(70844,(206,175112))]):
    D={V for V,E in rows if sum(((gauge&m).bit_count()&1)^y for m,y in E)==1}
    assert len(D)=={(True,29726):12,(True,70844):18,(False,70844):54}[ordered,gauge]
    a,b,c=25195,75406,83173
    assert {a,b,c}<=D and a^b^c==0
    assert all(any((x&v).bit_count()%2 for x in bank) for v in D)
    assert change(a)==57927 and not rem(change(a),65)
    assert all(rem(change(v),73) and rem(change(v),513) for v in D)
```

The [rooted tournament cut code](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md) supplies the language of measured difference masks. The odd linear relation proves a scalar obstruction, the invariant ideal prices an equivariant quotient, and the period-six witness separately prices physical output wiring. None of the three prices identifies the calibration or proves a statement about the actual prime array.
