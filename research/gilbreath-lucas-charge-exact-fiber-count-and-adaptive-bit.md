# Gilbreath local Pascal charge: exact distinct-table count and conditional bit

Kaczynski, 2026-12-21. Extend [Gauss's short register](https://github.com/eliottcassidy2000/math/blob/7cd31c888640d2d660bc3260cf656b1f17223e70/research/gauss-gilbreath-local-charge-low-bit-catalog.md) and [Euler's least-period law](https://github.com/eliottcassidy2000/math/blob/2087d563aace403a82e4186a98b3f58c611790bb/research/euler-gilbreath-local-charge-exact-lucas-period.md). Their maximal distance register is j mod 2P, where s>=2 is local syndrome width and P=2^m is the least power of two >=s. The extra bit is not needed for most low addresses. Here is the exact classification of *all* equal tables.

Write a=j mod P. For a<P-1 let H be the highest power of two whose bit is zero in a (ignoring bits >=P); write a=P-2H+t, 0<=t<H. Then
```
C(a;.) = C(a+P;.)  iff  s < P-t+1.
```
For a=P-1 the two tables always agree. Tables at different a never agree. Consequently the exact number of distinct tables is
```
N(s) = P + sum_(h=0)^(m-1) max(0, 2^h-P+s-1).
```
At s=P/2+1, N=P. At s=P, N=2P-1-m, even though the least distance period is 2P for P>=4. A lookup may encode the m low bits plus the next bit **only if** t>=P-s+1 and a is not all ones. The split fraction under a uniform distance address is (N-P)/P. These are exact fibers: each has multiplicity one or two.

## Why low bits are never lost

A nonzero syndrome is a weight-one table entry exactly when it is a nonzero length-s column pattern from the zero-padded Lucas support S_j={k: k&j=k}. Knowing the full charge table is equivalent to knowing that set of patterns: the minimum charge is the shortest XOR expression in the set. For each 2^i<s, the bit i of j is one iff a length-s column contains two ones separated by 2^i. If the bit is one then 0 and 2^i are in S_j. If the bit is zero, every element of S_j has residue less than 2^i modulo 2^(i+1), so two cannot differ by 2^i. Since P/2<s, these tests recover every bit below P. Thus distinct a cannot alias, even if one has the extra high bit and the other does not.

## Exact rule for when the high bit matters

Fix a<P-1 and use H,t as above. The consecutive high one-bits in a give a repeated bank: S_a consists of N=P/(2H) identical copies of S_t, translated by 2H i for i=0,...,N-1. S_(a+P) is precisely the same bank with 2N copies. Each copy is supported within [0,t], and contains both endpoints. Its pitch B=2H is strictly above 2t.

In the longer bank, a window seeing points in N+1 or more copies must have endpoint separation >=NB-t=P-t. If s<P-t+1 this is impossible. Every shorter window can be translated into the original bank, preserving its zero-padded pattern. For an interior window place the consecutive copies intersected inside the N available copies; any omitted neighboring copies carry no points within the window. If the window crosses a true outer boundary, align to that same boundary (it cannot cross both in the long bank since s<=P). Zero windows do not matter. Conversely all old windows are present in the longer bank: for windows containing points and seeing <=N copies, interior patterns and outer-boundary patterns are reproduced by the same consecutive-copy alignment. More explicitly an old window seeing both true boundaries might seem exceptional, but its width s<=P prevents it from containing a point of a forbidden neighboring copy on both sides: the closest such points are -B+t and P, a distance P+B-t>P. Align the side needing the missing neighbor to the respective outer edge, or align anywhere if neither does. Thus the pattern sets agree below the threshold.

If s>=P-t+1, select the point t of the first copy and the point P of the (N+1)-th copy of S_(a+P). They fit together in one column and their separation P-t is strictly larger than the entire support span a=P-2H+t, since H>t. That column has charge one only in the longer bank. This also proves sharpness without requiring a full XOR optimization.

For all-one a, S_a is one contiguous run of P ones; S_(a+P) is a contiguous run of 2P. Every window of width <=P sees the same set of all-one and edge-truncated nonzero patterns.

## Count and replay

For each highest-zero H=2^h the allowed t=0,...,H-1 form a whole interval of low addresses. Exactly max(0,H-(P-s+1)) of these split. Summing gives the formula. Independently checked all 2,730 low-address pairs j,j+P over s=2,...,64, along with injectivity of low addresses, using the following finite replay:

```python
def sig(s,j):
    return frozenset(tuple(int(0<=k-i<=j and ((k-i)&j)==k-i)
                           for i in range(s))
                     for k in range(j+s)) - {tuple([0]*s)}
for s in range(2,65):
    P=1<<(s-1).bit_length()
    seen=set()
    for a in range(P):
        x,y=sig(s,a),sig(s,a+P)
        assert x not in seen
        seen.add(x)
        if a==P-1:
            assert x==y
        else:
            H=1<<((P-1)^a).bit_length()-1
            t=a%H
            assert (x!=y)==(s>=P-t+1)
```

At widths 4,8,16,32,64, the exact distinct counts are 5,12,27,58,121 respectively. The all-one address is the self-repeating seam; each highest-zero block contributes a nested interval of newly distinguished shapes. This is the same kind of conditional information allocation as guarded Zeckendorf/Ferrers addresses: do not pay for a high bit when the low address makes its seam invisible. The [rooted parity-cylinder grammar](https://github.com/eliottcassidy2000/math/blob/23741b2528822e9a926de3052c8d103bc139b1cf/research/collatz-operator-ring-zeckendorf-cylinders-exact-moment-recurrence.md) likewise has variable address length. The [Paley octad rank-one gluing](https://github.com/eliottcassidy2000/math/blob/486c38fe38602477ee0ebff309fced5fe2cab211/research/paley-octad-rank-one-idempotent-matrix-gluing-all-dimensions.md) distinguishes a seam only when the underlying matrix configuration supports it. The [small-wall phase response](https://github.com/eliottcassidy2000/math/blob/7b68deee964ab780ab5381b689169988b3d369a9/research/collatz-small-wall-full-second-order-phase-response.md) is another exact register in which the previously hidden octave index becomes observable only in a higher-order coefficient.

This classifies the universal local binary charge tables, not the locations of actual consecutive primes or the full Gilbreath conjecture.
