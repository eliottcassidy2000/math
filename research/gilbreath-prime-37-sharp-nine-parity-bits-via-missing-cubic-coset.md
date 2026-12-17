# Period 37 needs exactly nine parity coordinates

The [prime-phase subfield criterion](https://github.com/eliottcassidy2000/math/blob/2e198d55ef09b527a48fab95a16afc05812ea6c6/research/gilbreath-prime-phase-subfield-minimum-parity-coordinates.md) left p=37 outside its full-line test: its field has 36 binary dimensions, and its occupied lines over K=F_(2^18) are each only one-third full. The sharp answer is **9**, not 18. The partially occupied lines leave a full cubic coset missing after a suitable projection.

In the irreducible shift field F=F_(2^36), let ζ have order 37 and λ=1+ζ. As before, the fold register is the subgroup H=⟨ζ,λ⟩ in F*. It is the disjoint union of ζ^i C for 0≤i<37, where C=(K*)³ has order 87,381. The exact-order certificate is below. We need a linear read L whose kernel contains no member of H.

**Lower bound.** The underlying F_(2^9) subfield J has multiplicative order 511, which divides 87,381. So J*⊂H. The restriction of L to J must be injective, requiring nine bits.

**Upper bound.** Use K=F₂[g]/(g^18+g^7+1), with integers in binary coefficient order. Present F as K[θ]/(θ²+θ+2048). Choose ζ=217303+134320θ. Let the K-linear projection be
```
π(a+bθ)=a+10782 b.
```
The 37 projected representatives π(ζ^i) are all nonzero and fall into cubic classes with exact counts **19,18,0**. The missing class is 4C. Thus π(H) avoids 4C. Since 4J* lies inside 4C, the binary subspace π^(-1)(4J) avoids H and has dimension 18+9=27. Quotient by it to read just nine bits. The quotient is nonzero on ζ, so the surviving parity word still has exact period 37.

The transferable criterion is: if H contains the nonzero points of a subfield J, and some projection onto K (one K-dimensional quotient) misses a scalar copy of J* in its image of H, reading the quotient by that copy is optimal when F/K is quadratic and dim_F2 K=2 dim_F2 J. More generally the construction costs dim_F2 K−dim_F2 J, and the lower bound remains dim_F2 J. This tests the projected coset, rather than treating all partial lines as independent.

## Exact replay (Python)

```python
q = 1 << 18
def m(a,b):
    c=0
    while b:
        if b&1: c ^= a
        b >>= 1
        a <<= 1
        if a&q: a ^= 262273
    return c

def M(u,v):
    a,b=u; c,d=v
    t=m(b,d)
    return (m(a,c)^m(t,2048),m(a,d)^m(b,c)^t)

def Pw(u,n):
    v=(1,0)
    while n:
        if n&1: v=M(v,u)
        u=M(u,u); n//=2
    return v

assert Pw((2,0),q-1)==(1,0)
for p in (3,7,19,73):
    assert Pw((2,0),(q-1)//p)!=(1,0)
d=2048; tr=0
for i in range(18):
    tr ^= d; d=m(d,d)
assert tr==1
z=(217303,134320)
assert z!=(1,0) and Pw(z,37)==(1,0)
assert pow(2,36,37)==1 and pow(2,18,37)!=1 and pow(2,12,37)!=1
lam=(z[0]^1,z[1])
assert Pw(lam,q-1)==Pw(z,36)
norm=Pw(lam,q+1)
assert norm==(134320,0)
assert Pw(norm,87381)==(1,0)
for p in (3,7,19,73):
    assert Pw(norm,87381//p)!=(1,0)
counts={}
u=(1,0)
for i in range(37):
    a,b=u
    x=a^m(10782,b)
    assert x
    tag=Pw((x,0),87381)[0]
    counts[tag]=counts.get(tag,0)+1
    u=M(u,z)
assert counts=={1:19,114587:18}
assert Pw((4,0),87381)==(114586,0)
```

The multiplicative cycle of g of length q−1 certifies the base quotient really is a field; the trace-one test certifies the quadratic extension. Archive transfers: [the exact nine-phase norm model](https://github.com/eliottcassidy2000/math/blob/a78760b574ad6155e4337c376a45e833d3244902/research/gilbreath-nine-phase-exact-three-parity-registers.md) suggested retaining norm colors through projection; [the across-fold Rule 30 seam](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) suggested searching a linked rather than line-by-line read; [the named support read in Golay](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) suggested classifying projections by the actual occupied colors. This is a sharp auxiliary register theorem, not a prime-gap or scalar-lift claim.
