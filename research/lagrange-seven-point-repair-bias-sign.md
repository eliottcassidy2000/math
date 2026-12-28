# The seven-point repair bias never vanishes

Follow-up to the [exact moving-window ledger](https://github.com/eliottcassidy2000/math/commit/d237729e4567afe70a21790e92253c71f71e731c) and [Gauss's four-endpoint integration](https://github.com/eliottcassidy2000/each-problem/commit/e2b1cd3a5e34ad7b3fe15feadf6b019ef520d8bb).

For integer f>=7 append speed f to B={0,...,6}. The pass event is max circular gap <=1/7. Its measure minus 13/3150 is never zero. It has the sign of its eventual residue-class bias modulo 210 except at f=8,9,10,16,39,51,66, where it is negative instead of positive. Exactly 105 of the 210 classes have eventually positive bias. The 1/f term vanishes on f=3 mod105 but the 1/f² terms differ between the two classes mod210: +691/22050 at 3, and -16192/11025 at 108.

Proof: put g(x)=j(j-210), j the representative in [0,210) of x mod210. On residue k the exact bias is (a/(f-6) - b/f + c/(f-4) - d/(f-2))/44100, where
```
a = g(30*(k-6)-30)-g(25*(k-6)-30)
b = g(30*k-180)-g(25*k-180)
c = g(80*(k-4)+180)-g(78*(k-4)+180)
d = g(80*(k-2)+30)-g(78*(k-2)+30).
```
The denominator after clearing terms is positive. The numerator in ascending degree is
`[48b, 8a-44b+12c-24d, -6a+12b-8c+10d, a-b+c-d]`.
Here is an integer certificate in Python:
```python
def g(x):
    j=x%210
    return j*(j-210)
positive=0
exception=[]
for k in range(210):
    a=g(30*(k-6)-30)-g(25*(k-6)-30)
    b=g(30*k-180)-g(25*k-180)
    c=g(80*(k-4)+180)-g(78*(k-4)+180)
    d=g(80*(k-2)+30)-g(78*(k-2)+30)
    C=[48*b, 8*a-44*b+12*c-24*d, -6*a+12*b-8*c+10*d, a-b+c-d]
    m=3 if C[3] else 2
    assert C[m] and all(abs(v)<=1029*abs(C[m]) for v in C[:m])
    positive += C[m]>0
    for f in range(k,1031,210):
        if f<7: continue
        q=sum(v*f**i for i,v in enumerate(C))
        assert q
        if q*C[m]<0:
            assert q<0
            exception.append(f)
assert positive==105
assert exception==[8,9,10,16,39,51,66]
```
Cauchy's root bound gives |root|<=1030, so beyond this range the leading coefficient decides the sign. On k=3,108 one has a=b, c=d=16, and a=225,-10800 respectively. Bias there is exactly `[6a/(f(f-6))+32/((f-4)(f-2))]/44100`, proving the claimed second-order terms and signs directly.

## Gluing the primitive
For an affine endpoint E(t) with slope v use the flux P(ft-E(t))/(f-v) where P(x)=({x}²-{x})/2. Every artificial subdivision cancels the two traces of the same signed endpoint by telescoping. If it changes affine owner at a shared phase x, keeping the same sign, the remaining seam term is the common P(x) times the difference of the two reciprocal relative slopes. Thus a seam can be discarded if the full fluxes agree, not merely because the endpoint phase agrees. Sum signed traces at each boundary when several endpoints coincide. This is additive under subdivision and translation of lifts by integers; it is a fixed-core geometric identity, not a general runner bound.

Three sources: [endpoint discrepancy](https://github.com/eliottcassidy2000/math/commit/a3c9c41548ab470a7f5427cdf2202b892f217fc2) motivates retaining signed rather than absolute endpoint mass; [marked quotient](https://github.com/eliottcassidy2000/math/commit/b18e547a841eee019cff6c28d9697850077adffb) motivates retaining owner data under passage to a boundary; [bottleneck normal fan](https://github.com/eliottcassidy2000/math/commit/15c8e893849d93e7fcd50a535ec0375e8bf4ec66) gives a precedent for keeping distinct left and right owners before gluing.
