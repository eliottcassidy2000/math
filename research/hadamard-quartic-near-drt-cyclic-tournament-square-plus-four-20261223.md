# Lap 79: quartic near-doubly-regular cyclic tournaments

Cursor 000018-pke-from-three-xors; operational material excluded; independent graph/character-sum mathematics. Roots: [balanced marked Walsh cell mass](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-exact-marked-cell-mass-dyadic-deletion.md), [cyclic lattice critical congruence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-lattice-critical-random-complement-congruence.md), [binary degree-six erasure geometries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-degree-six-frobenius-erasure-three-geometries.md).

Lap 78 identifies the maximum mean cyclic-triangle imbalance for q=1 mod4 with arcs having floor/ceil((q-3)/4) alternative paths. A special arithmetic family of circulants attains it exactly.

Let p=5 mod8 be prime, χ a quartic character and η=χ². Let h equal +1 on χ=1,i, -1 on χ=-1,-i, and zero at zero. Since χ(-1)=-1, h is a skew tournament row. Write α=(1-i)/2; then h=αχ+conj(α)conj(χ). For nonzero d its autocorrelation is
   sum_x h(x)h(x+d) = -1 - η(d) Im J(χ,χ).
Indeed the two mixed sums are each -1 by the fractional-linear change x/(x+d), while the same-character sum is -η(d)J, by x=-dt, and its conjugate behaves likewise. Here J=sum χ(t)χ(1-t). It is a Gaussian integer of norm p: the Gauss-sum product formula G(χ)^2=J G(η) follows by splitting the sum by the nonzero total of its two coordinates (the zero total contributes zero); for a nontrivial multiplicative character the squared absolute Gauss sum is p by orthogonality under x/y. Paired t,1-t terms make the imaginary coordinate even and the real coordinate odd, since the fixed term χ(1/4) is real ±1.

The near-DRT condition is precisely autocorrelation in {1,-3}, hence |Im J|=2. Equivalently p=a²+4: the forward implication follows from the norm, the reverse by uniqueness of a prime's representation as a sum of two squares up to sign/exchange (Gaussian integer Euclidean factorization), with even and odd coordinates distinguished. Thus the quartic construction attains the half-integrality correction at exactly primes of the form odd square plus four. Four adjacent quartic-class unions are the same phenomenon up to multiplier changes. No assertion that every near-DRT circulant must be quartic. This gives an actual Pythagorean/Gaussian structural reason for the 5,13,29 ladder, rather than a number echo.

## Exhaustive cyclic rail
For every cyclic skew mask D, one representative from each {d,-d}, let r=(q-1)/2 and V4=sum_{d=1}^r (2(r-1-|D intersect (D+d)|)-(q-3)/2)^2. Then total arc variance is q V4/4. Sharp general lower bound r, so mean triangle defect t−qV4/(4C). Counts are labeled masks, not isomorphism classes. All masks through q=37 were enumerated:

|q|r|min V4|number minimizing|one D|
|--:|--:|--:|--:|--|
|5|2|2|4|3,4|
|9|4|4|6|1,5,6,7|
|13|6|6|4|1,3,7,8,9,11|
|17|8|16|16|1,4,9,10,11,12,14,15|
|21|10|18|24|1,4,6,11,12,13,14,16,18,19|
|25|12|20|20|1,2,5,7,13,14,15,16,17,19,21,22|
|29|14|14|4|1,7,8,10,12,15,16,18,20,23,24,25,26,27|
|33|16|48|20|1,3,5,8,9,17,18,19,20,21,22,23,26,27,29,31|
|37|18|50|36|1,2,5,6,8,10,12,13,19,20,21,22,23,26,28,30,33,34|

Replay (integer sets/bitsets equivalent):
```python
for q in range(5,38,4):
    r=(q-1)//2
    best=None; count=0
    for mask in range(1<<r):
        D=sum(1<<(j if mask>>(j-1)&1 else q-j) for j in range(1,r+1))
        V=0
        for d in range(1,r+1):
            R=((D<<d)|(D>>(q-d)))&((1<<q)-1)
            u=2*(r-1-(D&R).bit_count())-(q-3)//2
            V+=u*u
        if best is None or V<best: best=V; count=1
        elif V==best: count+=1
    print(q,best,count)
```

At 9 the six extra masks are composite cyclic phenomena; 17,21,25,33,37 leave positive gaps even on best cyclic masks. This does not exclude noncyclic near-DRTs. Shannon's alternative-path certificate and Gauss's cyclic module orbit weights here use the same explicitly named autocorrelation. 
