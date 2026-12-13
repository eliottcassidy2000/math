# An Erdős–Straus-positive square-sum exit from every fixed odd prime port

**PROVED restricted family; FINITE-EXACT relay audit.** Start with the atlas [prime square-sum exits and reciprocity gates](https://github.com/eliottcassidy2000/abstract-structures/blob/dc942db68354fc115c7dfecfceecf03be0dfd65a/abstract-concepts/prime-square-sum-exits-and-reciprocity-gates.md) and [private almost-prime exits](https://github.com/eliottcassidy2000/abstract-structures/commit/5c5630280d60cc4858e406b38b97ed1393c71cda). The previous private-exit result does not impose an Erdős–Straus certificate; the previous divisor test does not produce almost-prime exits with a positive row. A fixed positive divisor programs both constraints at once.

**Theorem.** Freeze any finite positive integer bank containing an odd prime q. There are infinitely many odd integers p with at most two prime factors, counted with multiplicity, whose only square-sum contact with that bank is q and for which x=(p+q)/4 is a square denominator in an Erdős–Straus solution for 4/p. Primality of infinitely many such p is not asserted.

Choose the unique d in {1,…,q−1} with 4d≡−1 mod q. Put k=d(qn+1), x=k² and p=4x−q. Then q is coprime to p and x, and d|x². The two denominators

    y=(p²d+px)/q,      z=(x²/d+px)/q

are positive integers for all sufficiently large n and have reciprocal sum q/(px)=4/p−1/x. Indeed p²d≡−px because p≡4x and 4d≡−1. The companion divisor x²/d is also congruent to −px since their product is (px)² and px is a unit. This argument does not assume p prime. One gets an explicit solution at *every* sufficiently large value in the quadratic progression, and its x is the smallest denominator once p is sufficiently large. The edge p–q is square-sum by construction. Any extra fixed contact would give a factorization of the nonzero difference of the two bank labels as a difference of squares, so it is possible at only finitely many p. The quadratic 4d²(qn+1)²−q is irreducible over Q because q is not a square. It has no fixed prime divisor: modulo q it is a unit, and modulo any other prime choose qn+1≡0. By [Iwaniec's quadratic almost-prime theorem](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0047/LOG_0016.pdf#page=2) it takes infinitely many values with at most two prime factors; deleting the finite unintended contacts preserves infinitude. Repeat with earlier chosen exits added to the forbidden bank if independent new leaves are desired. This is not a solution for an arbitrary prescribed input p.

**Prime-only relay check.** [Turing](https://github.com/eliottcassidy2000/abstract-structures/blob/d76459072d1a6722b85894ee141115ec38406a78/abstract-concepts/prime-square-sum-exits-and-reciprocity-gates.md) and [Euclid](https://github.com/eliottcassidy2000/math/commit/0bae6c0e7537dd7946e0de48463ca13b06e64f91) independently obtained the directed relay census. Audit all eight orientations of each length-four relay in the [first witness](https://github.com/eliottcassidy2000/abstract-structures/commit/ea589ea711bdf7d7dd11eaf1bcec032922440e41) and the [height-minimal shortest witness](https://github.com/eliottcassidy2000/math/blob/3f7039a92dbfd25dc3bc647870fc729bc8d03f30/research/shortest-private-prime-relays-exact-frozen-bank-heights.md). The only positive rows go from the first exterior vertex toward 43: 28181→43 at x=7056 (eight unordered companion pairs) and 857→43 at x=225 (one pair, 4500 and 1285500). The other 14 directed rows fail. This compares the indicated square x, not all denominators for those primes.

For each orientation p→q compute b=px, enumerate positive divisors t of b² via t=p^j e with 0≤j≤2 and e|x², and retain t≤b²/t with t≡−b mod q. The possible companion pairs are exactly ((t+b)/q,(b²/t+b)/q) by the identity (qy−b)(qz−b)=b². Both audited paths have distinct prime endpoints on every edge and p∤x. An integer-only replay:

```python
from math import isqrt
for P in ([43,28181,719,26177,67],[43,857,7607,1229,67]):
    for a,b in zip(P,P[1:]):
        for p,q in [(a,b),(b,a)]:
            x=(p+q)//4
            assert 4*x==p+q and isqrt(x)**2==x
            b0=p*x
            D={d for i in range(1,isqrt(x*x)+1) if x*x%i==0 for d in (i,x*x//i)}
            T=[p**j*d for j in range(3) for d in D]
            R=[((b0+t)//q,(b0+b0*b0//t)//q)
               for t in T if t*t<=b0*b0 and (b0+t)%q==0]
            assert all(4*x*y*z==p*(x*y+x*z+y*z) for y,z in R)
            print(p,q,x,len(R))
```
