# Odd-label square-sum routes of parity-dependent length

Extends the [unrestricted two-relay construction](https://github.com/eliottcassidy2000/math/commit/91f3822f0a3562f2aec359e05434d1bc6428d019) to keep every new label odd and use only even square roots. No prime-label claim. Given a finite bank of distinct positive odd integers and two different marked ports a,b, construct an induced outside-only route of length three if a,b are opposite mod 4, or length four if they are the same mod 4. All other bank incidences remain unchanged.

**Shared-contact cutoff.** For any two distinct bank labels there are finitely many integers hitting both, since the difference of their two squares is fixed. Thus a new vertex already assigned to one old port cannot touch any other old vertex once its label exceeds a fixed cutoff.

**Opposite sides.** Choose large even k so k²−a−b≡4 mod 8, which is possible because a+b≡0 mod 4 and even squares take both 0 and 4 mod 8. Set l=(k²−a−b)/4−1 (even), x=k²−a, z=l²−b. Then x+z=(l+2)², giving a–x–z–b. Both new labels grow and each hits its own old port, so the cutoff handles all old incidences. There are no other new–new pairs.

**Same side.** Reorder so a>b and set d=(a−b)/4>0. Let h=1 if d is even, h=2 if d is odd. For large even k, take
```
x = k²−a,                 z = (k+2h)²−b,
u = hk+h²−1+d,           y = u²−x.
```
Here u is even and z−x=4u+4, so the four consecutive edge sums on a–x–y–z–b are k²,u²,(u+2)²,(k+2h)². All labels are odd. The two exterior new vertices are distinct and each hits its assigned bank label and no other for large k. They are on the same mod-4 side, so they cannot hit each other. The middle label y is on the side of a,b, grows unboundedly, and lies strictly below both exterior new labels eventually if h=1 and strictly above both if h=2.

It remains to avoid contacts between y and any bank label c. Write C=h²−1+d. In the h=1 case y+c=2Ck+C²+a+c, so only O(sqrt(K)) even k up to K hit a square, for each fixed c. In the h=2 case y+c=3k²+4Ck+C²+a+c, and its square root equals sqrt(3)k+2C/sqrt(3)+O_c(1/k). On the even k sequence the leading affine expression is equidistributed modulo one. For every epsilon>0, at all sufficiently large k any square hit puts the expression within epsilon of an integer; upper density is at most 2epsilon, hence zero. Finitely many bank labels still forbid only a zero-density set of even k. The middle label can therefore avoid every bank contact while maintaining both new square contacts.

**Iteration.** Freeze all relay labels after each step and repeat. This realizes any desired finite system of routes between the odd marks by mutually induced, internally disjoint paths with lengths prescribed by the sides, together with the bank's original edges. Unlike the unrestricted construction, an odd-length path never joins two marks on the same side. A compatible parity certificate for integer transport is not a supply of prime or semiprime relays; in particular the middle label is constrained by two simultaneous square equations.
