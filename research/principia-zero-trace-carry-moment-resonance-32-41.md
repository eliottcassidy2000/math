# Principia 81/64 carry words: exact collision moments through the first resonance

This is an independent extension of the 81/64 carry-spectrum calculation in [Principia's public research notes](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md). It fits the earlier [signed cooling-exit distinction](https://github.com/eliottcassidy2000/math/blob/c84980d27182112ed1f34f89e243e07a498d35a0/research/collatz-signed-cooling-common-exit-ternary-gluing.md): the two ends of the same integer expression have different collision thresholds. These unrestricted digit moments do not bound the pinned zero trace.

Set C(e)=sum_(i=0)^(L−1) e_i 81^(L−1−i)64^i for a word on {-1,0,1}. Compare the sums of m ordered words on each side and count the ordered tuples that agree. A digit difference d has multiplicity w_m(d)=[z^d](z^−1+1+z)^(2m) and |d|≤2m. A nontrivial equality here means a nonzero digit difference, not merely a permutation of the words.

* Modulo 64^L there are exactly w_m(0)^L collisions up to m=31. Reducing at the first digit modulo 64 and dividing by 64 gives this inductively. At m=32 a terminal digit difference 64 contributes a nontrivial collision.
* Modulo 81^L the threshold is m=41. Reduce at the last digit modulo 81 and divide by 81; up to m=40 every digit difference must vanish. The same holds over the integers. The m=2 case gives the known 19^L energy. At m=41 a first digit difference 81 gives the modular collision. For exact integers, (64,−81,0,...) works as soon as L≥2; L=1 never has a nonzero integer collision.

## At m=41 the carry has just three signed states

Set d_i=64u_i−81u_(i−1), with u_(L−1)=0. For modular equality mod 81^L one can recursively solve backward for integral u_(i−1) by reducing the remaining weighted sum modulo 81 at each step. Conversely the weighted sum telescopes to −81^L u_(−1); integer equality imposes u_(−1)=0. From the right boundary, |u_(i−1)|≤(82+64|u_i|)/81 implies u_i∈{-1,0,1} throughout. There is no direct edge between the two signed nonzero states (it would require |d|=145).

Put A=w_41(0), B=w_41(64), C=w_41(81), D=w_41(17). The sign-symmetric transfer in order zero/nonzero is T=[[A,2B],[C,D]]. With e0=(1,0)^t the exact integer count is e0^t T^L e0, the modular count is (1,2) T^L e0. In particular the ordinary generating functions, starting at L=0, are
```
 E(x) = (1−Dx) / [1−(A+D)x+(AD−2BC)x²]
 M(x) = (1−Dx+2Cx) / [1−(A+D)x+(AD−2BC)x²].
```
The modular boundary adds exactly one weighted step into the same recurrence, not a new internal state. At L=2 the excess over A² for exact integer collisions is 2BC=2581334885392522514100.

A further check on what is being measured: the two moments have the same exponential growth rate, the larger root of (t−A)(t−D)=2BC, but are unequal at every positive L. Thus even the correct growth rate loses the boundary condition. The pinned phase of the actual zero-trace branch needs still more information: an unrestricted collision count does not control one prescribed phase or prove Collatz.
