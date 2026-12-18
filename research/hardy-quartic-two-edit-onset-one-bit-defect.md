# The quartic two-edit transient has a one-bit defect

[Gauss's three-component construction](https://github.com/eliottcassidy2000/math/blob/2c2713fe9ef8b3ca502a5ec2caad7b782a731ba2/research/singleton-verifiers-two-edits-tractable-quartic-onset.md) has a quartic exact-cost onset on P probes. Its large transient does not require deep gaps: **the full budget is 2k or 2k+1** when the parameters satisfy a≤b+4, in particular along the quartic family a=b. This works even after installing every cross-shore comparison *within* each component, not just the sparse spanning-tree bank. In the other direction it does not prove a one-bit bound for every two-edit bank.

## Construction and exact cost

The common shores are X,Y. Include their corresponding supports, and for each comparison between an X probe x and a Y probe y include Y−{y}+{x} and its complement. Use three connected bipartite components with respective shore sizes
```
(a,a−1), (1,b+1), (2,b+2),   a≥2, b≥1.
```
Then P=2a+2b+5. At cost 2k both shores have mass k, and each comparison identifies its two multiplicities. If t,u,v are the resulting component weights, shore balance gives t=b(u+v). Thus k=(ab+1)u+(ab+2)v. Put q=ab+1. The exact-cost monoid is ⟨q,q+1⟩, with conductor q(q−1), and the base supports exclude all costs below 2k.

## One extra read repairs every gap

It suffices to cover residues 0≤k<q: copies of an exact q-cover add q to the level and 2q to the cost. Write k=at+h, 0≤h<a, and put s=t+h. Use zero on the entire third component. For total 2k+1 the heavier shore has weight k+1 and the lighter has weight k. Every comparison is valid precisely when its heavy endpoint weight exceeds its light endpoint weight by zero or one. In both cases below, put weight t or t+1 on X in the first component, with exactly h coordinates at t+1.

* If s≤b+1, make X heavy. Put t on all Y in the first component, 1 on the X singleton in the second, and exactly s ones on its Y side. The totals are X=k+1 and Y=(a−1)t+s=k, and all differences are 0 or 1.
* If s>b+1, make Y heavy. Put t+1 on all Y in the first component, 0 on the X singleton in the second, and exactly s−a+2 ones on its Y side. This number is nonnegative because s≥b+2 and a≤b+4. It is at most b+1 because t≤b and h≤a−1. The totals are X=k and Y=(a−1)(t+1)+s−a+2=k+1. Again all differences are 0 or 1.

This gives a direct witness using one quotient and remainder. Thus B(k)=2k on ⟨q,q+1⟩ and 2k+1 elsewhere. Along a=b it attains a quartic onset with a uniform one-read repair and a linear number of supports if only connected spanning trees are installed. For a=b=8, P=37 and q=65: the 2,080 gaps all cost just one extra read and the last is 4,159. This complements the [large off-face defect of the anti-Hadamard model](https://github.com/eliottcassidy2000/math/blob/54838cf733df58dd0ad4df32cb60cc5763057483/research/riemann-singleton-anti-hadamard-defect-square-root.md): late gaps and expensive gaps are distinct.

The formulas and local valid multiplicities were checked for all 81,408,135 base residues with 2≤a≤300 and max(1,a−4)≤b≤a+4. This concerns repeatable singleton comparison banks, not fixed cellular-automaton offsets.
