# What actually decides the second ternary digit of a Moore eigenleg

Condition on a degree-57 Moore graph. Use the [weight-76 equality diagram](https://github.com/eliottcassidy2000/math/blob/ac5b19ea0da6fc6f6c85122d917279b68651bb8a/research/lagrange-moore-odd-prime-eigenleg-support-76-77.md), [Gauss's two-rail calculation](https://github.com/eliottcassidy2000/math/blob/7ee891539f783ba93698d2d614e6f37342e5bc87/research/gauss-moore-weight76-integral-rail-plane.md), and [Heraclitus's conditional 20-site lower bound](https://github.com/eliottcassidy2000/math/blob/18a5dee96d7bfe8b6ad1ea43e9dd0f43ec0cf6e0/research/heraclitus-moore-odd-equality-mod9-new-site-cost.md).

## Correction for the proposed minus-leg lift

Write s for the signed 76-site shore indicator and t for the signed triple indicator. Then As=s+3t and At=18s−2t. For B=A+8I,
```
B(s+6t) = 117s+39t = 3t mod 9,
5(2s−t) = s+4t mod 9.
```
So neither expression is a minus-leg lift of s: the former fails the equation and the latter reduces to s+t mod 3. The exact minus eigenvector 2s−t has a different shadow. A minus lift of s exists precisely when t lies in the image of B modulo 3, as B(s+3u)/3 = t+Bu mod 3. That membership is not proved by these rail identities. In contrast, the published plus-leg self-pairing obstruction is valid: for A−7I the self-pairing on s is −6·76, nonzero modulo 9.

## One bilinear test, and why no later digit obstructs a shadow that passes

Work on the zero-sum lattice L and its reduction V over F₃. The dot product on V is nondegenerate since 3250 is a unit mod 3. Here B²=15B, and write K=ker(B mod 3), W=im(B mod 3); W=K-perp is contained in K. For shadows x,y in K and integer lifts X,Y in L define
```
beta(x,y) = (X^T B Y)/3 mod 3.
```
This is well-defined: changing either lift by 3 times an integer vector changes the numerator by a multiple of 9 because the other vector is a kernel shadow. It is symmetric. Testing against all of K says exactly whether B Y/3 is in W, which is precisely solvability of the correction equation. Thus y lifts to the −8 equation mod 9 iff it is in rad(beta). For +7 use B−15I, replacing beta by beta−5g, where g is the dot product restricted to K.

These tests are exact for liftability to all powers, not necessary conditions only. If B Y is divisible by 9 then 2(15I−B)Y/3 is an integer −8 eigenvector reducing to y, since its residue is 10y=y. If (B−15I)Y is divisible by 9 then 2BY/3 does the same for +7. This construction guarantees some lift of the shadow, not retention of a particular second digit. More generally a prescribed k-digit address lifts exactly when it admits just one more digit: apply the same projection to a representative whose residual is divisible by 3^(k+1) and multiply by an inverse of 5 modulo 3^k.

## Exact overlap and quotient

Both forms vanish on W: for instance using X=BZ, B X/3=5BZ reduces into W, perpendicular to K. The radicals intersect exactly in W since their difference 5g has radical W on K. Hence W is exactly the common reduction of the two integral eigenspaces. Each integral eigenlattice is primitive in L (it is a kernel), so their reduced dimensions are 1520 and 1729. Writing r=dim W, the sum of the dimensions minus the intersection is 3249−r=dim K; hence the two reduced spaces span all of K. Modulo W they are orthogonal for g and have dimensions 1520−r and 1729−r. In particular, for a given shadow its two obstruction vectors are not independent hidden clocks: they are determined by the two orthogonal components on K/W.

For the weight-76 shadow beta(s,y)=t·y. The test therefore identifies exactly which extra data to check: whether some mod-three kernel word pairs nontrivially with the signed triple indicator. Its own self-pairing cannot answer that. No rank, existence of the equality diagram, or sparse minus lift is asserted.
