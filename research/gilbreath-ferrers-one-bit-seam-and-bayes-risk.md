# The Ferrers gap loses at most one bit for every pair of even bases

Extends [Euler's binary-batch collision classification](https://github.com/eliottcassidy2000/math/blob/3030a7d0367595eb2b5b41ddcc26bb51cc6ae143/research/euler-ferrers-gap-collisions-binary-batches.md) beyond the powers-of-two case and combines it with the [geometric gap law](https://github.com/eliottcassidy2000/math/blob/854a30a3a596cf331ab06f1b54adf661ff4d7cc8/research/gilbreath-ferrers-gap-geometric-limit-and-tail.md). All claims concern synthetic schedules.

For even X,Y >=2, set D=(X-1)(Y-1), C=D-1, S=Dg+1 where g is the half-gap. Then S=C X^u Y^v+X^u+Y^v. Set a=v2(X), b=v2(Y). If au!=bv then v2(S)=min(au,bv); if au=bv=k then v2(S)>k since C is even. For fixed observed S, put h=v2(S). The untied candidates lie on u=h/a with bv>h or on v=h/b with au>h, omitting a noninteger coordinate. There is at most one candidate on each branch by strict monotonicity of S in either exponent (including C=0). A tied candidate of seam k cannot coexist with an untied one, because h>k would force the latter to have strictly larger u and v, hence strictly larger S. The tied branch is itself strictly increasing. Thus **every fiber has size at most two** and the single comparison bit [au>bv] resolves every fiber. This is sharp in the binary system; it does not assert collisions beyond that system.

The decoder is exact, with at most two power tests plus a monotone search along the tied branch: for fixed u compute (S-X^u)/(C X^u+1) and test for a power of Y, and symmetrically for fixed v. The paired seam h must be a multiple of lcm(a,b). For actual batch bases X=Y+2 with Y>2, h=0 cannot be ambiguous: a boundary collision would equate positive powers X^u=Y^v. Multiplicative dependence would require X=d^s,Y=d^t for one integer d>=2, s>t>=1 (take the primitive common vector of prime exponents). Then d^t(d^(s-t)-1)=2 forces d=2,t=1,s=2, contrary to Y>2. In the limiting geometric measure let rho=P(H), q=1-rho, m=lcm(a,b), R=rho^(m/a) q^(m/b). All ambiguous mass is at most (rho^2+q^2) R/(1-R): at a nonzero shared seam h the two eligible rays have masses q^2 rho^(h/a)q^(h/b) and rho^2 rho^(h/a)q^(h/b). This is an upper bound, not an existence claim. As a check, exact integers give no collision in the 50-by-50 carry rectangle for any Y=4,6,...,30, and give Euler's collision pattern for Y=2.

## Binary case: how often is the bit genuinely needed?

Here X=4,Y=2. Every ambiguous value corresponds to i>=0,d>=1 with the two carries (i,2i+2d) and (i+d,2i). Their limiting masses are respectively
```
rho q * (rho q^2)^i * (q^2)^d,
rho q * (rho q^2)^i * rho^d.
```
Therefore, setting z=min(rho,q^2), the probability that the observed gap is ambiguous, and the optimal probability of decoding the carry incorrectly without a bit, are respectively
```
rho q/(1-rho q^2) * [q^2/(1-q^2) + rho/(1-rho)],
rho q/(1-rho q^2) * z/(1-z).
```
Indeed one must either read a bit on those ambiguous fibers or guess the more likely orientation; the loser contributes its whole mass to the optimum error. The favored orientation is independent of i,d. It switches exactly at rho=q^2, i.e. rho=(3-sqrt(5))/2. There all ambiguous values are individually fair, not just fair in aggregate, so the optimum error is half the ambiguous mass. One bit read only on ambiguous outcomes attains zero error and has that ambiguous mass as its expected cost. The previous total-variation limit also controls the convergence of the finite Bayes risk (bounded loss); in the binary finite rectangle an additional orientation may be absent simply because the other carry lies outside the rectangle, with exponentially small limiting mass at an interior density. Neither the gap law nor this bit estimates an actual prime difference.
