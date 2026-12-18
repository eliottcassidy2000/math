# Optimal infimum of fixed-ratio nonlattice deadline insertion

For [longest-gap fixed-ratio insertion](https://github.com/eliottcassidy2000/abstract-structures/blob/a58000dba4352cdb76e1ba1fc50cfc28e0c6e817/abstract-concepts/gilbreath-deadline-nested-nonlattice-insertion.md), the nonlattice asymptotic penalty is R(p)=3p(1−p)/(2h(p)^3), with natural binary entropy h. Its infimum in this family is exactly 3/(8 log(2)^3), approximately 1.126026, and no fixed nonlattice ratio attains it.

Proof. By symmetry set p=1/(1+exp(2u)), u≥0. Then 2sqrt(p(1−p))=sech(u) and h=log(1+exp(−2u))+2u/(1+exp(2u)). The derivative of h cosh(u) is sinh(u)h−u sech(u). For u>0,
```
log(1+exp(−2u)) < exp(−2u) < 2u/(exp(2u)−1).
```
The last term equals u/(sinh(u)cosh(u))−2u/(1+exp(2u)); hence the derivative is negative. Thus h≤2sqrt(p(1−p)) log 2. Substitution gives R(p)≥3/(16sqrt(p(1−p)) log(2)^3), strictly above the stated infimum for p≠1/2. Dense ratios near 1/2 are nonlattice: lattice ratios satisfy p^m=(1−p)^n for some positive integers m,n, each of which determines at most one p. Continuity supplies the infimum. This does not give a lower bound for adaptive or variable-ratio nested rules.

There is a cancellation near the infimum: writing x=2p−1 and H=log 2, one has
```
R(p)/R(1/2) = 1 + (3/(2H)−1)x² + O(x⁴)
```
where R(1/2) on the right means the *continuous extension of the nonlattice formula*, not the actual oscillatory midpoint algorithm. Thus one can approach the fixed-ratio infimum quadratically in the imbalance while still avoiding the midpoint lattice resonance. This is the synthetic continuum deadline model.