# Exact degree moments of the six-name Ehrhart numerator

The [six-name Brion certificate](https://github.com/eliottcassidy2000/math/blob/9e2eefd4608ee831d6b2089959f78d9013afa945/research/shannon-permutation-swap-six-name-ehrhart-fast-todd.md) gives a real-rooted Ehrhart numerator. Normalize its coefficients to a probability law for a degree J. The negative roots make J a sum of independent Bernoulli variables, with one variable per root −ρ and success probability 1/(1+ρ). The first two moments can also be read **without solving any roots**, directly from the top three Ehrhart coefficients.

Let E(t)=a_d t^d+a_(d−1)t^(d−1)+a_(d−2)t^(d−2)+… and put
```
b=a_(d−1)/(d a_d),    c=2a_(d−2)/(d(d−1)a_d).
E[J]=(d+1)/2−b,       Var(J)=(d+1)/12+c−b².
```
These moment identities apply without any real-rootedness assumption for d≥2. To see them, expand the Ehrhart basis binom(t+d−j,d) in each degree. If y=(d+1)/2−j, the first symmetric sum of its d shifts 1−j,…,d−j is dy, and their second elementary symmetric sum is binom(d,2)y²−d(d²−1)/24. Normalize by Σ_j h_j=d!a_d to obtain the equations. The Eulerian moments appear as the leading monomial case b=c=0; the finite-size shifts record exactly the first two lower Ehrhart coefficients. In particular the mean is shifted by the normalized boundary-to-volume coefficient, not by an ad hoc fitting parameter.

Using the published [five-name numerator](https://github.com/eliottcassidy2000/math/blob/a34aa0aea27a4579ae68d89275dea7abe82b86b4/research/shannon-permutation-swap-five-name-ehrhart-brion.md) and six-name numerator gives:
```
names   degree   mean J          variance J
5       9        4.9586015560    0.8332544184
6       14       7.4895758198    1.2499975319
```
To replay exactly, use S=Σh_j, M=Σj h_j, Q=Σj² h_j; the reported decimals are M/S and (QS−M²)/S². In the six-name case the variance differs from 15/12 by less than 0.0000025. These are degree statistics of the actual certified numerators, not evidence by themselves of real-rootedness or a limit law at higher sizes. The transfer relates the [marked ordered-tree cone count](https://github.com/eliottcassidy2000/abstract-structures/blob/8aca8a70affbc44fff1430e665f378c3ad02c4c6/abstract-concepts/permutation-fence-ledger-vertices-ordered-cayley.md) to a different statistical read: normalized numerator coefficients, not uniform vertices or uniformly sampled lattice ledgers.