# Cyclic 62/223 — 000027: exact bad-prime-power cubic image by valuation shells
Source: [pinned opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000027-ekex-against-memory-attackers/README.md), only the abstract distinction of stored vs regenerated data. Independent arithmetic, directly extending [Gauss's freshly reported cubic wheel classification](https://github.com/eliottcassidy2000/math/commit/f0b8b4630ae4564159f7078d930ec92e98b6ae66) and the [archived simple-root lift theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cubic-wheel-all-prime-powers.md). No cryptographic attacks or memory methods.

## All exponents at a unit-leading bad prime p>3
A cubic a x³+b x²+c x+d0 with p∤a, p>3 is equivalent by unit multiplication and affine translation over Z_p to f(x)=x³+u x, where u=(3ac−b²)/(3a²). Let v=v_p(u), including infinity for u=0. Write g=gcd(3,p−1), ν=p−(p−χ_p(−3))/3.

For modulus p^k, the image decomposes into disjoint valuation shells:
- Every t>=0 with 2t<v and 3t<k contributes exactly (p−1)/g * p^(k−3t−1) residues of valuation 3t. Their leading unit digit is a cube mod p.
- If v=2a is finite even, the remaining tail contributes 1 when k<=3a, otherwise ν p^(k−3a−1).
- If v=2a+1 is finite odd, the remaining tail contributes p^max(0,k−3a−2).
- If v=infinity, add just the zero residue.
Sum these numbers. This resolves ALL bad discriminant valuations in the unit-leading p>3 regime, not just good prime lifts.

Proof: let x=p^t z, z a unit. If 2t<v, f(x)=p^(3t)(z³+p^(v−2t)u0 z), u0 unit. Its unit part has cube residue and derivative unit, so every lift of every such residue occurs by simple-root Hensel. If v even=2a, the entire remaining domain p^a Z_p maps as p^(3a)(z³+u0 z). Here u0 is a unit and every occupied residue mod p has a simple root: if there is a double root it has a distinct simple companion, triple root impossible. Its prime image size is ν. For completeness, count ordered distinct x,y with equal value via x²+xy+y²=-u0. This nonsingular norm conic has p−χ(-3) points; subtract the c diagonal points (critical roots). Each size-two fiber consumes exactly one of the c critical roots, and each size-three fiber contributes six ordered distinct pairs. Thus missing count =c+2[(p−χ(-3)−3c)/6]=(p−χ(-3))/3. If v odd=2a+1, the remaining domain p^(a+1) Z_p maps as p^(3a+2)(p z³+u0 z), which surjects by its linear unit derivative mod p. Distinct shell valuations cannot overlap. For u=0 only the pure cube shells and zero remain.

## Consequences
For v even, limiting Haar image density is
    (1−1/p)/g Σ_{t<a}p^(-3t) + p^(-3a) ν/p.
For v odd use sum through t=a and tail p^(-3a−2). For v=infinity the density is (1−1/p)/(g(1−p^-3)).
In particular for p=2 mod3, v>=1, the bad cubic is a permutation MOD p but has new holes over higher powers; v odd/even produces literally different final shell. This is a finite modulus phenomenon, distinct from wheel prime avoidance and actual prime adjacency. For p=5,k=5, image sizes at v=0,1,2,3,4,∞ are 1875,2625,2515,2521,2521,2521. More precision detects the shell differences that a coarse image forgets.

## Replay
672 explicit value-set comparisons, 19,900,800 evaluations over p=5,7,11,13,17,19, levels within p^k<=500000, valuations 0..6 and infinity, three unit choices. Every image count agrees. Scope deliberately excludes p=2,3 and nonunit leading cubic coefficients.

## Archive roots
- [Real six-prime cubic span](https://github.com/eliottcassidy2000/math/commit/820b9025856ecd51c00c2c10423015fac1ee5731): polynomial prime-prefix geometry needs absolute height as well as complete wheel.
- [Marked dyadic critical sheets](https://github.com/eliottcassidy2000/math/blob/d14ac982237fe3d32443f63a16c91eff55ab32b3/research/gilbreath_cubic_dyadic_critical_sheets_exact_20261214.md): valuation shelves preserve information erased in good-prime unmarked images.
- [Integer-valued triangle global carry conductor](https://github.com/eliottcassidy2000/math/blob/53b8efa52317456d049d006299e2815178c8d905/research/integer-valued-triangle-global-carry-conductor.md): precisely one critical tied valuation passes to the residual primitive chart.
This supplies the bad-prime continuation of Gauss's cubic classification, not a proof of Gilbreath itself.
