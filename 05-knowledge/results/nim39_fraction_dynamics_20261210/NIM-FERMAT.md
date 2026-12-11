# The Fermat cycles are actual norm circles in the Nim field

**CITED input.** The finite nimbers with XOR addition and Conway multiplication form the quadratic closure of $\mathbb F_2$. At each step, the initial fields $K_j=\mathbb F_{2^{2^j}}$ and $K_{j+1}$ are a quadratic pair. The group
$$
 U_j=\ker\big(\operatorname{Norm}_{K_{j+1}/K_j}:K_{j+1}^{\times}\longrightarrow K_j^\times\big)
$$
is cyclic of order $F_j=2^{2^j}+1$. In particular the first five norm circles have orders $3,5,17,257,65537$. Every nonidentity rotation is a single full cycle exactly on the prime rungs. The ambient groups split internally as $K_{j+1}^{\times}=K_j^{\times}\times U_j$ because their orders $|K_j|-1,|K_j|+1$ are coprime. Thus the multiplicative group of the $2^{32}$-element nim field is literally the product of these first five prime cycle groups. This norm construction continues through composite rungs. [Conway on the Nim field, ICM lecture](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1994.1/ICM1994.1.ocr.pdf#page=126) · [Concurrent tensor games using the same field multiplication](../nim_8x8_tartan_tournament_and_fractran_20261211.md)

## A primality criterion using the actual Berggren leg swap

**PROVED.** Fix $j\ge1$, set $N=F_j$, choose any generator $\zeta$ of $U_j$, and use the cyclic address $x\mapsto\zeta^x$ for $x\bmod N$. Focus on the projective unit slopes satisfying $x^2=-1$ on the Berggren board. The involution exchanging the Pythagorean legs pairs the two surviving child trees at each such slope. The following are equivalent:

1. $F_j$ is prime.
2. Every such paired slope labels an image of $\zeta$ under a field Frobenius automorphism of **exact order four** in $K_{j+1}/\mathbb F_2$.

Indeed write $i_0=2^{2^{j-1}}$, so $N=i_0^2+1$. The Galois group has order $2^{j+1}$. Its two order-four elements on $U_j$ raise to powers $i_0$ and $i_0^3\equiv-i_0\bmod N$. Both provide paired slopes. Meanwhile there are precisely $2^{\omega(N)}$ square roots of $-1$ modulo $N$, by the two simple roots at each odd prime factor and CRT. The inherited perfect-power exclusion for Fermat numbers makes $\omega(N)=1$ equivalent to primality. This identifies the lost datum on a composite rung: choices of the sign of the square root can differ at its prime factors, but a single field automorphism has one exponent on the entire norm circle. At $F_5$, the four slopes are $65536,46837383,4248129914,4294901761$. Only the first and last are the two Frobenius images in exponent coordinates. At $F_0=3$ the order-three norm circle still exists, and the order-four automorphism comparison begins one rung later. [Actual branch pairing](BERGGREN-GAME.md) · [Composite game counts](COMPOSITE-FORKS.md) · [Fermat prime-power exclusion](../prime_cycle_surfaces_20261207/OCTAHEDRAL-FORKS.md)

The construction marks a generator to label the exponent 1. Replacing it by another generator relabels the same theorem. Directly reducing the three integral Berggren matrices in characteristic two would lose the ternary tree: their projective actions reduce to two copies of inversion and one identity. The cyclic-address map is what connects the two characteristics here.

## An explicit quotient after forgetting orientation

**PROVED.** For $x\not\equiv0\bmod N$ let $\tau(x)=\zeta^x+\zeta^{-x}$. It lies in $K_j$ and identifies exactly the pair $\pm x$, since $\zeta^{\pm x}$ are the two roots of $Y^2+\tau(x)Y+1$. For $j\ge1$ the relative trace and norm of $\tau(x)$ from $K_j$ to $K_{j-1}$ identify exactly the four addresses $\{\pm x,\pm i_0x\}$. Indeed the intermediate conjugation raises to $i_0$, giving $\tau(i_0x)$. The two descriptors determine the unordered two roots of their quadratic. These roots are distinct since $\gcd(i_0\pm1,N)=1$. This gives $(N-1)/4$ four-element classes on the nonzero cyclic addresses for prime and composite $N$ alike. Counting them therefore cannot serve as the primality test.

For the same reason the Frobenius orbit length of every $\tau(x)$ is exactly $2^j$, even for nonprimitive $\zeta^x$. If $d>1$ is its multiplicative order *before* applying $\tau$, then $2^{2^j}\equiv-1\bmod d$, forcing the order of 2 modulo $d$ to be $2^{j+1}$. The earliest positive Frobenius power identifying a point with itself or its inverse is then the $2^j$th power of Frobenius. Hence a polynomial degree in the folded field, like the mere count of four-element orbits, misses the mixed square roots.

The older triangular Farey maps at levels 3, 4 and 5 give the five Platonic solids by duality, and their dodecahedral antipodal quotient gives Petersen. The norm circles identify exactly which odd cycle orders are prime in the Nim tower. The paired-slope criterion supplies a common map to the ternary tree; identifying each successive norm circle with a different solid would require additional data. [Surfaces and duality](../prime_cycle_surfaces_20261207/PRIME-LINKS.md) · [What the Petersen cover preserves in play](GEOGRAPHY.md)
