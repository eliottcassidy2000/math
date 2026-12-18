# The exact three-direction register on a linear Hamming shore

Fix the standard extended binary Hamming shore A with d=2^k coordinates labelled by F₂^k, k≥3, and fix three distinct allowed contact directions. Write
```
N = |A| = 2^(d−1−k)
g = 2^(d/2−1)
b = 2^(d/4+1−k)
q = N/(b g) = 2^(d/4−1).
```
There are b canonical blocks of size N/b. **Each block may use at most two of the three allowed directions**, independently of all other blocks. For a chosen pair inside the block, the register is an arbitrary binary choice on q components of size g. A constant choice is counted once, not once per incident pair.

Hence the total number of perfect opposite shores with directions in the fixed triple is [3(2^q−1)]^b. The number using all three is [3(2^q−1)]^b−3·2^(N/g)+3. In Q₈ no register uses exactly three directions. In Q₁₆ there are 585,225 registers on a prescribed triple, of which 388,620 use all three. This is for a fixed linear reference shore and a fixed three-direction menu.

## The cover equation and its Fourier resolution

Translate labels so the menu is S={0,u,v}. The reference shore A consists of equally even words with label-XOR zero. A register c:A→S chooses the odd endpoint x+e_i when c(x)=i. Write f_i=1_{c=i}. For a nonzero syndrome δ, the even words in the syndrome-δ coset can be written y=x+e_0+e_δ for x∈A. To cover y by an endpoint of direction i, the only possible parent is x+t_i(δ), where
```
t_i(δ) = e_0 + e_δ + e_i + e_(i+δ)
```
in binary coordinates. This follows because the other flipped label must be i+δ. Distinct parents in A cannot choose the same endpoint, so exact covering is equivalent to
```
Σ_(i∈S) f_i(x+t_i(δ)) = 1  for every x∈A, δ≠0.
```
For δ=0, every y∈A is already covered exactly once: its own parent supplies that endpoint and no other parent can be within two bits.

For i,j∈S let U_ij be the span of the t_i(δ)+t_j(δ) over δ; these are precisely the two-pair toggles used in the [two-direction component test](https://github.com/eliottcassidy2000/math/blob/7666e47414e41f82b86c735db06467a62d8a4397/research/split-witt-saturated-contact-direction-minimum-distance.md). Each U_ij has size g. Define G=U_0u+U_0v+U_uv; all t_i belong to G, so the cover equations separate on G-cosets.

On a coset write the indicator functions in characters χ of G. For χ nontrivial, the coefficients α_i satisfy Σα_i=0 and Σχ(t_i(δ))α_i=0 for every δ. The three sign signatures χ(t_i(δ)) cannot all coincide for all δ, since their relative shifts generate G. Whenever a signature row distinguishes one index from two others, the singleton coefficient is zero. A nonzero solution must therefore be supported on a pair, with opposite coefficients and identical signatures for all δ. The last condition is exactly χ|U_ij=1 for that pair. Moreover a nontrivial χ cannot be trivial on two of the U_ij: triviality on two gives identical signatures for all three and then triviality on G.

Thus, on each coset, f_i is a constant plus a sum of two terms, one from each incident pair ij. Each term is a mean-zero function of the quotient by U_ij. For two different incident pairs, their subspaces sum to all of G (the third difference is the sum of the other two for each δ). Therefore the two quotient coordinates vary independently on the coset. A sum of two independent nonconstant real functions takes at least three values (use both minima, both maxima, and one mixed choice). Because f_i is binary, at most one of its incident pair functions is nonconstant. With three indices any two different active pairs would share a vertex. Thus there can only be one active pair per block. The third indicator is then constant, and must be zero if the pair varies. Conversely any two-color assignment constant on the U_ij-cosets of the block satisfies the covering equations, since the two shifts differ by an element of U_ij. Constants work as well.

## Exact number of blocks and loads

Use an ambient binary vector λ to represent a character. Annihilating U_0u means the finite difference λ_x+λ_(x+u) is independent of x; similarly U_0v imposes a constant difference in direction v. These two conditions also annihilate U_uv. Thus representatives in the ambient space have d/4 arbitrary bits on representatives of the four-point cosets of span(u,v), and two independent derivative bits. This gives dimension d/4+2 before quotienting by A's annihilator, the (k+1)-dimensional space of affine functions of the label. Therefore [A:G]=2^(d/4+1−k)=b. Each block carries q cosets of U_ij as asserted.

In units of g, write z_i for the load of direction i. The full histogram enumerator is
```
[ Σ_(i<j in S)(z_i+z_j)^q − Σ_(i in S) z_i^q ]^b.
```
Pair summands count the constant blocks twice, necessitating the subtraction. Setting all variables to one counts every register; inclusion–exclusion with the exact two-direction law counts those genuinely using all three. For instance, Q₁₆ has two blocks, each with eight component choices. Use labels 0/1 on one block and 0/2 on the other to realize every load (16−r−s,r,s) in units of 128 with 1≤r,s≤8 and r+s<16. The formula also counts other block pairings. No nonlinear classification follows.

The Fourier elimination is the same structural move as the [named saturation direction gap](https://github.com/eliottcassidy2000/math/blob/544b669031bacb555bdb0b20271e1e47d5728c27/research/hardy-split-witt-saturated-direction-gap-and-rigidity.md), but now resolves the choice of switch *on each block*. At four allowed directions two disjoint active pairs need not share an indicator, and a sign row may split two against two without forcing an individual coefficient to vanish. The three-direction proof therefore stops exactly there.
