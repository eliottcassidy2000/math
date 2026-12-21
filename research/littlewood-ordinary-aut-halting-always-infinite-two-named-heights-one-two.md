# First complete ordinary Aut rung 1 versus 2, with all groups infinite

The [two-mark triangular compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/75cc4bda698389912c93626fbb07eb01243a6cf9/abstract-concepts/triangular-ordinary-aut-height-two-word-oracle-halting.md) can be made **countably infinite on both branches, with exactly two supplied names**, without changing the completion rung. Every input group is individually finitely presentable; no uniform finite presentation can be extracted, even forgetting the names.

Let S_M be the solvable triangular group of the linked compiler: S_M is the fixed integral group when M never halts, and a finite two-prime specialization when M halts. The compiler's two marks are (a,b), and ordinary Aut first completes at rung 1 or 2 respectively. The ordinary rungs in the linked affine calculations are solvable: translations are abelian, and the multiplier part is abelian extended by an elementary abelian bank of involutions.

## Two generators survive infinite padding

Use Thompson's infinite simple group T with a fixed generating pair (x,y). Existence follows for example from [Bleak–Harper–Skipper](https://link.springer.com/article/10.1007/s11856-025-2855-6); no effectiveness assumption about finding the pair is needed: enumerate candidates in the standard dyadic piecewise-linear generators, and certify generation by enumerating expressions for each standard generator. The word problem is decidable by exact composition of dyadic diagrams.

Define G_M=S_M×T on the two supplied names (a,x) and (b,y). Their subgroup projects onto both factors. By Goursat the subgroup is the entire product: a proper subdirect product would supply a common nontrivial quotient, but S_M is solvable and T is nonabelian simple. The exact word algorithm checks both coordinates, and the number of simulated M steps remains O(log L) at word length L. Each group is nonabelian, so two names are necessary.

## Ordinary Aut does not mix the padding with the clock

T is characteristic in S×T for solvable S. Indeed the terminal nontrivial term of the derived series is T (or T at every sufficiently deep finite derivative). Its centralizer is S, since T is centerless. Hence the whole automorphism group splits as Aut(S)×Aut(T).

Write U=Aut(T). [Brin's outer automorphism calculation, with a later proof by Bleak–Cameron–Olukoya](https://arxiv.org/abs/2003.14372), gives U/T≅C₂. Thus U'=T, and the centralizer of T in U is trivial: conjugating an inner automorphism by an automorphism α produces the inner automorphism of α(t), so centralizing every inner automorphism implies α=1. Any automorphism of U preserves T and restricts to an automorphism of T, represented by an element of U. Subtract its inner conjugation in U. The remaining automorphism fixes T pointwise, hence preserves the action of each element on T, so fixes every element of U. Thus U is complete and countable. At later stages T remains the terminal derived subgroup in each product (the other factor stays solvable), its centralizer is again the clock factor, and this argument applies repeatedly.

It follows that every ordinary rung is countably infinite, while the first complete rung remains exactly 1 when M never halts and 2 when it halts. In particular finite versus infinite **cardinality of the seed** no longer distinguishes the branches. A characteristic solvable factor is still finite on the halted side, which is where the clock stores the difference.

## No uniform finite presentation, even unmarked

Every product in the family is finitely presentable by finite presentations of its two factors and finitely many cross commutators. The nonhalting marked family has one fixed abstract group. A halted group cannot be isomorphic to it: the centralizer of its terminal perfect derived term is finite rather than infinite. Given a purported uniformly extracted finite presentation, isomorphism to the fixed nonhalting presentation is semidecidable by enumerating finite certificates of mutually inverse homomorphisms. That would semidecide nonhalting, a contradiction. This remains a word-algorithm input theorem, **not** a pure finite multiplication-table halting compiler.
