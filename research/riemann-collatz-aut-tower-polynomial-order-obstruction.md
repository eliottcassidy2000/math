# Collatz versus iterated Aut: a polynomial order-label obstruction

Let T denote the ordinary Collatz map, or the shortcut that applies one division by 2 after an odd step. There is no family of finite groups G_n with

    Aut(G_n) ≅ G_{T(n)},   |G_n|=F(n)

for a fixed integer polynomial F with F(0)=0 and F(n)>0 for all positive n, provided F(1/2)≠0 in the shortcut case. In particular any order-label model |G_n|=c n with fixed c fails, even if groups of the same order can have very different structures. This uses just odd-prime steps. It is an obstruction to a proposed encoding, not an equivalence or a resolution of either conjecture.

## Proof

Use an arbitrarily large odd prime p. Write r=0 for ordinary and r=1 for shortcut, so the successor is m=(3p+1)/2^r. For d=deg F, define the integer polynomial Q(X)=2^(rd) F((3X+1)/2^r). Its constant Q(0) is nonzero: for the ordinary map this is F(1)>0. For p not dividing Q(0), the successor order F(m) is prime to p, whereas p divides F(p).

The conjugation map G_p→Aut(G_p) has kernel Z(G_p). Since the automorphism group is p-free, the entire Sylow p-subgroup P of G_p is central. It is a nontrivial normal Hall subgroup, so Schur–Zassenhaus supplies a complement and centrality makes the product direct. Since the two factors have coprime orders, automorphisms of P extend independently of the complement. In particular p−1 divides |Aut(G_p)|: the scalar automorphisms on the finite abelian p-group P by units modulo its exponent form a subgroup whose order is divisible by p−1. Thus p−1 divides Q(p). But Q(p)≡Q(1) modulo p−1, and Q(1)=2^(rd)F(4/2^r) is a fixed positive integer. This is impossible for large p.

For the fully accelerated odd-to-odd map, choose fixed r>=1 with F(2^(-r))≠0 (a polynomial has only finitely many roots). There are arbitrarily large primes p with v₂(3p+1)=r, by Dirichlet in the odd residue class 3^(-1)(2^r−1) modulo 2^(r+1). The same argument uses F(p), and only the values of F at positive odd labels need be positive: Q(1)=2^(rd)F(2^(2-r)) could be zero for one of finitely many r, so choose r avoiding those roots as well. Thus no such polynomial order model exists for the accelerated map either.

## What an equivalence would still need

A genuine orbit encoding should satisfy Aut(G_n)≅G_{T(n)} and distinguish states enough to reflect cycles, not merely provide a group whose automorphism group happens to resemble one snapshot. Even with an injective encoding, deciding whether there are nontrivial cycles only handles one obstruction to Collatz: a nonrepeating orbit is another. Furthermore, a reduction from Collatz to absence of cycles in *all* finite groups would need a separate argument controlling cycles outside the image. Wielandt's [finite centerless tower theorem](https://sites.math.rutgers.edu/~sthomas/tower.pdf#page=15) rules out nontrivial cycles in that class, not in a general abstract iteration through centerful groups. The linked [Group Steiner Tree paper](https://arxiv.org/abs/2612.22610) is about selecting at least one terminal from each specified set, not about automorphism groups. A graph with one successor per vertex has no Steiner routing choice; independently realizing its finite snapshots does not give orbit coherence.
