# Congruence-stable square-sum returns with a controlled almost-prime port

Start with [the integer relay](https://github.com/eliottcassidy2000/math/commit/91f3822f0a3562f2aec359e05434d1bc6428d019), [Shannon’s odd-label parity rule](https://github.com/eliottcassidy2000/abstract-structures/commit/cf5b1677ff95fd4192cf4e6321e5384e2760e434), and [Euler’s almost-prime exit lemma](https://github.com/eliottcassidy2000/abstract-structures/commit/5c5630280d60cc4858e406b38b97ed1393c71cda). The new pieces are a reversible transport of any existing marked relay and unconditional almost-prime control at one new vertex of an odd three-edge return.

## Keep all three root residues of an actual relay

For a–x–y–b write x=k²−a, y=l²−b, x+y=m², with positive roots and both new labels above the bank. Then u=m−l>0, v=m+l and uv=k²−a−b. This is the determinant relation for the symmetric matrix with entries (u,k;k,v). The unimodular shear acts by
`u'=u; k'=k+nu; v'=v+2nk+n²u.`
Recover l'=(v'−u)/2, m'=(v'+u)/2, x'=k'²−a, y'=l'²−b. The determinant identity keeps the three contact equations, and changing n to −n reverses the shear. For n a multiple of 2M, **all three root residues** modulo M survive, hence so do both label residues. As n→+∞ the new labels grow with different degrees, two and four, and are distinct. Any unintended old contact would make two squares differ by a fixed nonzero amount, possible only finitely often. So any already feasible marked profile gives arbitrarily large private relays with the same marks. This does not give a seed from independently chosen local profiles.

## One unconditional almost-prime on an odd relay

Let a,b be opposite odd mod-4 classes, oriented so a is nonsquare (the port that is 3 mod 4 always is). Put u=2, choose even k in the class modulo 4 making k²≡a+b+4 mod 8, and set
`l=(k²−a−b−4)/4, m=l+2, x=k²−a, y=l²−b.`
Then l,m are even, x,y are odd, and the three contacts are exact. On the selected progression x is irreducible with no fixed prime divisor: 2 never divides it, and at every odd prime its leading coefficient is a unit, so a quadratic cannot vanish everywhere. [Iwaniec's quadratic theorem](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0047/LOG_0016.pdf#page=3) gives infinitely many x with at most two prime factors counting multiplicity. At large height the exits are private. Any further unit residue condition on x can also be retained if it admits a compatible residue for k, by the same no-fixed-divisor argument. The quartic y is odd but has no almost-prime guarantee.

For same-class odd ports, first add a private odd leaf at a so its class is opposite to b. It can be chosen nonsquare, because the unwanted contact with zero is among finitely many shared roots. Use it as the first port of the three-edge construction. If at least one original port is nonsquare, orient that one as a and use Euler’s almost-prime leaf theorem for this first step. The resulting four-edge return then has **two** guaranteed almost-prime internal vertices. These statements don't imply infinitely many all-prime returns.

## The square port is exactly a fixed prime-gap test

At a square port d², the new label is (k−d)(k+d). For k>d+1, it has at most two prime factors counting multiplicity **iff both factors are prime**. Therefore infinitely many private almost-prime exits at d² are equivalent to infinitely many prime pairs of gap 2d; privacy only removes finitely many. At port 1 this is exactly twin-prime infinitude. The sole possible prime exit at square port d² is 2d+1 from k=d+1, subject to primality and privacy.
