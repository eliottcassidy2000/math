# Exact powerful-part overlap on the Pell square-offset rail

The [square-offset factorization in Fermat's Pell analysis](https://github.com/eliottcassidy2000/math/blob/7156baa9e111965b31b6ae96173bdc330ac077e8/research/fermat-erdos367-935-pell-growing-prime-obstruction.md) allows a sharp comparison for the internal pair, rather than a bound on all small primes combined. Put x_j+y_j√8=(3+√8)^j and N_j=x_j²−1. For s≥1 and j>s we have N_j+x_s²=x_(j−s)x_(j+s).

Write a=j−s, b=j+s, g=gcd(a,b), A=a/g, B=b/g, and let R(u) be the product of the primes of valuation exactly one in u. Then
```
B₂(N_j+x_s²) / (B₂(x_a) B₂(x_b)) =
  1                                  if A or B is even,
  R(x_g)^2 / gcd(R(x_g), A B)          if A and B are odd.
```
For each fixed s the sharp maximum over j>s is `max_{g|s} R(x_g)^2`, attained on infinitely many indices. In particular s=1 has sharp overlap factor 9; j=2 gives the smaller factor 3 (297=3·99), while j=6 attains 9.

## Proof

Every x_i is odd, since x initial values are 1,3 and x_(i+2)=6x_(i+1)−x_i. To test p^e for odd p, work in (Z/p^e)[√8], write α=3+√8 and observe that α is a unit, and x_i≡0 iff α^(2i)=−1. For A,B coprime, simultaneous equations z^A=z^B=−1 require both odd (cross-power the equations), then Bézout gives z=−1 (the sum of the two Bézout coefficients is odd). Conversely z=−1 gives both equations when A,B are odd. This holds at every e, so gcd(x_a,x_b)=x_g in the odd/odd case and 1 otherwise.

At a shared prime p, let v_p(x_g)=e. For an odd k, the binomial lifting rule gives v_p(x_(gk))=e+v_p(k). Indeed α^(2g)+1=2α^g x_g, so −α^(2g)=1+p^e u with u a unit in Z_p[√8], and the binomial argument for p odd increases the valuation by one under p-th power and preserves it under powers prime to p. The same argument applies under splitting because the leading coefficient is a unit in the entire algebra. If e≥2 neither factor contributes a new exponent-one prime. If e=1, at most one of A and B is divisible by p, so the merger promotes two singleton copies unless p divides AB, in which case it promotes one. This proves the formula.

When A,B are both odd, g|s by b−a=2s. To attain R(x_g)^2 for a fixed g|s put u=s/g and j=g v. Choose v>u, opposite parity to u, coprime to u, and not congruent to ±u modulo any p|R(x_g). These are compatible CRT conditions: at a shared odd prime dividing u require nonzero v; at an odd prime not dividing u require v=0; at other odd primes dividing u require v=1. Then (v−u,v+u) are odd, coprime and free of these shared primes, so their actual index gcd is one and the desired ratio is attained. The sharp max follows.

## Checks and scope

Integer replay checked the gcd formula in 7,550 ordered pairs 1≤a≤100, a≤b≤125, and the ratio in 49 square-offset pairs 1≤s≤7, s<j, j+s≤15 using literal factorization. This is the fixed-gap prime-collision distinction of [the block comparison](https://github.com/eliottcassidy2000/math/blob/e0a74e9f713327f2bdd29e5b8eaf476059e9ca73/research/weil-erdos-367-935-sharp-block-collision-factor.md), transferred through the Pell square-sum factorization and the named first-return/local-depth distinction. It gives an exact finite collision budget on a family of extra offsets; it does not bound the two individual factors' powerful parts or resolve #367/#935.
