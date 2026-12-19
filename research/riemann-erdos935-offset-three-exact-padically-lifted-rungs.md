# The +3 Pell offset has an exact valuation law inside each hit class

Let α=3+2√2, α^j=x_j+y_j√2, F(j)=x_j²+2. This complements the [dyadic-index screen](https://github.com/eliottcassidy2000/math/blob/aef834703fcbba13096cb9c82e39672c09a753aa/research/fermat-erdos935-offset-three-higher-dyadic-split.md): fix p>3 and a known hit j0 modulo p. Let D be the period of α modulo p and s=v_p(y_D)≥1.

For any distinct j,k in j0+D Z,
```
v_p(F(j)−F(k)) = s + v_p((j−k)/D).
```
Indeed y_(Dm) has valuation s+v_p(m), by binomial expansion of α^D in the unramified quadratic ring (or its split algebra): the first nonzero term is y_D√2 mod p^(s+1), since x_D+1 is a unit and (x_D−1)(x_D+1)=2y_D². Raising an element 1+p^a times a unit to the p-th power increases a by exactly one; raising to a p-unit preserves a. Consequently x_(Dm)−1 has twice the valuation of y_(Dm). The identity x_(k+Dm)−x_k=x_k(x_(Dm)−1)+2y_k y_(Dm) now has valuation s+v_p(m), because on a hit x_k²≡−2 and 2y_k²≡−3 mod p. The second factor x_j+x_k in F(j)−F(k) is a unit, as x_j≡x_k≠0.

If F(j0) is not divisible by p^s, its valuation is constant throughout the hit class. Otherwise for each r≥s the points with v_p(F(j))≥r form one class of m=(j−j0)/D modulo p^(r−s), of relative density p^(s−r). To see surjectivity, the valuation identity gives an injective map m mod p^h to (F(j0+Dm)−F(j0))/p^s mod p^h, so it is bijective. Every one of these classes lifts. Because p is odd, every dyadic restriction on j that was reachable in the hit class remains reachable at every depth (solve the congruences by CRT). The same argument gives relative densities inside any such fixed dyadic subclass; it does not make reachability at p reliable across multiple unrelated primes with interacting base periods.

Example: p=97, D=48, j0=2, α^D=(1+8148√2) mod 97². Thus s=1; exact representative indices for exponents 2 through 6 are 4130, 236930, 3398354, 2106196946, 61597873778. These were computed by modular squaring and checked against the unique base-97 digit at each rung. They remain 2 mod 4. In particular the dyadic exclusion does not cap the valuation on the rung where p=97 is allowed. This gives no bound on the power of p relative to the size of the Pell term; it does not settle #935.
