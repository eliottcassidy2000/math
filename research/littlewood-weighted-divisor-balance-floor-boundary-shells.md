# The divisor balance changes when the floor boundaries carry weights

The [original floor reciprocity](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/arithmetic_braids2_20260917_floor_reciprocity.md) already proves all three formulas and their composite corrections. This note combines it with the [tagged divisor bijection](https://github.com/eliottcassidy2000/math/blob/1b85e96e02dfa37c0b5fdb135ede00913d620756/05-knowledge/results/trijection_reset_20261020/arithmetic.md) at the level of **individual shells**, not just total corrections.

## All three expressions share two boundaries

Let m≥2, L=(m−1)(m−2). Pair k with m−k, and in the product table pair i with m−i. Paired nonzero residues add to m; zero residues instead contribute the half-per-boundary-point correction to the corresponding formulas in the question. The cube and cube-root sums are the two closed sides of the same rectangle 1≤j≤m−1, 1≤k≤L, cut by j³=mk. Their sum is (m−1)L plus the number of boundary points. Hence both receive the same half-correction.

For a proper divisor d of m, the shell gcd(i,m)=d has φ(m/d) rows. Define the two physical weights
```
c_m(d) = φ(m/d) · [m divides d³],
w_m(d) = φ(m/d) · (d−1).
```
The first is the cubic boundary weight, also seen by inverse reciprocity. The second counts nonzero columns on the product boundary: each row has d−1. Summing c or w over proper divisors counts all nonzero boundary points; the d=1 shell contributes zero in both. The triple's uncorrected formulas thus hold at every prime; the cubic pair additionally holds at every squarefree modulus, unlike the multiplication table.

## Replace each counted divisor by its physical boundary blocks

For any weight u define E_u=F_u−S_u−U_u, where F_u sums over proper nontrivial divisors, S_u over the squarefree ones, U_u over the primes. The familiar E_1=0 restricts m to p, p³, p²qr with distinct primes in the last type. On these types the **pair** of weighted excesses is:
```
m                E_c                         E_w
p                0                           0
p³               −(p−1)²                      (p−1)²
p²qr             0                           (4p−2)(q−1)(r−1)+(p²−1)(q+r−2)
```

Proof for w: w_m(d)=(m−m/d)·∏_{ell|m/d}(1−1/ell) is strictly increasing along strict proper divisibility. The archive's prime→nonsquarefree pairing moves p→p² at p³ and maps ell→p·lcm(p,ell) at p²qr. Every matched nonsquarefree divisor strictly increases w relative to its paired prime. The formula follows by evaluating those one or three differences; in particular the inequality works for *any* weight strictly increasing along divisibility. At p²qr it pairs p,q,r with p²,p²q,p²r. The squarefree proper divisors stay put, and the primes must be kept as a tagged second copy, since they already occur in the squarefree set.

Proof for c: at p³ both proper divisor shells lie on the cubic boundary, and c_m(p²)−c_m(p)=(p−1)−p(p−1). At p²qr the only proper cubic boundary shell is pqr, the radical, which lies in F and S but not U. Thus the cubic boundary preserves the mixed balance, while the multiplication boundary detects its strict loss. The *sum* of the two boundary weights balances on primes and prime cubes, but not on p²qr.

For m=27 the total cube boundary is 8, total product boundary 28, and the two weighted excesses are −4 and +4. Among the nonprime balanced shapes, 27 is the unique one where the positive product excess equals the half-correction of the cubic sum: on p³ equality is (p−1)²=(p²−1)/2, and on p²qr the excess is already greater than (p−1)/2. At m=60 the total product boundary is 241, with (F_w,U_w,S_w)=(241,40,135), giving excess 66; the cubic boundary has just the single nonzero residue 30 and still balances. These are checks of the named divisor shells, not a theorem about Collatz or the Fermat-prime cutoff.
