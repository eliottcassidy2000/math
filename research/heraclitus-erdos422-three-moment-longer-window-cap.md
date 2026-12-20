# Erdős #422: the exact occupancy cap for three moments at means at least two

The [capped thinning theorem](https://github.com/eliottcassidy2000/math/blob/c4f700aec7da1ad3f7e036b6be241fbc1b68e941/research/heraclitus-erdos422-capped-thinning-sharp-switch.md) covers means up to two. This continuation treats means λ≥2, useful when observing over a longer horizon rather than thinning. The [formal statement of #422](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB422%C2%BB/) asks about actual permanent omissions of Hofstadter Q. This is instead a sharp extremal theorem about assumed occupancy moments.

Let X∈{0,…,K}, and E[(X)_j]=λ^j for j=1,2,3. A law is possible only if K≥λ+2. For such a K put
```
m=λ+1, z=K−m, u=m−λ/z, j=floor(u), f=u−j.
U=1−λ/K−(λz/K)[(1−f)/j+f/(j+1)]
 =[z+1−λ/z−λzf(1−f)/(j(j+1))]/(Ku).
```
There is a feasible X iff U≥0, and then the exact possible interval of P(X=0) is [0,U]. In particular for **integer λ=L≥2** the minimum feasible cap is
```
K_min = L+1+ceil((sqrt(1+4L)−1)/2).
```
For instance mean 10 requires cap at least 14, and cap 14 still permits at most 1/196 of bins to be empty. This square-root surcharge is not visible in the variance-only necessary cap L+2.

## Extremal proof by counting from a visit

Size-bias X to get Y on {1,…,K}, with P(Y=i)=iP(X=i)/λ. Then EY=m, Var Y=λ, and P(X=0)=1−λE[1/Y]. Conversely every such Y with λE[1/Y]≤1 gives X by division. The endpoint variance bound λ≤(m−1)(K−m) forces z≥1.

Tilt Y by (K−Y)/z to obtain Z. Its mean is u and
```
E[1/Y]=1/K +(z/K) E[1/Z].
```
Discrete convexity of the reciprocal gives the minimum at Z supported on j,j+1 with weights 1−f,f. Untilt these masses and put the residual at K. It is nonnegative: for the resulting two weights, the algebraic third weight at K is [λ+(m−j)(m−j−1)]/[(K−j)(K−j−1)]>0. (We have 1≤j<j+1<K and λ≥2.) This proves the sharp upper U. The second expression for U follows by isolating the difference between linearly interpolating 1/u and evaluating it.

For the other endpoint tilt by (Y−1)/(m−1). Its mean is v=λ+2. Take the tilted law supported at the adjacent integers around v, with mean v. Untilt and add the residual at 1; its numerator is λ+(m−floor(v))(m−floor(v)−1)>0, with positive denominator. If v is integral, use just the single tilted atom v, valid also at v=K. This construction gives
```
λ E[1/Y]−1 = [(λ−1)b(b+1)+λ²(λ+1−2b)]/[b(b+1)],
b=floor(λ+2).
```
For 2≤λ<3 the numerator is (λ−2)(λ²−5λ+10)≥0. For λ≥3, set r=b−λ∈(1,2]; the numerator is λ²+(r²−r−1)λ−r(r+1)≥λ²−λ−6≥0. Hence whenever the minimum reciprocal expectation is at most 1/λ, mixing the two Y laws reaches 1/λ and gives P(X=0)=0; further mixtures attain the entire interval.

## Integer cap

For integer L, z is integer and the first term in the numerator of U requires z(z+1)≥L. Let z be the smallest such integer. If equality holds, u is integral and the rounding penalty is zero. Otherwise the first term is at least 1/z. It suffices that j(j+1)≥Lz²/4. Here j≥L−z. For z≥4, L≥z(z−1)+1≥3z and L≥3z²/4, so j²≥4L²/9≥Lz²/3. At z=3, L≥7 and (L−3)(L−2)≥9L/4; at z=2, L≥3 and the bound follows from j=floor(1+L/2). The z=1 case is L=2 with equality. Thus the necessary cap is always sufficient at integer means.

As a separate check, enumeration of all nonnegative three-point Y laws at 1,640 pairs of rational means and finite caps reproduced the minimizing reciprocal expectation and verified that the maximizing expectation was at least 1/λ. This theorem certifies what three occupancy moments would force; it neither establishes those moments for Q nor prevents observations arbitrarily far in the future.
