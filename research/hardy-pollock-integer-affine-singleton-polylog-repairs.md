# Integer-affine fifth terms give only a polylogarithmic repair count

[Kaczynski's affine-menu bound](https://github.com/eliottcassidy2000/math/blob/b180b3c25bfaeeb888ba9b0ef54c832e0f7c3c9c/research/pollock-smooth-centers-affine-fifth-density-zero.md) allows rational laws for the fifth shifted index on the original forbidden deficit 24a−48. For **integer-affine** laws t=λa+μ with λ,μ integers, the X^(2/3) factor can be removed entirely: with a fixed nonempty set S of allowed center primes and any fixed finite menu, there are
```
O((1+log X)^(|S|−1))
```
repairable starts a∈[X,2X], for the two solid laws combined. For |S|=1 it is O(1) per dyadic interval. The same bound holds for any fixed rational-affine menu whose eligible residual cubics are squarefree over Q. This does not handle freely varying fifth terms.

## Squarefreeness holds for every eligible integer slope and intercept

After subtracting the fifth term use the two integer polynomials
```
F_T = 224a³−144a²+280a−t³+t,
F_O = 448a³−288a²+584a−2t³−t.
```
The former is twice the three-scaled tetrahedral residual (so a valid center divides it); the latter is the three-scaled octahedral residual. For sufficiently large a, λ<0 gives invalid t, and λ≥7 gives negative residuals. The remaining λ are 0 through 6. The modular certificates below make the complete cubic squarefree for **every** residue of μ at the specified prime, with leading coefficient nonzero. The tetrahedral and octahedral primes are both 3 except for λ=2 (both 13) and λ=5 (7 and 5 respectively).

```js
for(let l=0n;l<=6n;l++){
  for(let solid=0;solid<2;solid++){
    const p=l===2n?13n:l===5n?(solid?5n:7n):3n;
    for(let m=0n;m<p;m++){
      const [A,B,C,D]=solid
        ?[448n-2n*l**3n,-288n-6n*l*l*m,584n-l-6n*l*m*m,-m-2n*m**3n]
        :[224n-l**3n,-144n-3n*l*l*m,280n+l-3n*l*m*m,m-m**3n];
      const disc=B*B*C*C-4n*A*C**3n-4n*B**3n*D-27n*A*A*D*D+18n*A*B*C*D;
      if(A%p===0n||disc%p===0n)throw Error([l,solid,m]);
    }
  }
}
```

## Bounded fibers and a thin multiplicative window

For a fixed squarefree integer cubic F and fixed prime p, the number of roots modulo p^e is bounded independently of e. Bézout applied to F and F' after clearing denominators gives integer polynomials U,V and a nonzero integer R with UF+VF'=R. At any root mod p^e for e>2v_p(R), the derivative has valuation at most v_p(R). If two roots with the same prefix modulo p^(v_p(R)+1) differ first at order j<e−v_p(R), the linear term in their difference has valuation j+v_p(F')<e, strictly less than the quadratic remainder. This contradicts their being roots. Each prefix therefore supplies at most p^v_p(R) roots mod p^e; small e also give a constant bound. CRT gives O(1) roots modulo a center b supported on S.

A nonvanishing positive residual is comparable to a³, and the strict quartet walls make its scaled value comparable to b³. Thus b∈[cX,CX], and a∈[X,2X] sees only O(1) representatives of a fixed residue modulo b. In the multiplicative window, choose all but one of the |S| exponents in O((1+log X)^(|S|−1)) ways; the last exponent, if any, has a bounded number of choices because C/c is fixed. So this already bounds the number of candidate pairs, before testing any norm. A fixed rational law works identically after clearing denominators if its residual cubic is squarefree and has positive leading term. The genuinely variable singleton remains outside the argument.
