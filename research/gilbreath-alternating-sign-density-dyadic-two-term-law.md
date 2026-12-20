# The signed wheel conflict has a two-term dyadic average

Let δ_m be the conditional conflict probability in [Euler's exact signed wheel model](https://github.com/eliottcassidy2000/math/blob/3032a17d92c74f1eb43b576994769eb0460b8626/research/euler-gilbreath-alternating-sign-conflict-exact-density.md). The conditioning is on a wheel-admissible alternating suffix, *not* on consecutive primes. With natural logarithms and Euler's constant γ, as integer X tends to infinity,

    Σ_(X≤m<2X) δ_m
      = (log 2)/3 · [1 + (γ−1−log 2)/log X] + o(1/log X),

    (1/X) Σ_(X≤m<2X) mδ_m
      = (1/3) · [1 + (γ−1−log 2)/log X] + o(1/log X).

So the average conditional false-positive probability in that dyadic block is asymptotic to (log 2)/(3X). No distribution theorem for prime gaps is used.

## Swap prime and length before estimating

Write h=p−m. The intermediate wheel count simplifies to N_p=2h(p−1)+1. With S_m=Σ_(m+2≤p≤2m+1)1/N_p, Euler's product gives δ_m=(2/3)S_m+O(S_m²). The trivial harmonic upper bound S_m=O(log m/m) handles the quadratic remainder in both averages. Replacing p−1 by p in the summand costs only O(log m/m²) in S_m. Thus for the unweighted sum, each prime contributes (3p)^(-1) times the sum of 1/h over its allowed h. For the weighted average its contribution is (3X)^(-1) times the sum of 1/h−1/p.

For fixed p the exact harmonic range has endpoints

    max(2,p−2X+1)  ≤ h ≤  min(p−X, floor((p+1)/2)).

Write t=p/X. For 1<t≤2 the harmonic sum is log X+log(t−1)+γ−1+o(1). For 2<t≤4 it is log[t/(2(t−2))]+o(1). In the weighted calculation additionally subtract the term count divided by p: its limit is (t−1)/t on the first region and 2/t−1/2 on the second.

Use [the classical prime number theorem with error](https://www.persee.fr/doc/marb_0770-8459_1899_num_59_1_2449) to integrate the profiles with density X/(log X+log t). This is ordinary prime counting on a fixed dyadic region. For details at the logarithmic singularities, remove strips of width (log X)^(-3) around t=1 and t=2 *from the non-leading profiles only*. Even summing over all integers the discarded harmonic terms are O(X loglog X/log³ X + log X); the same bound applies to the corresponding integrals. On the remaining intervals the harmonic approximations are uniform, and the bounded-variation norms of the non-leading profiles are O(loglog X). Partial summation against π(u)=Li(u)+O_A(u/log^A u), for fixed A≥4, therefore gives an error o(X/log X) at the scale of the prime sums. The leading log X term is evaluated on all 1<t≤2 without trimming.

For the unweighted formula the coefficient inside the factor 1/3 is

    ∫₁² [log(t−1)+γ−1−log t] dt/t
      + ∫₂⁴ log[t/(2(t−2))] dt/t
    = (log 2)(γ−1−log 2).

Here the −π²/12 and +π²/12 from the two ends cancel. For the weighted formula the coefficient is

    ∫₁² [log(t−1)+γ−1−log t−(t−1)/t] dt
      + ∫₂⁴ [log[t/(2(t−2))]−2/t+1/2] dt
    = γ−1−log 2.

This keeps the signed CRT overlap, the dyadic taper from the staircase, and a harmonic prime-side correction in a single model. Swapping the order is what avoids needing control of primes in short intervals for individual m. The averages do not imply a pointwise law for mδ_m or the frequency of any certificate in a genuine prime-gap tape.

## Numerical illustration

At X=8192 the respective observed values are 0.201646 and 0.290975. The two-term estimates are about 0.2024 and 0.2921; the leading limits alone are 0.231049 and 0.333333.

```js
console.log((()=>{const R=[128,256,512,1024,2048,4096,8192],U=4*R.at(-1)+3,C=new Uint8Array(U+1),P=[];for(let p=2;p<=U;p++)if(!C[p]){P.push(p);for(let j=p*p;j<=U;j+=p)C[j]=1}
return R.map(X=>{let us=0,ws=0,near=0;for(let m=X;m<2*X;m++){let p1=0,p2=0;for(const p of P){if(p<m+2)continue;if(p>2*m+1)break;let z=1/(2*(p-m)*(p-1)+1);p1+=Math.log1p(-z);p2+=Math.log1p(-2*z);}
let d=Math.expm1(p2)/3-4*Math.expm1(p1)/3;us+=d;ws+=m*d;near=Math.max(near,m*d);}
return [X,us,ws/X,near];});})());
```
