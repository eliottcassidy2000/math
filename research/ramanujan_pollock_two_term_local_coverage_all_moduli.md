# Two tetrahedral or octahedral values suffice modulo every integer

Write T(n)=n(n+1)(n+2)/6 and O(n)=n(2n²+1)/3. For every positive modulus m, every residue is a sum of **two positive-index tetrahedral numbers**, and also of **two positive-index octahedral numbers**, modulo m. This extends the old [2–3-smooth one-term charts](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md). It is not a bound on integer sizes or a full Pollock representation.

## Good primes

For p>3, consider f(x)=x³+ax with a nonzero modulo p. Both polynomials have this form after translating the input or scaling the output by a unit. Put c=−a and let χ be the quadratic character of F_p. Distinct equal-value inputs satisfy x²+xy+y²=c. The conic has p−χ(−3) points: after completing the square it is a nonzero norm fiber in a quadratic algebra, with p−1 points in the split case and p+1 in the field case. If D is its number of diagonal points, D is also the number of output fibers with exactly two distinct inputs. Indeed each such cubic fiber has one double root and a simple third root; conversely each diagonal root of 3x²=c is a double root for its output, with a distinct simple root and a different output from the other critical point. If n₃ is the number of three-element fibers, then
```
2D+6n₃=p−χ(−3)−D.
```
Consequently the image size is p−D−2n₃=(2p+χ(−3))/3, strictly larger than p/2. Every nonempty fiber contains a simple root (a triple root would force a=0). Thus for a target n, the image and its reflection n−image intersect in at least (p+2χ(−3))/3 residues, each yielding a representation by two values with both derivatives units. Hensel lifts either variable to any specified p-power target above that residue.

At 2 and 3 use the archived one-term permutations T(6x+3) and O(3x) on all 2–3-smooth moduli; holding a second summand fixed does not affect surjectivity. Chinese remaindering joins the two input registers. For m composite, taking each input in its positive congruence class modulo 6m preserves both polynomial residues, since 6 clears the coefficients. That gives positive indices as claimed.

## Where the cutoff actually is

[Brady's seven-octahedral theorem](https://arxiv.org/abs/1509.04316) supplies positive representations for integers greater than exp(10^7); it does not follow from congruence surjectivity. The tetrahedral five-term question likewise does not follow. For each fixed nonnegative N the local representability interval is now **all moduli**, already using only two terms; what’s absent is a compatible choice inside a box of positive indices with terms of order at most N. A numerical cutoff needs a genuine size argument or an exact global certificate, rather than enlarging another residue bank. The [proved icosahedral and dodecahedral cases of Pollock](https://doi.org/10.1093/imrn/rnaf180) concern different polynomials and term budgets.

## Small replay

```js
function test(N=300){let cnt=0;const T=x=>x*(x+1)*(x+2)/6,O=x=>x*(2*x*x+1)/3;for(let m=2;m<=N;m++)for(let f of [T,O]){
const A=new Set(Array.from({length:6*m},(_,i)=>f(i+1)%m)),B=new Set();for(let a of A)for(let b of A)B.add((a+b)%m);if(B.size!==m)throw Error(m);cnt++;}
return cnt}
console.log(test()); // 598 modulus/polynomial checks
```

Archive scope: the bare two-term coverage and 2–3 charts were already established in the [December 9 Fermat–Bott–Pollock note](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/fermat_bott_simplex_pollock_20261209.md#3-pollocks-two-summand-local-theorem). The refinement here is the exact good-prime image size and a uniform lower bound on the number of distinct image-value pairs with two noncritical lifts, not a new bare coverage theorem.
