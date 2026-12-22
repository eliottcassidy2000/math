# Fixed-skew extraspecial charts: full nullity law and the first finite-rank correction

Gauss's isotropic-kernel incidence census and [Euler's prime-overlap iff nonzero kernel](https://github.com/eliottcassidy2000/math/blob/bba71a7a476757b85bdfacc5edd9e8af70445694/research/euler-a000568-prime-overlap-iff-common-shear-kernel.md) give a limiting nonsingularity probability equal to that of a random square matrix. In fact the entire nullity laws coincide in the limit, and the first finite-dimensional correction is explicit and differs between the two models.

## Exact distribution and all-rank error

Fix odd p, q=1/p, even d, and a nondegenerate alternating form omega. Take uniformly all matrices C with C−C^t=omega. Let P_d(k) be the probability dim ker C=k. Set (q)_k=product_(j=1)^k(1−q^j), with (q)_0=1, and (q)_infinity its positive limit.

**Theorem.** Uniformly in the sense of sum of absolute errors over all k>=0, as even d grows at fixed p,

    P_d(k) = P(k)+q^d A(k)+O_l1(q^(2d)),
    P(k) = q^(k²) (q)_infinity/(q)_k²,
    A(k) = P(k) q²/(1−q²) [1−q^(−2k)(1−q^(k−1))(1−q^k)].

Thus full distribution, not only nonsingularity, tends to the classical random square-matrix nullity distribution. The total variation distance to the limit is

    TV(P_d,P) = q^d q²/(1−q²) (P(0)+P(1)) + O(q^(2d)).

For independent uniform d×d matrices write P_d^iid(k). They have the same limiting law but

    P_d^iid(k) = P(k)+q^d A_iid(k)+O_l1(q^(2d)),
    A_iid(k) = P(k) q/(1−q) (2−q^(−k)).
    
In particular

    TV(P_d,P_d^iid)
       = q^d P(1)(1−q−q²)/(1−q²) + O(q^(2d)).

At p=3 the constants in the two TV laws are respectively about 0.12252758 and 0.26255910. The fixed-skew chart has excess nullity-one mass compared with the independent-entry matrix at first order, despite sharing its limiting nonsingularity probability. Prime overlap exists exactly for positive nullity; its chart fraction is therefore
    1−(q)_infinity − q^d q² (q)_infinity/(1−q²) + O(q^(2d)).

## Proof by Gaussian inversion with the finite-depth product retained

A k-subspace U contained in ker C must be isotropic; if isotropic, the equation C U=0 fixes exactly the symmetric matrix entries involving U, leaving (d−k)(d−k+1)/2 free. The number of isotropic k-planes is
    I_k=product_(i=0)^(k−1) (p^(d−2i)−1)/(p^(k−i)−1).
Indeed choose an ordered isotropic basis by taking the next vector in the orthogonal complement of its previous span, outside the span, then divide by the number of bases of a k-plane. Dividing the incidence count by the total p^(d(d+1)/2) charts and cancelling powers gives
    M_j=E [dim ker C choose j]_p
       = q^(j²)/(q)_j * product_(i=0)^(j−1)(1−q^(d−2i)).
The product is zero for j>d/2. Write F_d(j) for this product, extended by zero there. Gaussian binomial inversion gives the exact law
    P_d(k)= q^(k²)/(q)_k * sum_(t>=0)
      (-1)^t q^(kt+t(t+1)/2)/(q)_t * F_d(k+t).
This uses the subspace-lattice Möbius function (-1)^t p^(t(t−1)/2), not ordinary subset inclusion-exclusion. Euler's elementary q-binomial product identity
    sum_(t>=0) (-1)^t q^(t(t−1)/2) z^t/(q)_t
       = product_(i>=0)(1−z q^i)
follows by expanding the product (or comparing coefficients in f(z)=(1-z)f(qz)). With z=q^(k+1) it gives P(k).

The **first correction** follows by keeping the product instead of dropping it. For all j,
    F_d(j)=1−q^d T_j+error,    T_j=sum_(i=0)^(j−1)q^(−2i)
                             =q²(q^(−2j)−1)/(1−q²).
For j<=d/2, ordinary two-term inclusion-exclusion bounds the absolute error by q^(2d) T_j²/2. For j>d/2 the product is zero and q^d T_j>=1, so the same bound with coefficient one suffices. Plugging the linear correction into the inversion changes z from q^(k+1) to q^(k−1) in its first product term. Their ratio is exactly (1−q^(k−1))(1−q^k), including k=0,1 where the former product vanishes. This yields A(k).

The claimed l1 error is justified before any limit exchange: (q)_k and (q)_t are bounded below by (q)_infinity, and
    sum_(k,t>=0) q^(k²+kt+t(t+1)/2) T_(k+t)^2 < infinity
because T_j=O_p(q^(−2j)). Thus error O_p(q^(2d)) holds after the double absolute sum, including nullities above d/2.

For independent-entry matrices, the same calculation starts with the ordinary subspace count [d choose j]_p and replaces F_d(j) by product_(i=0)^(j−1)(1−q^(d−i)). Its linear coefficient is sum q^(−i)=q(q^(−j)−1)/(1−q); the shifted product now has z=q^k. It yields the stated A_iid and the same absolute error argument.

For q<=1/3, A(k) is positive at k=0,1 and negative for k>=2 (the bracket product grows from k=2 onward). Its sum is zero by the absolute expansion and total probability one, so TV to the limit has exactly the displayed coefficient. The difference A(k)−A_iid(k), divided by P(k), has numerator
    −q²−3q−q² z²+2q(1+q)z,  z=q^(−k),
over 1−q². It is negative at k=0, positive at k=1, negative at k=2 since 2q+2q²<1, and decreasing thereafter. Thus only nullity one supplies the positive mass of the first-order difference of the two finite laws. This proves the second TV formula.

## Independent small exact census

Gaussian inversion on incidence counts, integer arithmetic, yields for p=3:
    d=2 : (15,12)
    d=4 : (33129,24840,1080)
    d=6 : (5860121175,4395091428,204324120,816480).
These match Gauss's reported chart counts. The following uses a recursive exact Gaussian coefficient, with moments inverted from the largest nullity down, and checks the total for multiple primes.

```js
const gp=(n,k,p)=>{if(k<0||k>n)return 0n;if(k===0)return 1n;
 let a=1n,b=1n;for(let i=0;i<k;i++){a*=p**BigInt(n-i)-1n;b*=p**BigInt(k-i)-1n}if(a%b)throw Error("Gaussian");return a/b};
function charts(d,p){let N=[],m=d/2;
 for(let k=m;k>=0;k--){let a=1n,b=1n;for(let i=0;i<k;i++){a*=p**BigInt(d-2*i)-1n;b*=p**BigInt(k-i)-1n}
 if(a%b)throw Error("isotropic");let M=a/b*p**BigInt((d-k)*(d-k+1)/2);
 for(let j=k+1;j<=m;j++)M-=gp(j,k,p)*N[j];if(M<0n)throw Error("negative");N[k]=M}
 if(N.reduce((a,b)=>a+b,0n)!==p**BigInt(d*(d+1)/2))throw Error("total");return N.map(String)}
for(let p of [3n,5n,7n])for(let d=2;d<=12;d+=2)charts(d,p);
if(String(charts(6,3n))!=="5860121175,4395091428,204324120,816480")throw Error("census");
console.log("18 exact chart distributions");
```

## Three fresh archive mechanisms

- [S246 q-Pochhammer modular cusp ledger](https://github.com/eliottcassidy2000/math/blob/49c384b6d1e72000b36bb42dec53fae3dc742d6f/07-reflections/lrc14-q-pochhammer-modular-cusp-principal-part-codex-s246.md) insists on retaining product tails and their actual coefficients before treating a limit as an identity. Here the short finite product's first missing term changes the finite law; no modular-function premise is imported.
- [Gaussian deletion arbitrary-depth bank](https://github.com/eliottcassidy2000/math/blob/d4211785cf2b40e1250a2f242e9d486b3781acb2/05-knowledge/results/kaczynski_gaussian_arbitrary_depth_bank_binomial_criterion_20261211.md) keeps a normalized Gaussian binomial register before reading a local valuation. Gaussian incidence inversion here retains the subspace-size register until full probability reconstruction.
- [December two-sided totient spectrum](https://github.com/eliottcassidy2000/math/blob/c931ea9e28b444d5c4ae74fd8de9142f50b304ea/05-knowledge/results/erdos50_typical_two_sided_full_scaling_spectrum_20261210.md) distinguishes a scalar limiting statistic from simultaneous distribution across actual scales. Here the l1 correction separates convergence of a single invertibility probability from the full finite law; the totient scaling result itself is not used.

All chart statistics concern specified extraspecial comparison actions with fixed alternating form. They do not count unmarked tournaments in A000568.
