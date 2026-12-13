# Exact finite covariance and the fourth-cumulant correction in the random tournament spectrum

This supplements the [joint Gaussian limit](https://github.com/eliottcassidy2000/math/blob/5861605ebae1144374d45d343dd2b9a94d853522/research/random_tournament_balance_distance_and_triangle_deficit_joint_clt_20261213.md) and the [cycle expansion for distinct vertices](https://github.com/eliottcassidy2000/math/commit/e91d2bd04bf254ee9a64bc24e53a7a24a4b98423). The finite fourth cumulant of total triangle deficit also has a repeated-vertex correction, not just the distinct four-cycle term.

Let M=n−1, S_i=2d_i−M and S_M be a sum of M independent fair signs. Write a=E|S_M|, t=P(S_M=0), and ε=1 if M is odd and zero otherwise. Define
```
W = Σ |S_i|/4,
B = Σ S_i²/8 = n(n²−1)/24 − C₃,
G = Σ sign(S_i), with sign(0)=0.
```
For n≥3 the exact formulas are
```
Var(W)   = n(M−a²)/16,
Var(B)   = n M(M−1)/32,
Cov(W,B) = n(M−ε)a/32,
Var(G)   = n(1−t−a²/M),
Cov(G,W) = Cov(G,B) = 0,
κ₄(B)    = n M(M−1)(3M²−24M+35)/256.
```
In particular the excess kurtosis of B is 4(3M²−24M+35)/[n M(M−1)]. It is negative at n=3,…,7, positive from n=8 onward, and asymptotic to 12/n. This is a cumulant identity, not an Edgeworth expansion or a uniform approximation of tail probabilities.

## Second moments

Any two vertex scores share just their common arc; the remaining signed sums are independent and symmetric. Conditional on the arc, each even score-reading has a distribution that does not depend on its sign. Therefore the absolute scores at distinct vertices are pairwise independent, and any covariance of even additive readings is exactly n times the one-vertex covariance. For the sign reading the two conditional means instead are opposite: ±β, with β=E sign(S_(M−1)+1)=a/M by sign exchangeability. This gives the displayed sign variance. Simultaneous reversal negates G and preserves W and B, giving the two zero covariances.

To compute the mixed absolute/quadratic moment, let R=S_(M−1). Conditioning on one sign and summing over the M choices gives
```
E|S_M|³ = (M/2) E[(R+1)|R+1| − (R−1)|R−1|]
        = 2M E|R| + M P(R=0).
```
Since a=E|R|+P(R=0), and M P(R=0)=εa by the same sign exchangeability, E|S_M|³=(2M−ε)a. Finally Var(S_M²)=2M(M−1). These yield the stated finite covariance matrix. The normalized correlation tends to 1/√(π−2) by a~√(2M/π).

## Fourth cumulant: repeated vertices matter

Write Y_i=S_i²−M. In the index expansion of κ₄(ΣY_i), all types involving exactly two distinct indices vanish by pairwise independence. For three distinct indices with one repeated, the cumulant is E[Y_i² Y_j Y_k]. Condition on their internal triangle. The three outside sums are independent, and an internal score is either extreme (two equal incident signs) or canceled. The extreme indicator has mean one half, and the product of the three centered indicators is always −1/8: there are zero or two extremes. The conditional mean gaps are 4 for Y and 16(M−2) for Y²; the latter follows from evaluating (R+2)²−M squared and subtracting the R version with E R²=M−2. Thus a repeated-vertex term is **−32(M−2)**. Its multiplicity in the ordered expansion is 6nM(M−1).

For four distinct indices, the all-even conditional score mean has just two levels, according as the vertex is extreme in the internal K₄ or not. The gap for Y is 8. The number of extremes is 0, 1, 2 with probabilities 3/8, 1/4, 3/8: an extreme has probability 1/4, two named extremes probability 1/16, and no tournament has more than one source and one sink. The product of four centered extreme indicators therefore has mean 3/256. The distinct-vertex cumulant is **+48**, with multiplicity nM(M−1)(M−2).

At one vertex, expanding the even moments of a fair-sign sum gives κ₄(S_M²)=48M⁴−288M³+512M²−272M. Adding the three index types gives
```
κ₄(Σ Y_i) = n[48M⁴−288M³+512M²−272M − 144M(M−1)(M−2)].
```
Divide by 8⁴ and factor to obtain the formula. In particular the repeated-vertex term outweighs the positive distinct-cycle term in the correction to the independent-score approximation.

## Exact replay

This checks the mixed covariance, sign variance, and fourth cumulant by summing over every labeled tournament through order six. The integers below are for the unscaled sums.
```js
const I=BigInt;
function check(b){if(!b)throw Error("check failed");}
for(let n=3;n<=6;n++){
  const m=n-1,E=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
  const L=1<<E.length,D=I(L),Q=1n<<I(m);
  let a=0n,t=0n;
  for(let z=0;z<1<<m;z++){
    let s=-m;for(let b=z;b;b&=b-1)s+=2;
    a+=I(Math.abs(s));if(!s)t++;
  }
  let cov=0n,sg=0n,v2=0n,v4=0n;
  for(let z=0;z<L;z++){
    const H=Array(n).fill(-m);
    E.forEach(([i,j],k)=>H[z>>k&1?i:j]+=2);
    let u=0,v=-n*m,g=0;
    for(const s of H){u+=Math.abs(s);v+=s*s;g+=Math.sign(s);}
    const x=I(v);
    cov+=I(u)*x; sg+=I(g*g); v2+=x*x; v4+=x*x*x*x;
  }
  check(cov*Q===D*I(n*(m-(m%2)))*a);
  check(sg*Q*Q*I(m)===D*I(n)*(I(m)*Q*(Q-t)-a*a));
  check(v4*D-3n*v2*v2===D*D*I(16*n*m*(m-1)*(3*m*m-24*m+35)));
  console.log(n,"verified");
}
```

## Archive lenses

- [November random growth / two-edge path energy](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/05-knowledge/results/session191_tournament_growth_20261104/random_growth/PROOF.md) keeps both the leading score term and dependence from more complicated edge patterns; here the internal sampled tournament is the dependence carrier.
- [Conditional Gaussian rare-heat seam](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/05-knowledge/results/conditional-gaussian-shapes-on-rare-heat-seams.md) separates a folded observable from the physical input. Here the common arc disappears from even conditional laws but remains in the signed read.
- [Pascal boundary Hermite hierarchy](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/05-knowledge/results/kaczynski_pascal_boundary_noise_hermite_moment_hierarchy_20261212.md) suggests checking the first non-Gaussian coefficient after a limiting law. Here repeated indices provide an exact negative correction even though the distinct four-vertex coefficient is positive.
