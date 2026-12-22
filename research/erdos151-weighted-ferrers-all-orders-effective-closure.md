# All odd weighted Ferrers tariffs: effective closure of the finite gap

22 December 2026. **The local weighted Ferrers tariff is now proved at every positive row count**, combining the analytic/finite argument below, the exact even theorem, and the independently verified odd census through 1001. This is not a proof of unrestricted Erdős #151.

For even reference sizes define
    c_j=binom(2j,j)/4^j,
    g_j=(1/c_j-1)/(2j).
For m=k+l=2n+1 odd, d=l-k>=3 odd, k<=l, let F(t) be the normalized weighted beta-Bernoulli functional. The balanced odd construction gives F=g_n at t=1/2. We exclude every d>=3 for which F(t)<=g_n might hold.

## 1. Three exact inequalities

The [two-shore Fourier bound](https://github.com/eliottcassidy2000/math/commit/3f4692c1b33ec33d45a4505aed36a8ed89b05830) gives F>=t g_k+(1-t)g_l, and Jensen gives F>=|2t-1|. Thus any potentially minimizing profile satisfies

    F >= (g_k+g_l)/2 - g_n (g_k-g_l)/2.
    F >= (g_k+g_l)/(2+g_k-g_l).                 (I)

The second bound holds without assuming F<=g_n, by minimizing the maximum of the two linear bounds.

At t=1/2, the smooth part of the subgradient is exactly (2d/m)F(1/2). To see this, pair each prefix subset with its complement, writing v=i/k-j/l and r=i+j. Their absolute-value contribution at t=1/2 is |v|m/[2r(m-r)] times subset probability; the smooth derivative of the pair is |v|d/[r(m-r)] times that probability. Terms where v=0 have zero central derivative chosen within their kink and zero value. This works also for the full-prefix term. Thus the selected subgradient gives, upon using |2t-1|<=g_n,

    F(t) >= F(1/2)(1-d g_n/m).                 (II)

For the [named CDF jump inequality](https://github.com/eliottcassidy2000/math/commit/e22ec8840a80d80cbdd9ca50f6189a7172f3c055), fix equal mass for this calculation only. A jump at i/(2k) has fraction theta_i={di/k} in the l-grid. Its beta-integrated squared jump is
    J_ki=c_i c_(k-i)/(2i c_k) >= c_i/(2i).
Retain just the first interval i<=h=floor(k/d), so theta_i=di/k (the endpoint contributes zero when integer). Since the first two truncated central-binomial sums are
    sum_(i=0)^h c_i=(2h+1)c_h,
    sum_(i=0)^h i c_i=h(2h+1)c_h/3,
we have the explicit bound

    F(1/2) >= (g_k+g_l)/2 + E0,
    E0=(d/(4kl))*[(2h+1)c_h(1-dh/(3k))-1],    (III)

taking E0=0 when h=0. This accounts for the actual intervals of the two CDF grids, rather than using an approximate normal distribution. Any negative computed lower bound may also be replaced by zero.

## 2. All k>=10000, any odd d>=3: analytic exclusion

Put s=1/sqrt(k)<=.01, y=d/k, A= sqrt(pi)/2 (so .88<A<.89).
Use classical Wallis bounds

    1/sqrt(pi(j+.5)) <= c_j <= 1/sqrt(pi j).

Equivalently, writing H(j)=A/sqrt(j)-1/(2j),

    H(j) <= g_j <= H(j)+A/(4 j^(3/2)).

Also g_n<=.9s and g_k<=.9s in this range.

### Outer shore d>=6 sqrt(k)

Set
    U(y)=(1+1/sqrt(1+y))/2-1/sqrt(1+y/2),
    V(y)=(1+1/(1+y))/2-1/(1+y/2).

Since n=k+d/2-1/2, shifting the midpoint by half costs at most A s^3/4 in H, and its Wallis correction costs at most another A s^3/4. Thus
    (g_k+g_l)/2-g_n >= A s U - (s^2/2)V - (A/2)s^3.
For 0<=y<=1, V<=y^2/4 by the second-derivative bound, and
    g_k-g_l <= A s y/2 + (A/4)s^3.
Using (I), the gap divided by s is at least
    .88 U(y) - .125 s y^2 - .201 s y - .447 s^2.
(The final term includes the s^3 contribution from multiplying the Wallis correction by g_n; all decimal constants here denote rational inequalities.)

For y<=.1 the convexity Jensen estimate U>=3y^2/[32(1+y)^(5/2)] exceeds .073 y^2. The resulting bound is >=.0629 y^2-.201 sy-.447s^2, strictly positive at y=6s and increasing for y>=6s.
For .1<=y<=.2, U>.059 y^2, and the lower bound >=.0506 y^2-.00201 y-.0000447 is positive at .1 and increasing.
For .2<=y<=1, U>.0165 y^2, and the lower bound >=.0132 y^2-.00201 y-.0000447 is positive at .2 and increasing.
For y>=1, U is increasing and U(1)>.037; V<=1 and g_k-g_l<=.9s. The normalized gap is >=.88*.037-.005-.00405-.0000445>0.
So all d>=6 sqrt(k) are excluded.

### Inner shore 3<=d<=6 sqrt(k)

First, the even sequence g_j is decreasing and discretely convex. In fact if u_j=1/c_j, its decrement is
    Delta_j=g_j-g_(j+1)=u_j/[2j(2j+1)]-1/[2j(j+1)].
The two terms separately have successive ratios 2j/(2j+3) and j/(j+2). For j>=3 this implies Delta_(j+1)<=j/(j+1) Delta_j: the necessary term ratio is
    u_j(j+1)/(2j+1)>=(2j+3)/(j+2),
verified at j=3 and for j>=4 because the left ratio increases and is already >2. At j=1,2 check directly. Thus
    g_n-(g_k+g_l)/2 <= Delta_n/2 <= sqrt(pi)/(8n sqrt(n+.5)) < .223/k^(3/2).

In (III), h>=k/d-1, (2h+1)c_h>=2sqrt(h+.5)/sqrt(pi), and 1-dh/(3k)>=2/3. Hence
    k^(3/2) E0 >= (k/l) [sqrt(d)/(3sqrt(pi))*sqrt(1-d/(2k))-d/(4sqrt(k))].
Since d<=6 sqrt(k), s<=.01, the RHS is at least .174 sqrt(d)-.25 d/sqrt(k), using k/l>=1/1.06>.943 and sqrt(1-d/(2k))>=sqrt(.97)>.984.
The extra tangent budget from (II) is
    g_n/(1-dg_n/m)-g_n <= .406 d/k^2
because g_n<=.9/sqrt(k), m>=2k, dg_n/m<=.00027.
Combining the two budgets, suffices to show
    .174 sqrt(d) - .656 d/sqrt(k) > .223.
The LHS is concave in d. At d=3 it is >=.174 sqrt(3)-.01968>.223; at d=6 sqrt(k) it is >=.174 sqrt(600)-3.936>.223. Every inner d is excluded. This completes every k>=10000, with no assertion that t is exactly 1/2 beforehand.

## 3. Every k<10000: certified finite bounds, plus monotone tail

For each k=1,...,9999 check O(sqrt k) odd d starting at 3 and ending at the greatest odd d<=20+7 sqrt(k), using (II),(III). Exact fixed-point intervals with 30 decimal places enclose c_j and g_j, and every subsequent bound is rounded outward using integer arithmetic. The replay below encounters 2,423,169 profiles. Only 6,022 fail this sufficient test, and ALL have m<=641 (largest k=301).

It remains to certify *all* d beyond the checked endpoint, not simply stop there. Let
    Q(d)=(g_k+g_l)/(2+g_k-g_l)-g_n.
The second inequality in (I) excludes when Q(d)>0. For d increasing by 2, l increases by2 and n by1. The derivative of (g_k+z)/(2+g_k-z) with respect to z is at most (1+g_k)/2 for z<=g_k. The proven discrete convexity of g and Delta recursion therefore give
    Q(d+2)-Q(d) >= Delta_n-(1+g_k) Delta_l.
For n>=3, iterating Delta_(j+1)<=j/(j+1) Delta_j yields Delta_n>=l/n Delta_l. Therefore Q is nondecreasing from any d where l/n>=1+g_k. The ratio l/n is itself nondecreasing in d. The exact endpoint test verifies BOTH Q(d)>0 and l/n>=1+g_k at every one of the 9,999 endpoint pairs (and n>=3). Thus the entire unchecked infinite tail is excluded.

The residual finite cases with m<=641 are all within the independently certified [odd census through 1001](https://github.com/eliottcassidy2000/math/commit/38c8b9655d0c07dfb6089ea3d1a061f9c67d7c9e), which compared exact one-sided slopes and exact objective values. That census excludes every unbalanced profile. Consequently all odd row counts have been covered.

## 4. Reproducible interval certificate

```js
const S=10n**30n,max=20000,cl=[S],ch=[S],gl=[0n],gh=[0n];
for(let j=1;j<=max;j++){
 const u=BigInt(2*j-1),v=BigInt(2*j);
 cl[j]=cl[j-1]*u/v;
 ch[j]=(ch[j-1]*u+v-1n)/v;
 gl[j]=(S*S/ch[j]-S)/v;
 gh[j]=((S*S+cl[j]-1n)/cl[j]-S+v-1n)/v;
}
let total=0,fail=0,last=0,maxm=0,endfail=[];
for(let k=1;k<10000;k++){
 let lastd=0;
 for(let d=3;d<=20||(d-20)**2<=49*k;d+=2){
  lastd=d;
  let l=k+d,n=(k+l-1)/2,h=Math.floor(k/d),m=k+l;
  let BK=BigInt(k),BL=BigInt(l),BD=BigInt(d),BH=BigInt(h),BM=BigInt(m);
  let e=0n;
  if(h){
   let v=(2n*BH+1n)*cl[h]*(3n*BK-BD*BH)/(3n*BK)-S;
   if(v>0)e=BD*v/(4n*BK*BL);
  }
  let lb=(gl[k]+gl[l])/2n+e;
  let factor=S-(BD*gh[n]+BM-1n)/BM;
  if(lb*factor/S<=gh[n]){fail++;last=k;maxm=Math.max(maxm,m)}
  total++;
 }
 let d=lastd,l=k+d,n=(k+l-1)/2;
 if((gl[k]+gl[l])*S<=(2n*S+gh[k]-gl[l])*gh[n]
    ||BigInt(l)*S<BigInt(n)*(S+gh[k])||n<3) endfail.push(k);
}
if(total!==2423169||fail!==6022||last!==301||maxm!==641||endfail.length)throw Error("bound");
```

All comparisons involving c_j, g_j, E0, the endpoint ratios and the tangent bound are outward-rounded BigInt integers. The small loop counters and divisions producing floor(k/d) are exact in the stated ranges.

**Result.** For m=2n or 2n+1 (n>=1),
    rho_m = ((2n+1) binom(2n,n)-4^n)/(4n binom(2n,n)).
For m=1 rho=0. The balanced reduced sign profile and equal total masses attain this for all m; for even m use the exact [Fourier-AMGM solution](https://github.com/eliottcassidy2000/math/commit/2ee6ed59b0cc86379e7b36b36f66069646d61d30), and for odd m the result just proved plus the known deletion identity. This settles the sharp local weighted Ferrers tariff, not yet the unrestricted graph-theoretic Erdős #151 conjecture.