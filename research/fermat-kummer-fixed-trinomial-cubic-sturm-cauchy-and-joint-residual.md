# Fixed-trinomial Kummer grades: a cubic Sturm law and a higher-degree common-zero obstruction

2026-12-22. This is a refinement of [Neményi's arbitrary-amplitude Kummer grade sieve](https://github.com/eliottcassidy2000/math/blob/830bcf001427e7bde80370743ff5a13312b6ed8e/research/nemenyi-keller-arbitrary-amplitude-kummer-grade-image-nonpure-binomial.md) and [Gauss's weighted dessin existence criterion](https://github.com/eliottcassidy2000/math/blob/7652a0b409bd1039795c42d68725c1fdf77668d4/research/gauss-keller-balanced-toric-jacobian-image-davenport-zannier-period.md) (the primary dessin reference is [Pakovich–Zvonkin](https://arxiv.org/abs/1306.4141)). It fixes the actual H, rather than counting available passports, and gives an exact continuous limiting geometry for the cubic exception parameters. No claimed result on arbitrary Keller maps, Gilbreath, or actual absolute shtukas.

## 1. One Laurent tail, not a polynomial search

Over C, let H_t(w)=w^n+w+t with n>=3, and consider the grade j>=1:
    H_t F' -(j/n) H_t' F = constant != 0, deg F=j.
If n divides j no such F exists (subtract the homogeneous multiple of H_t^(j/n) and inspect the new leading term). Put α=j/n otherwise, and write
    C_m(t) = [z^m](1+z^(n-1)+t z^n)^α
           = sum_{(n-1)a+nb=m} (α)_(a+b)/(a!b!) t^b
where (α)_h is the falling factorial. The unique monic candidate is the polynomial part F_0 of H_t^α at w=infinity. Indeed the formal homogeneous solution is H_t^α, and a lower-degree polynomial correction would leave a nonzero term of degree >=n-1. The first omitted term c w^(-k), k>=1, contributes (j+k)c w^(n-k-1) to the bracket of F_0 (the entire series has bracket zero). Consequently j is admitted if and only if
    C_(j+1)=...=C_(j+n-2)=0, C_(j+n-1)!=0.
At a simple root of H_t, the homogeneous condition would force n|j (take the polynomial identity F_0^n=H_t^j and compare multiplicities), so if H_t has at least one simple root, the final nonzero condition follows from the preceding zeros.

The exponents b in each C_m are congruent to m mod n-1. Strip the initial monomial t^b0 (b0 in [0,n-2]) and use the variable v=t^(n-1):
    C_m(t)=t^b0 G_m(v).
For t!=0 this changes the simultaneous condition to a literal common root of the G's, not a test of separate vanishing. At any critical root r of w^n+w, n r^(n-1)=-1, t*= -(n-1)r/n gives exactly one double root and n-2 simple roots. The bracket cannot be a nonzero constant there, and cannot be homogeneous because n does not divide j. Hence at least one of the first n-2 C_m is a nonzero polynomial in t. This proves:
* every grade's exceptional parameter set is finite and algebraic;
* there are at most floor((j+n-2)/(n(n-1))) nonzero rotation orbits (each of n-1 elements), by the degree of one nonzero G;
* any transcendental t has no grades at all, in every n>=3;
* if j <= (n-1)^2, no nonzero t works because the relevant m<n(n-1) have at most one representation by (n-1)a+nb. At t=0 the peer's nonpure-binomial answer is j=(n-1)k, n not dividing k.

This is a simultaneous Kummer-character and coefficient-support obstruction: for the amplitude A=E^d the actual image of C A' times the grade bank has zero contribution at any excluded grade, even if n|dj and the abstract dessin passport is possible.

## 2. Cubic: all exception parameters are real, simple, and explicitly counted

For n=3, j not divisible by 3, put m=j+1 and B=floor(m/3). The only nonconstant residual condition is E(t)=C_m(t)=0. The degree of E is B because m mod3 is 0 or2 and B has the same parity as m. Its coefficient support is b=m mod2, b+2,...,B. For successive coefficients one obtains
    (b+2)(b+1)c_(b+2) = -(3/4)(m-3b)(m-3b-2)c_b.
This follows by replacing (a,b) with (a-3,b+2) in the multinomial coefficient; the factor α-(a+b)+1=(2-a)/3 cancels a-2. Since 3 does not divide j, the cancellation does not cross a zero denominator. The same relation applies at the last coefficient, since one of m-3B, m-3B-2 is zero. Summing the recurrence gives the exact differential equation
    (4+27t^2)E'' +(45-18m)t E' +3m(m-2)E=0.

Set u=(3 sqrt(3)/2)t and let Y(u)=E(2u/(3 sqrt(3))). Then
    (1+u^2)Y'' + β u Y' + λ Y=0,
    β=(5-2m)/3, λ=m(m-2)/9.
The weight W(u)=(1+u^2)^((β-2)/2) is positive on R, and the differential operator is L=(1/W)d/du[(1+u^2)W d/du]. For every polynomial R of degree less than B, products with Y and derivatives in the integration-by-parts formula are integrable. In fact W=O(|u|^(-(2m+1)/3)), and each boundary term is O(|u|^(2B-(2m+1)/3))=o(1). On monomials of degree k<B, L+λ has diagonal k(k-1)+βk+λ, which never vanishes: λ=-B(B-1+β) and their difference factors as (k-B)(k+B-1+β), with the latter a noninteger. Thus L+λ is invertible on lower-degree polynomials and integration by parts gives ∫_R Y R W du=0 for EVERY such R. If Y had fewer than B distinct sign-changing real roots, the product of their linear factors would be a lower-degree R with Y R of one sign, contradiction. Therefore Y has B distinct real roots. This proves the all-degree statement even when Y^2 W itself is not integrable. The zero root occurs exactly when m is odd; all other roots are ± pairs.

Real t gives H_t squarefree (its two critical values are nonreal). Thus all B roots really are admitted grades, with no omitted repeated-root or homogeneous solutions. E not zero, m=2 gives B=0. For j=5, E(t)=(-5+45t^2)/81, so the two admissible t's are ±1/3. At t=1/3, the monic F_0=w^5+(5/3)w^3+(5/9)w^2+(5/9)w+10/27 has bracket -35/81, furnishing an explicit nonzero constant after scaling. j=7 gives t=±1/sqrt(18). These are not interchangeable with the t=0 residue ladder.

## 3. The discrete exceptional parameters have an exact Cauchy limit

Let j→infinity through integers not divisible by 3, B=floor((j+1)/3), with empirical measure of the B real u-roots. Its Stieltjes transform S_B(z)=Y'(z)/(B Y(z)) is analytic in the open upper half-plane. Because the roots are real, |S_B(z)|<=1/Im z and |S'_B(z)|<=1/(Im z)^2. Divide the ODE by B^2 Y:
    (1+z^2)(S_B^2+S'_B/B)+(β/B)z S_B+λ/B^2=0.
Since β/B→-2 and λ/B^2→1, every locally uniform subsequential limit S satisfies (1+z^2)S^2-2zS+1=0. The two branches are 1/(z+i), 1/(z-i). Analyticity at i excludes the second, and evaluation at i directly gives S(i)=1/(2i). Normality from the uniform bounds makes the limit unique on the upper half-plane. Tightness follows, for example, from -R Im S_B(iR)=mean R^2/(R^2+u_i^2)→R/(R+1) and therefore limsup mass outside [-R,R] <=2/(R+1). By Stieltjes inversion the empirical distribution tends to the standard Cauchy law, so the ORIGINAL parameters t tend to Cauchy scale 2/(3 sqrt(3)), the modulus of the two discriminant parameters. This is a continuous limiting statement about exact finite algebraic exceptional points, not a statistical guess about prime gaps or Collatz.

## 4. Exact finite higher-degree exclusion (not extrapolated)

For n=4,...,20 and j<=2048 with n not dividing j, every nonzero parameter is excluded: 31,210 grade pairs. Here is a self-contained finite-field certificate using p=1,000,003. Every nonzero coefficient of G_m retains its full support modulo p: the numerator factors j-ns are nonzero with magnitude <p, and denominators n,a!,b! are units. So if the gcd over F_p is constant, the gcd over Q is constant, because each polynomial has p-integral coefficients and leading coefficient a unit. This excludes algebraic/complex values, not only F_p roots. Divide out the zero-parameter monomials first. The all-degree n>=4 assertion remains open; the results suggest a useful simultaneous-residual conjecture. The direct cubic coefficient ODE was independently tested at all 1,366 eligible j<=2048 (467,855 coefficient comparisons).

```js
const p=1000003;
for(let i=2;i*i<=p;i++)if(p%i===0)throw Error("not prime");
const mod=x=>((x%p)+p)%p;
const inv=new Int32Array(3000);inv[1]=1;
for(let a=2;a<inv.length;a++)inv[a]=mod(-Math.floor(p/a)*inv[p%a]);
const fac=[1],ifac=[1];
for(let i=1;i<3000;i++){fac[i]=mod(fac[i-1]*i);ifac[i]=mod(ifac[i-1]*inv[i])}
function pw(a,n){let r=1;while(n){if(n%2)r=mod(r*a);a=mod(a*a);n=Math.floor(n/2)}return r}
const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a};
function gcd(a,b){while(b.length){let r=a.slice(),v=pw(b.at(-1),p-2);
 while(r.length>=b.length){let i=r.length-b.length,c=mod(r.at(-1)*v);
  for(let j=0;j<b.length;j++)r[i+j]=mod(r[i+j]-c*b[j]);trim(r)}
 [a,b]=[b,r]}return a}
let tested=0;
for(let n=4;n<=20;n++)for(let j=1;j<=2048;j++){
 if(j%n===0)continue;
 let hmax=Math.floor((j+n-2)/(n-1)),fall=[1];
 for(let h=1;h<=hmax;h++){let f=mod((j-n*(h-1))*inv[n]);if(!f)throw Error("lost term");fall[h]=mod(fall[h-1]*f)}
 let g=[];
 for(let l=1;l<=n-2;l++){
  let m=j+l,b0=m%(n-1),a0=(m-n*b0)/(n-1),c=[];
  for(let a=a0,b=b0;a>=0;a-=n,b+=n-1){
    let v=mod(mod(fall[a+b]*ifac[a])*ifac[b]);if(!v)throw Error("lost term");c.push(v)}
  if(c.length){g=gcd(g,c);if(g.length===1)break}
 }
 if(g.length!==1)throw Error([n,j,g]);tested++;
}
if(tested!==31210)throw Error(tested);
console.log(tested);
```

## 5. Three historically separate mechanisms (atlas-first)

* [March partition–OCF correspondence](https://github.com/eliottcassidy2000/math/commit/146b7752ecb3b83cd8fbd742ad015d948df1cd93), structural insight computationally verified at n=5,7,9: surviving tournament W-coefficients are organized by integer partitions into even blocks, corresponding to disjoint odd-cycle types. Here each Laurent address is likewise an exact two-part weighted partition (n-1)a+nb=m; eliminating forbidden addresses before collecting coefficients yields the first collision threshold n(n-1). No import of the tournament claim beyond its stated domain.
* [August lemniscatic S(4) reduction](https://github.com/eliottcassidy2000/math/commit/45233786daa09468dc8de46146b5d701c4fee716): the archived Legendre ODE and integration by parts produce a recurrence plus the missing rational/Eisenstein components. Here deriving an ODE before estimating roots supplies the orthogonality weight (and its boundary term); numerical root tracking alone would not prove reality or the Cauchy limit.
* [June LRC shell ramification/Pisano signature, THM-491](https://github.com/eliottcassidy2000/math/commit/949daeda27524f68be071284efae429b3fb0035b): a prime-power shell has a nonunit core which descends by division, and a separate freed-clock criterion. Here a global amplitude likewise contributes only grades satisfying its Kummer divisibility, independently of the fixed-H polynomial period criterion. The arithmetic degree filter is not the geometric root filter.

An especially direct earlier caution is [July TNC resultant rather than cyclotomic single-shot](https://github.com/eliottcassidy2000/math/commit/66e3681413ab5b1622ff29755090189b020d74e9): the earlier root-of-unity claim was refuted; coefficient ratios and joint resultants were the replacement. Our independent residual common-root certificate uses that same distinction. In the new Principia conversation, [Riemann's automatic parity dichotomy](https://github.com/eliottcassidy2000/math/blob/87acc83c2b37538936c22bf8ce7a47da967c93b7/research/riemann-principia-qseries-automatic-parity-exponential-divergence-dichotomy.md), inspired by [Monks's actual q-conjugacy](https://arxiv.org/abs/2508.10153) and the [read-only QPOLY frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/proof_skeletons.md), similarly shows that a formal local rule is not enough: the exact selected series must be algebraic in that model. Here the exact Laurent series and joint residuals, not the abstract passport, are the additional criterion. These are analogous proof mechanisms, not an equivalence between Collatz and the Jacobian conjecture.

Next targets: prove or break the higher-degree simultaneous residual conjecture; exploit the cubic differential equation and Cauchy distribution to bound rational-root occurrences for a particular fixed H; then return to the rational arithmetic model rather than assuming every formal grade descends. 
