# A CRT count can stay nonreal-rooted forever below binomial variance

A [two-site permanent collision](https://github.com/eliottcassidy2000/abstract-structures/blob/cbcaba489fd005effb1f921999e352941baaec7f/abstract-concepts/gilbreath-one-residue-collision-outlasts-every-clean-tail.md) can be recognized just by variance: with two sites, above-binomial variance is equivalent to a negative discriminant. With three sites this diagnostic fails permanently. There is a literal CRT experiment with **strictly below-binomial variance and a nonreal root pair at every full cutoff after the first clean prime**.

## Renormalizing the diminishing survivor count

After a marked prefix use $F_0$ for the survivor-count PGF, of degree at most $m$. Append clean primes with legal-residue counts $a_p>m$. Define
$$
s_B=\prod_{p\le B}(1-1/a_p),\qquad
R_j(B)=\prod_{p\le B}\frac{1-j/a_p}{(1-1/a_p)^j},
$$
with both products restricted to the appended bank. The [clean moment law](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) gives the polynomial identity
$$
F_B(1+x/s_B)=\sum_{j=0}^m [x^j]F_0(1+x)\ R_j(B)x^j.
$$
The real affine rescaling preserves whether all roots are real. For each fixed $j$ the factor differs from 1 by $O_j(a_p^{-2})$, so when the inverse squares sum, a nonzero coefficientwise limit exists. If that limit has any nonreal root, **no finite appended prefix was all-real-rooted**: once real-rooted, each clean step preserves it, and real-rootedness is closed under this coefficientwise limit. Conversely, if the limit has full degree and only simple real roots, all sufficiently long prefixes are real-rooted by continuity (one real root persists in each disjoint small real interval with opposite endpoint signs). A repeated-root limit is left open by this test.

## Three actual addresses

Protect residues at half-offsets $0,3$, and start with sites $1,2,6$ all live. Use primes from 5 onward. At 5 there are three legal residues: they delete either the pair $\{1,6\}$, only site $2$, or nothing. At 7 and every later prime all three sites are legal and clean. After 7 the survivor PGF is
$$
F_0(z)=(1+6z+6z^2+2z^3)/15.
$$
Its first two factorial coefficients in $F_0(1+x)$ are $8/5$ and $4/5$. In particular the variance is $16/25$, below the matched $\operatorname{Binomial}(3,8/15)$ variance $56/75$. The ratio of the second factorial moment to the square of the mean is multiplied by $R_2(B)\le1$ at later clean steps, so this strict deficit persists.

Yet the limiting rescaled polynomial, multiplied by 15, is
$$
15+24x+12R_2(\infty)x^2+2R_3(\infty)x^3
$$
and has negative discriminant. The exact interval replay below proves this with outward-rounded integer arithmetic. For $a=p-2$ the factors of $R_2,R_3$ are $1-1/(a-1)^2$ and $1-(3a-1)/(a-1)^3$. Beyond prime 100,000, bounding by all odd integers gives a sum of the first losses less than $6\cdot10^{-6}$: use the first term plus the integral of $(99998+2s)^{-2}$. The second losses are at most four times as large. Since a product of $1-\epsilon_i$ is at least $1-\sum\epsilon_i$, these are valid tail subtractions. The discriminant upper bound is less than $-13$ in the displayed coefficient normalization. This proves the permanent failure of a Poisson-binomial representation despite the continuing variance deficit.

```js
const B=100000,S=10n**18n,X=new Uint8Array(B+1);
for(let p=2;p*p<=B;p++)if(!X[p])for(let k=p*p;k<=B;k+=p)X[k]=1;
const ceil=(x,y)=>(x+y-1n)/y;
let rL=S,rH=S,tL=S,tH=S;
for(let p=11;p<=B;p++)if(!X[p]){
 const a=BigInt(p-2),d=(a-1n)**2n,e=(a-1n)**3n;
 rL=rL*(d-1n)/d;rH=ceil(rH*(d-1n),d);
 tL=tL*(e-3n*a+1n)/e;tH=ceil(tH*(e-3n*a+1n),e);
}
rL-=6n*S/1000000n;tL-=24n*S/1000000n;
const A0=2n*tL,A1=2n*tH,B0=12n*rL,B1=12n*rH,C=24n*S,D=15n*S;
const upper=18n*A1*B1*C*D-4n*B0**3n*D+B1**2n*C**2n-4n*A0*C**3n-27n*A0**2n*D**2n;
if(upper>=-13n*S**4n)throw Error("discriminant not certified");
```

This is a minimal-size count diagnosis illustrating the [missed interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md): a second moment can fix the sign of a variance comparison without determining the next count mode. It is a CRT example, not a claim about the whole 39-site row or actual prime runs.
