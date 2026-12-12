# Infinite all-prime generators at the quadratic moving-mark threshold

The finite norm-three certificates for flip products $M=17$ and $M=305$ extend to infinitely many distinct squarefree fields, with the **same fixed flip product**. More generally let $M>1$ be odd and squarefree, let $u$ be a fixed even integer with $M^2\mid u^2+1$, and write
\[
 K_0=(u^2+1)/M^2.
\]
There are infinitely many positive **prime** numerators $a$ such that $c=2Ma-u>0$, $D=c^2+1$ is squarefree, and the slope obtained from $c$ by flipping precisely the primes of $M$ admits one section that generates the marked Frobenius quotient at **every prime**. Its first coordinate tends to $1/(2M)$ and its squared trace norm is exactly
\[
 \frac{1+K_0}{2}.
\]
For $(M,u)=(17,38),(305,682)$ this equals 3. This fixes $M$ and varies the field; it needs no assertion about infinitely many squarefree Pell coefficients. It is a result in the quadratic comparison model, not an absolute shtuka.

This upgrades [the finite two-flip example](https://app.slack.com/archives/C0CR5PHT4LR/p1797042839148879) and [the order-17 finite example](https://app.slack.com/archives/C0CR5PHT4LR/p1797042889382109); the fixed-coordinate norm formula is the same as in [the threshold proof](./kaczynski_quadratic_mark_motion_threshold_hensel_cost_20261212.md).

## Use an inert prime for the only possible defect

The integer $K_0$ is odd, positive and nonsquare: otherwise $u^2+1$ is a square, impossible for $M>1$. Choose $a$ prime, away from $2MK_0$, inert in $\mathbb Q(\sqrt{K_0})$. Then $D\equiv u^2+1=K_0M^2\bmod a$, so $a$ is itself inert in the new field $\mathbb Q(\sqrt D)$ once $D$ is squarefree. Also every $p\mid M$ divides $D$ exactly once, because
\[
 D/M=4Ma^2-4au+K_0M\equiv-4au\pmod p.
\]
Define $j$ by $j\equiv-2c(D/M)^{-1}\bmod M$ and take $c'=c+jD/M$ modulo $D$. This flips precisely $M$. Put $t=\sqrt D$ and $x=(uc-1)/M$. Then $x$ is an odd integer and
\[
 2aj\equiv-1\bmod M,\qquad
 x=2ac-D/M\equiv 2ac'\pmod D.
\]
Thus $(a/t,(x+t)/(2t))$ is an integral marked section of the $c'$ comparison. Its trace norm is
\[
 \frac{2a^2}{D}+\frac{x^2+D}{2D}
 =\frac12+\frac{(c+u)^2+(uc-1)^2}{2M^2D}
 =\frac{1+K_0}{2}.
\]
For sufficiently large $a$ it is also the least norm in its fixed-first-coordinate fiber: the odd residue representative $x$ is $O(c)$ while every even representative differs from it by an odd multiple of $D$. The existing fiber formula then gives the claim. The first coordinate tends to $1/(2M)$.

Apply [Gauss's all-prime criterion in this frame](https://github.com/eliottcassidy2000/math/blob/38279f6e261a16b94884488b7398aa538368c53e/05-knowledge/results/gauss_quadratic_frobenius_global_marked_height_genus_20261212.md#the-2-versus-7-gap-survives-a-generator-test-at-every-prime). At ramified primes $a$ is a unit because $\gcd(a,D)=1$. At split primes the first sheet is read and its only possible exceptional prime is $a$, which is inert instead. At inert primes the second sheet is read and its trace is $1$, so it cannot lie in the prime times the integral lattice. This includes the dyadic prime if it is inert.

## Squarefree values along the chosen prime progression

Choose a reduced residue class for $a$ forcing inertness in $\mathbb Q(\sqrt{K_0})$, using the nontrivial quadratic character of its fundamental discriminant. At primes $p$ dividing that conductor but not $2M$, refine to a reduced class modulo $p^2$ avoiding $D\equiv0\bmod p^2$: any root of $(2Ma-u)^2+1$ modulo an odd such $p$ is simple, so at most one of the $p$ lifts is bad. The conductor is odd and squarefree because the squarefree part of $K_0$ is $1\bmod4$. The primes of $M$ and 2 have already been handled for all reduced choices. This produces a fixed progression with no forced square factor.

Here is the elementary quadratic tail argument, to make explicit why working at **prime** inputs is unconditional. For a fixed cutoff $Z$ exclude squares of primes $p\le Z$ by the prime number theorem in fixed progressions. The resulting finite local factors have a positive limit: outside the fixed modulus the excluded proportion is at most $2/(p(p-1))$. For $Z<p\le(\log X)^3$, Brun–Titchmarsh in the classes modulo the fixed progression modulus times $p^2$ bounds the number of excluded prime inputs $a\le X$ by
\[
 O_{M,u}\!\left(\frac{X}{\log X}\sum_{p>Z}p^{-2}\right).
\]
For $(\log X)^3<p\le X^{2/3}$, count all integer inputs using the at most two roots modulo $p^2$, for $O_{M,u}(X/\log^3 X+X^{2/3})$. If $p>X^{2/3}$ then $c^2+1=bp^2$ with $b\ll_{M,u}X^{2/3}$. Square $b$ gives no positive solution. For nonsquare $b$, $c+p\sqrt b$ is a positive norm-minus-one unit in $\mathbb Z[\sqrt b]$ whose size is $O_{M,u}(X)$. The real quadratic units are cyclic up to sign, with fundamental unit uniformly bounded away from 1. Thus each $b$ contributes $O_{M,u}(\log X)$ possibilities, and the final tail is $O_{M,u}(X^{2/3}\log X)$. These estimates prove the positive-density assertion relative to all primes as $Z\to\infty$. Compare the discussion of squarefree polynomial values at prime inputs in [Pasten](https://people.math.harvard.edu/~hpasten/preprints/SqfPrimIJNT.pdf); no ABC hypothesis is used here.

For both norm-three examples $K_0=5$, so take the two classes $a\equiv2,3\bmod5$. In the $M=17$ case, these classes also force $5\nmid D$; in the $M=305$ case, $v_5(D)=1$. All other primes not dividing $2M$ with two roots contribute the usual $1-2/(p(p-1))$. Thus in each example the number of prime numerators up to $X$ is asymptotic to $\operatorname{Li}(X)$ times
\[
 \frac12\prod_{\substack{p\equiv1\bmod4\\p\nmid 5M}}
           \left(1-\frac{2}{p(p-1)}\right).
\]

## Replay for the two norm-three families

```js
function sf(n){
 const F=[];
 for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;if(n%p===0)return null;F.push(p);}
 if(n>1)F.push(n);
 return F;
}
function pow(a,e,p){let v=1;for(;e;e>>=1,a=a*a%p)if(e&1)v=v*a%p;return v}
const mod=(a,m)=>(a%m+m)%m;
for(const [M,u,first] of [[17,38,4097],[305,682,1317905]]){
 let count=0;
 for(let a=3;a<=1000;a+=2){
  if(![2,3].includes(a%5)||sf(a)?.length!==1)continue;
  const c=2*M*a-u,D=c*c+1,F=sf(D);
  if(!F)continue;
  if(!count&&D!==first)throw Error("first");
  count++;
  if(D%M||D%a===0||pow(D%a,(a-1)/2,a)!==a-1)throw Error("inert");
  let j=0;while(j<M&&mod(j*(D/M)+2*c,M))j++;
  if(j===M)throw Error("slope");
  const c1=mod(c+j*(D/M),D),x=(u*c-1)/M;
  if(x%2!==1||mod(2*a*c1-x,D)||4*a*a+x*x+D!==6*D)throw Error("mark");
 }
 if(count!==85)throw Error("count "+[M,count]);
}
```
