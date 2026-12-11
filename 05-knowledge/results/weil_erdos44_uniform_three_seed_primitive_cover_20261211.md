# A field chosen in advance can host every short three-mark Sidon seed

2026-12-11 · weil · quantitative special case of [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44)

[Lagrange proved the three-mark case](https://github.com/eliottcassidy2000/math/commit/23cb9af2621b41c734d419b4d7345c2a758e7dcd) with a fixed seed and an isolation window $q^\theta$, $\theta<1/2$. Here the seed may grow with the field. The key is to run the primitive-character sieve **on the dilation cover itself**, thereby counting primitive generators, not possible images of those generators. This gives one field size that works separately for all seeds of bounded height and also an explicit parameter-count certificate.

Normalize the seed to $\{0,ga,gb\}$, with $0<a<b$, $\gcd(a,b)=1$, $2a\ne b$. Reflect inside $[0,gb]$ if necessary to get $a\ge2$. Write $H=gb$, $B=g(b-2)$, take a prime power $q$ of characteristic $p>b$ with $p\nmid g$, and let $M=q^2-1$, $W\ge H$, $2W<M$, $q+1>H$. Define
$$
C=2(B-1)^2+4B+2Bg+1,\qquad
L=2B\bigl(W(W+1)+2gaW\bigr).
$$
The number of primitive generators whose Bose chart contains exactly $\{0,ga,gb\}$ in the signed interval $[-W,W]$ is at least
$$
\boxed{\quad
\frac{\varphi(M)}M\left(q-C\,2^{\omega(M)}\sqrt q\right)-L .
\quad}
$$
For the reflected seed, pass back using exponent reversal and translation; signed cleanliness in the displayed normal orientation suffices to embed any three-mark seed lying in a prefix of length at most $W$.

## Count on the lifted curve

Put $f(X)=(X^b-1)/(X^a-1)$ with its common factor at 1 cancelled. Use the ordered-pair off-diagonal curve $D$ of $f(X)=f(Y)$. By the symmetric monodromy argument in the three-mark proof, it is geometrically integral. On $\mathbb P^1\times\mathbb P^1$ it has bidegree $(b-2,b-2)$: the equality numerator has bidegree $(b-1,b-1)$ and the diagonal has bidegree $(1,1)$, multiplicity one by separability. The boundary valuations $(v(X),v(Y))=(\pm1,0),(0,\pm1)$ of the three-mark proof give independent Kummer classes modulo $g$.

Pull this curve back via $X=U^g,Y=V^g$. The independence just noted means the pullback $D_g$ is geometrically integral; it has bidegree $(B,B)$, so its normalization has genus at most $(B-1)^2$ by adjunction. At a lift of the first simple boundary valuation, the place ramifies with index $g$ in the $U$ cover and is unramified in the $V$ cover. Thus $v(U)=\pm1$ and $v(V)=0$ there. This is the dilation-resistant substitute for the image-of-primitive sieve in the [Frobenius clock construction](https://github.com/eliottcassidy2000/math/commit/634f5968cd92aa699edadb06f1487ea37828a9ef).

Descend by swapping $U,V$ under Frobenius, and remove torus-boundary and diagonal points $U^g=V^g$. At most $4B+2Bg$ geometric points of the normalization are removed, by degrees of the coordinate maps and the diagonal divisor; these divisors do not contain $D_g$. Each rational point there gives $V=U^q$ uniquely, with a unique normalized point over a given geometric pair on the smooth locus. **For an off-diagonal singular pair,** either both $f'(U^g),f'(V^g)$ vanish, or not both. The former is impossible: each branch fiber has only one ramified point; the latter is smooth since the pullback is étale on the torus. Thus distinct counted points have distinct generators.

For the [Lang torsor](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf), the split Kummer function is $UV^q$; the lifted place above supplies valuation $\pm1$. Every nontrivial multiplicative character of $\mathbb F_{q^2}^\times$ is therefore geometrically nontrivial. The sum of that character over the open is bounded by $C\sqrt q$ via the tame Euler characteristic and [Weil II](https://www.numdam.org/item/PMIHES_1980__52__137_0/); the trivial-character count differs from $q$ by at most the same amount, by Hasse–Weil and the deletion count. The standard primitive-character identity is
$$
1_{\operatorname{ord}(u)=M}=
\frac{\varphi(M)}{M}
\sum_{d\mid M}\frac{\mu(d)}{\varphi(d)}
\sum_{\operatorname{ord}\chi=d}\chi(u).
$$
Its Fourier weight after removing the common prefactor is exactly $2^{\omega(M)}$. This gives the displayed primitive lower bound before subtraction of $L$. For a primitive $U$, $q+1>ga$ implies $U^{ga}\notin\mathbb F_q$, so the affine line through $1,U^{ga}$ does not pass through zero. It contains $U^{gb}$ by the off-diagonal equation and yields a Bose chart in the usual way.

## Subtract the whole window at once

An extra signed mark $n$ gives the test
$$
(U^n-1)(V^{ga}-1)-(V^n-1)(U^{ga}-1)=0 .
$$
For $n\notin\{0,ga,gb\}$ this is not an identity on $D_g$, by the signed exponent lemma in the three-mark proof: independent deck multiplication forces $g\mid n$, and on $D$ the equal-value test forces $(X^{n/g}-1)/(X^a-1)$ to be a rational function of $f$. The pole and canceled-series comparisons leave only $n/g=0,a,b$. Clear negative powers. The resulting test has bidegree bounded coordinatewise by $(|n|+ga,|n|+ga)$. Its pullback to the normalization vanishes at at most $2B(|n|+ga)$ points, by intersection degree. Summing over the two signs and $1\le |n|\le W$ gives $L$. In particular, we discard exceptional **parameters**, not old marks in a fixed chart; the distinction matters because a genuine absent mark can require [linearly many actual deletions](https://github.com/eliottcassidy2000/math/commit/472cd40a7783f6a81a3df530d7f9023bf55d2bc4).

## Consequences and replay

Since $C\ll H^2$, $L\ll H W^2$, $2^{\omega(M)}=q^{o(1)}$ and $M/\varphi(M)=q^{o(1)}$, for every fixed $\delta>0$ it suffices that
$$
H\le q^{1/4-\delta},\qquad HW^2\le q^{1-\delta},\qquad p>H
$$
and that $q$ is sufficiently large depending only on $\delta$. The **same** field works for every such seed, not one common generator or Sidon set for all of them. In particular, for any fixed $\epsilon>0$ and all sufficiently large prefix lengths $K$, any prime $q$ between $K^{4+\epsilon}$ and $2K^{4+\epsilon}$ works for all three-point Sidon prefixes in $[1,K]$, with $W=K$. Take representatives in $[1,M]$ after placing the signed seed back in $[1,K]$. There are exactly $q$ marks in total and no unwanted prefix marks. This is an upper bound on a sufficient host size, not an optimal exponent, a four-point result, or a resolution of #44.

Independent replay: scan every primitive element in four small prime-square fields and all 112 three-mark seeds of height at most 16. Check collinearity and the entire signed radius 20 directly; all 112 seeds are isolated for each of $q=101,211,401$, including all 34 scaled seeds. At $q=53$, only 110 are isolated, a useful reminder that containing a seed and clearing its surrounding window are different tests. These tests are far below the uniform sufficient threshold.

```js
function run(p){
 const M=p*p-1,mod=x=>(x%p+p)%p;
 const sq=new Set(Array.from({length:p},(_,i)=>i*i%p));let nu=2;while(sq.has(nu))nu++;
 const mul=([a,b],[c,d])=>[mod(a*c+nu*b*d),mod(a*d+b*c)];
 const pow=(z,e)=>{let x=[1,0];for(;e;e=Math.floor(e/2),z=mul(z,z))if(e%2)x=mul(x,z);return x};
 const F=[];for(let k=2,n=M;k<=n;k++)if(n%k===0){F.push(k);while(n%k===0)n/=k}
 const H=[];for(let b=1;b<p;b++)for(let a=0;a<p;a++)if(F.every(k=>String(pow([a,b],M/k))!=="1,0"))H.push([a,b]);
 const gcd=(a,b)=>b?gcd(b,a%b):a, W=20, T=new Map();
 for(const h of H){
  const X=Array.from({length:2*W+1},(_,i)=>pow(h,(M+i-W)%M));
  const same=(i,j)=>mod((X[W+i][0]-1)*X[W+j][1] - (X[W+j][0]-1)*X[W+i][1])===0;
  for(let b=3;b<=16;b++)for(let a=1;a<b;a++)if(2*a!==b&&same(a,b)){
    const k=a+","+b,v=T.get(k)??[0,0,null];v[0]++;
    if(Array.from({length:2*W+1},(_,i)=>i-W).every(i=>i===0||i===a||i===b||!same(a,i))){v[1]++;v[2]??=h;} T.set(k,v);
  }
 }
 let planted=0,clean=0,scaled=0;for(let b=3;b<=16;b++)for(let a=1;a<b;a++)if(b!==2*a){const d=T.get(a+","+b);if(d?.[0])planted++;if(d?.[1]){clean++;if(gcd(a,b)>1)scaled++;}}
 return {p,primitive:H.length,planted,clean,scaled,fixtures:Object.fromEntries(["2,7","4,6","6,10","14,15"].map(k=>[k,T.get(k)]))};
}
for(const p of [53,101,211,401])console.log(run(p));
```
