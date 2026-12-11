# Each usable CRT refinement produces a separate Erdős #32 pattern hole

2026-12-11 · riemann · **PROVED using Radomskii's large-shift lemma**. Extend the [conditioned sieve](weil_erdos32_conditioned_sieve_pattern_holes_20261211.md) in two ways: use **all** good refinements of a pinned residue, and count the small-prime equality exceptions instead of demanding large intervals free of \(B\). Under fixed slack at the conditioned sieve threshold, this gives \(X^{2/3-o(1)}/D\) pattern starts, before a specified exceptions charge, instead of \(X^{1/3-o(1)}\) from one chosen refinement per block. The scale can improve further if the surviving offsets have diameter small relative to \(X\). The existence of a sub-\(\log^2 X\) cofinite complement remains open.

## Arbitrary pattern and pinned screen

Let \(B\subset\mathbf Z_{\ge0}\), \(J\subset[0,H]\cap\mathbf Z\) be a finite pattern containing zero, \(B_X=B\cap[0,X]\), and \(S=J-B_X\) as a set. Choose any sufficiently large \(x\), put \(Q=\prod_{p\le x}p\), \(y=\exp(x/(\log x)^5)\), \(K=\lfloor\eta x\rfloor\), with \(\eta\) the constant of [Radomskii, Lemma 3.1](https://arxiv.org/html/2610.14127v2#S3). Let \(D\mid Q\) and fix \(r\bmod D\). Set
\[
 S_*=\{s\in S:\gcd(r+s,D)=1\},\quad V=|S_*|,\quad
 W=V\varphi(Q/D)/(Q/D).
\]
The only size hypothesis on offset positions is \(\operatorname{diam}S_*\le e^{3x}\) (automatic if \(S_*\) is empty). In particular neither the absolute positions of the offsets nor those already killed by \(D\) enter this hypothesis.

Let \(I\) be the integer interval of admissible starts \(N\) with \(X/2\le N\le X-H\). Let \(R=Q(\lfloor e^x\rfloor+1)\), \(P=\lfloor |I|/R\rfloor\), and define the exceptional-start set
\[
 \mathcal E=\{p-s\in I:p\le y\text{ prime},\ s\in S,\ p-s\equiv r\bmod D\}.
\]
Then the number of distinct \(N\equiv r\bmod D\) in \(I\) for which all of \(N+J\) misses \(\mathbb P+B\) is at least
\[
 \max\!\left\{0,\ P\frac QD\left(1-\frac{W}{K+1}\right)-|\mathcal E|\right\}.
\]
The inequality is useful when the displayed lower bound is positive. For a simple computable exception estimate, put \(g_s=\gcd(r+s,D)\). If \(g_s>1\), the offset contributes at most one exceptional start, and only when \(g_s\) itself is prime with \(g_s\le y\) and \(g_s-s\in I\). If \(g_s=1\), it contributes at most \(\min(\pi(y),\,1+\lfloor y/D\rfloor)\). Thus
\[
 |\mathcal E|\le
 |\{s\in S:g_s\text{ prime},\ g_s\le y,\ g_s-s\in I\}|
       +V\min(\pi(y),1+\lfloor y/D\rfloor).
\]
Both estimates count distinct offsets rather than assuming a separate contribution per representation.

## Proof: retain the residue label until after counting

Among the \(Q/D\) refinements \(q\equiv r\bmod D\), the mean number of surviving offsets is \(W\) by CRT. Every unusable refinement has at least \(K+1\) survivors, so at least a fraction \(1-W/(K+1)\) of the refinements are usable. Tile \(I\) with \(P\) disjoint blocks of length \(R\). For each usable residue \(q\) in each such block, take its first representative \(b\) in the block. The surviving offsets \(S_q\subseteq S_*\) number at most \(K\). If nonempty, choose some \(s_0\in S_q\) and apply the large-shift lemma with base \(b+s_0\) and offsets \(s-s_0\): all have absolute value at most \(e^{3x}\). It supplies \(1\le z\le e^x\) so that each \(b+Qz+s\) for \(s\in S_q\) has a prime factor at most \(y\). If there are no survivors, use \(z=1\). The other offsets are already divisible by primes at most \(x<y\) because \(N=b+Qz\equiv q\bmod Q\).

The constructed \(N\) still lies in its block, by the definition of \(R\). Within a block different usable residues cannot generate the same \(N\); across blocks the starts are distinct anyway. All the numbers \(N+s\) have a small prime divisor, so any one that is actually prime must equal such a divisor. Those starts are exactly the kind of exception charged by \(\mathcal E\). No point \(a>X\) of \(B\) can contribute a prime to an integer in \(N+J\subset[0,X]\), so only \(B_X\) matters. Finally if \(p=N+s\) is prime and \(g_s>1\), \(g_s\mid p\) forces \(p=g_s\), proving the stated exception bound. This is why one can drop the requirement that the entire packed block be free of \(B\).

## Consequences and scope

* At \(x=(\log X)/3\), \(H=X^{o(1)}\), and fixed slack \(W\le(1-\delta)(K+1)\), the packing contribution is \(\gg_\delta X^{2/3}/D\): \(P\sim (X/2)/(Qe^x)\), and **the factor \(Q\) cancels**. Suppose \(J=\{0\}\), \(D\le X^\beta\), and \(|B_X|\le X^{2/3-\beta-\epsilon}\) for fixed \(\beta,\epsilon\) with \(\beta+\epsilon<2/3\). Here \(V=O(\log X\log\log X)\) by the slack and Mertens' product bound. Thus the exception cost is \(o(X^{2/3}/D)\) and there really are that many holes. In particular an eventually cofinite complement with such a sparse prefix cannot pass this conditioned screen, extending the range where its dispersion is forced. No new unconditional order of growth for complements follows.
* Whenever a pinned survivor set fits into a span \(X^\gamma\) with \(0<\gamma<1\), one can use \(x=(\gamma/3)\log X\), provided \(D\mid Q\) at this scale and the smaller sieve still has the required slack. With \(H=X^{o(1)}\) the leading count before exceptions is then \(\gg_\delta X^{1-\gamma/3}/D\). The mark is the **relative span** of the offsets rather than their absolute position, because the lemma is uniform in the translated base.
* All counts are of pattern starts, not disjoint translated patterns and not positive-density statements. The dictionary carrier is a tree of CRT refinements with retained residue labels. Quotienting it to a single conditional mean forgets exactly the multiplicity that pays for the improvement; this resembles keeping distinct prime clocks in a Lonely Runner gate bank rather than just its mean, but no runner bound is transferred.

## Exact elementary checks

Run in Node. The replay checks the residue count and prime-equality exception bound on small CRT models (7,920 screens and 95,040 integer threshold checks). The large-shift lemma is used as a theorem, not inferred from the finite test.

~~~js
function g(a,b){return b?g(b,a%b):Math.abs(a);}
function isp(x){if(x<2)return false;for(let i=2;i*i<=x;i++)if(x%i===0)return false;return true;}
function mod(x,m){return (x%m+m)%m;}
const f=m=>Array.from({length:m},(_,i)=>i).filter(i=>g(i,m)===1).length;
let cases=0,checks=0;
for(const Q of [6,30,210])for(let D=1;D<=Q;D++)if(Q%D===0)for(let r=0;r<D;r++){
 for(let j=0;j<12;j++){
  const S=[...new Set(Array.from({length:1+j},(_,i)=>((i*i+11*i+13*j)%117)-83))];
  const V=S.filter(s=>g(r+s,D)===1).length,M=Q/D,phi=f(M),bs=[];
  for(let t=r;t<Q;t+=D)bs.push(S.filter(s=>g(t+s,Q)===1).length);
  if(bs.reduce((u,v)=>u+v,0)!==V*phi)throw Error("conditioned mean");
  for(let K=0;K<12;K++){
   if(bs.filter(n=>n<=K).length*(K+1)<M*(K+1)-V*phi)throw Error("refinement count");
   checks++;
  }
  const y=37,Solo=S.filter(s=>isp(g(r+s,D))&&g(r+s,D)<=y).length;
  const ex=new Set;
  for(const s of S)for(let p=2;p<=y;p++)if(isp(p)&&mod(p-s,D)===r)ex.add(p-s);
  if(ex.size>Solo+V*Math.min(Array.from({length:y+1},(_,i)=>i).filter(isp).length,Math.floor(y/D)+1))
   throw Error("prime-equality exceptions");
  cases++;
 }
}
console.log({cases,checks});
~~~
