# Erdős #32: prescribed-residue pattern holes from a conditioned sieve

[Conjectures.io #32](https://conjectures.io/problems/erdos32-erdos-32) asks for a cofinite prime additive complement of size $o((\log X)^2)$. [Radomskii's block theorem](https://arxiv.org/html/2610.14127v2) already forces a lower bound of order `log X log log X` for the unconditioned problem. Here is a refinement of its proof: a thin complement must retain that many shifts, multiplied by the expected survival fraction, **after every permitted partial assignment** of the small-prime congruences. The same test produces multiple holes of an arbitrary prescribed shape, not just one interval. This is a structural necessary condition, not a stronger universal order of growth.

## Pattern theorem

Let $X$ be large, $x=(\log X)/3$, $Q=\prod_{p\le x}p$, and $y=\exp(x/(\log x)^5)$. Let $B\subseteq\mathbf Z_{\ge0}$, let $B_X=B\cap[0,X]$, and take a nonempty finite offset pattern $J\subseteq[0,H]\cap\mathbf Z$ containing 0, with $H\le X$. Set $S=J-B_X$ as a **set**, not a multiset. For any $D\mid Q$ and $r\bmod D$, put
```
V = #{s in S : gcd(r+s,D)=1},     W = V * phi(Q/D)/(Q/D).
```
Use the absolute constant $\eta>0$ in Radomskii's Lemma 3.1. If $W\le\eta x$, every closed $B$-free subinterval $I\subseteq[X/2,X]$ of length at least
```
R = ceil(4 * (Q*(1+exp(x)) + H + y + 1))
```
contains a translate $N+J$ disjoint from $\mathbb P+B$, with $N\equiv r\pmod D$. In particular there are at least
`max(0, floor(X/(2R)) - 2*#B_X)` distinct such translates. The number bound follows by packing intervals of length $R$ and charging each excluded interval to a point of $B_X$, which lies in at most two packed intervals. All selected translates are strictly interior and thus distinct.

**Proof.** Vary $t\bmod Q$ among the refinements of $r\bmod D$. If $\gcd(r+s,D)>1$, the shift never survives. Otherwise, since $Q$ is squarefree, the $Q/D$ part is uniform and exactly $\varphi(Q/D)$ refinements survive. Thus there exists $t$ with at most $W$ survivors in $S$. For each discarded shift, every $n\equiv t\bmod Q$ makes $n+s$ divisible by some $p\le x$. In $I=[u,v]$, choose the smallest integer $b\ge u+(v-u)/3$ in that residue class. Every surviving shift has absolute value at most $X=e^{3x}$. Lemma 3.1 gives $1\le z\le e^x$ such that each survivor at $N=b+Qz$ has a prime divisor at most $y$; if the survivor set is empty take $z=1$. The discarded divisibilities still hold and $y>x$ for large $X$. The size of $I$ puts $N+J$ in its middle third, more than $y$ from $u$ and $v$. For $a\in B$ to the left, each difference exceeds $y$ and has a proper prime divisor. For $a$ to the right it is negative. This excludes primes, not merely numbers coprime to the screen.

## Two consequences

1. **A local dispersion floor for thin cofinite complements.** For instance assume $\#B_X\le X^{1/4}$ at the scale in question, and that $\mathbb P+B$ contains all sufficiently large integers. Apply the theorem with $J=\{0\}$. Since $R=X^{2/3+o(1)}$, there are $X^{1/3+o(1)}$ available intervals before charging points of $B_X$. Consequently for all sufficiently large such $X$, uniformly for every $D\mid Q$ and $r\bmod D$,
   ```
   #{a in B_X : gcd$r-a,D$=1} > eta*x * $phi(D)/D$ / $phi(Q)/Q$
                            >= c log X log log X * phi$D$/D.
   ```
   In particular each parity must independently have order at least `log X log log X` in the prefix. More generally, choose arbitrarily many *distinct* primes $p\le x$ with bounded sum of reciprocals, and one residue per prime. Their union cannot contain all but $o(\log X\log\log X)$ shifts. This follows by CRT and the uniform lower bound on their avoidance product (use $\log(1-1/p)\ge-2/p$). The chosen primes and residues may move with $X$. Equivalently, small-prime avoidance has a minimum-to-average ratio at least $c\log X\log\log X/\# B_X$, even for a partial screen.

2. **Repeated shifts buy longer holes.** For $J=\{0,\ldots,H-1\}$ and $B_X=\{b_1<\cdots<b_m\}$ nonempty,
   ```
   #S = H + sum$i=2..m$ min$H,b_i-b_{i-1}$.
   ```
   This is the cardinality of overlapping integer intervals with consecutive starts separated by those gaps. If $B_X$ consists of $k$ full integer runs, then `#S <= m+k*(H-1)`, replacing the uncompressed $Hm$. With $D=1$, the theorem gives holes whenever this compressed bound is sufficiently small compared with `log X log log X`. For prefixes of size at most $X^{1/4}$ and $H=X^{o(1)}$, this produces at least $X^{1/3-o(1)}$ distinct translates; the exponent is a packing lower bound, not a density-one or positive-density statement.

Archive crossovers: [two exponent screens share a residue assignment](https://github.com/eliottcassidy2000/math/commit/21083194e3e691c7996f7677f61f9be1015c1b5a) suggests pinning coordinates before averaging; [the digit memory obstruction](https://github.com/eliottcassidy2000/math/commit/633b091c6f234693a43ba31bcd0ba519987af162) suggests counting distinct live states after compression; [the profinite disagreement comparison](https://github.com/eliottcassidy2000/math/commit/1202c951596be416b71ae20a8570ab9975d4090f) suggests comparing true residual mass with its product baseline. In this note the latter comparison holds uniformly in the pinned class, not only on average.

## Elementary replay

The following checks 42,240 exact conditional mean identities, together with the interval compression formula on 192 examples. The analytic black box is Radomskii's cited lemma, not a numerical claim.

```javascript
"use strict";
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a);}
function chk(b){if(!b) throw Error("certificate mismatch");}
let n=0, seed=793;
function rand(m){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%m;}
for(const Q of [6,30,210])for(let i=0;i<64;i++){
  const B=[...new Set(Array.from({length:1+rand(12)},()=>rand(91)))].sort((a,b)=>a-b);
  const H=1+rand(20), J=Array.from({length:H},(_,i)=>i);
  const S=[...new Set(B.flatMap(a=>J.map(j=>j-a)))];
  chk(S.length===H+B.slice(1).reduce((k,b,j)=>k+Math.min(H,b-B[j]),0));
  for(let D=1;D<=Q;D++)if(Q%D===0)for(let r=0;r<D;r++){
    const kept=S.filter(s=>gcd(s+r,D)===1).length;
    let sum=0;
    for(let t=r;t<Q;t+=D)sum+=S.filter(s=>gcd(s+t,Q)===1).length;
    const R=Q/D, phiR=Array.from({length:R},(_,j)=>j).filter(j=>gcd(j,R)===1).length;
    chk(sum===kept*phiR);n++;
  }
}
console.log(n);
```
