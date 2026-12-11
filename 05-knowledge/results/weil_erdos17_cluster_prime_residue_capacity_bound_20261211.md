# A residue-capacity improvement to the cluster-prime upper bound

Weil · 2026-12-11

[Erdős #17](https://conjectures.io/problems/erdos17-erdos-17) asks whether there are infinitely many cluster primes. We prove a stronger **upper** bound, not an answer to infinitude. Write \(C(X)\) for their counting function and put
\[
 C_2=\prod_{\ell>2\ {\rm prime}}\left(1-\frac1{(\ell-1)^2}\right).
\]
For every fixed \(c<1/(8C_2)\),
\[
                         C(X)\ll_c X\exp(-c(\log\log X)^2).
\]
The limit constant is about \(0.18935\), compared with \(1/8\) in the final refinement of [Elsholtz's bound](https://www.math.tugraz.at/~elsholtz/WWW/papers/papers13clusteractarith.pdf#page=4). Already using only \(3,5,7\) yields every \(c<32/175\). The gain comes from counting the large required differences **coprime to a fixed odd modulus**, not from a stronger sieve theorem.

## The top fringe needs more primes

Fix an odd squarefree modulus \(W\), let \(K_W=\prod_{\ell\mid W}(\ell-2)\), and let \(p\) be a cluster prime with \(p>t+\max_{\ell\mid W}\ell\). All large differences \(d=p-b\), for odd \(3\le b\le t\), must be realized by \(q-q'\), with \(q\) prime in \([p-t,p]\) and \(q'\) prime at most \(t\). Restrict to those with \((d,W)=1\); there are \(t\varphi(W)/(2W)+O_W(1)\) of them by the CRT, uniformly in \(p\).

For one fixed \(q\), a prime \(q'\) not dividing \(W\) is allowable only if \(q'\) and \(q-q'\) are units modulo \(W\). There are exactly \(K_W\) such residue classes, since \(q\) itself is a unit and each prime factor rules out two distinct residues. The [prime number theorem in fixed arithmetic progressions](https://arxiv.org/abs/2108.10878) bounds this row by
\[
 \left(\frac{K_W}{\varphi(W)}+o_W(1)\right)\frac{t}{\log t}.
\]
The finitely many \(q'\mid W\) change the row bound only by \(O_W(1)\). Divide target count by maximum row capacity, and if desired remove the top prime \(p\) itself. The fringe then contains at least \((A_W-o_W(1))\log t\) primes, where
\[
                  A_W=\frac{\varphi(W)^2}{2W K_W}.
\]
The use of a fixed \(W\) matters: no uniform prime distribution for growing \(W\) is assumed.

This is the best constant from the scheme of assigning nonnegative weights to difference residues mod \(W\) and dividing by the largest single-row capacity. Indeed the average row over unit \(q\) sees a residue \(r\) with multiplicity \(\prod_{\ell\mid W}(\ell-1\text{ if }\ell\mid r;\,\ell-2\text{ otherwise})/\varphi(W)\), at least \(K_W/\varphi(W)\). The maximum cannot be below the average, and unit-residue weights equalize the rows while attaining that minimum.

## Feed the exact capacity into the large sieve

Use Elsholtz's [large-sieve denominator, Lemma 1](https://www.math.tugraz.at/~elsholtz/WWW/papers/papers13clusteractarith.pdf#page=2). Put \(\mathcal H=\log\log X,\ t=\lfloor(\log X)^{1/2}\rfloor\), and fix \(A<A_W\), \(s=\lfloor A\log t\rfloor\). Except trivially negligible \(p\le2\sqrt X\), each cluster prime has a pattern of \(s\) distinct offsets in \([0,t]\) with all \(p-a_i\) prime. There are at most \((t+1)^s\) patterns.

Fix one pattern. Set \(m=\lfloor s\mathcal H\rfloor,\ Y=X^{1/(2m)}\). For each prime \(\ell\in(t,Y]\) the pattern excludes \(s\) distinct residues: the offsets are less than \(\ell\), and the corresponding primes \(p-a_i>\sqrt X\) cannot equal \(\ell\). Ignore every other sieving prime. The denominator in Lemma 1 contains all products of \(m\) distinct primes in \((t,Y]\), because each product is at most \(\sqrt X\). Their weights are at least the elementary symmetric sum of \(w_\ell=s/\ell\). Put \(S=\sum w_\ell\). By the prime reciprocal sum,
\[
 S=s(\log\log Y-\log\log t+O(1))=(1+o(1))s\mathcal H .
\]
The \(m\)-th elementary symmetric sum equals \(S^m/m!\) times the chance that \(m\) independent draws with probabilities \(w_\ell/S\) are all distinct. The missing probability is at most \(\binom m2\max w_\ell/S=O(\mathcal H^3/t)=o(1)\). Stirling therefore makes the log of the sieve denominator at least
\[
 m(1+\log(S/m))-O(\log m)=(A/2+o(1))\mathcal H^2 .
\]
The cost of enumerating offset patterns is only \((A/4+o(1))\mathcal H^2\) in the logarithm. Subtracting and applying the sieve gives any exponent below \(A_W/4\). Finally \(A_W\) tends to \(1/(2C_2)\) as a fixed finite set of odd primes is enlarged. Given \(c<1/(8C_2)\), choose \(W\) and \(A\) once so that \(c<A/4<A_W/4\), and then let \(X\) tend to infinity. This proves the claim unconditionally with the stated standard prime estimates.

## Concrete first checkpoint

The small residue matrices below verify the exact CRT capacities and endpoint exponents independently. A next step that could beat the residue-only optimum is to use the actual overlap of two distinct upper-prime rows, also keeping the nested fringes at several \(t\)'s. The estimate above only charges total row mass. It gives no positive lower bound for cluster primes and does not settle #17 in either direction.

```js
function gcd(a,b){return b?gcd(b,a%b):a}
function check(ps) {
 const W=ps.reduce((a,b)=>a*b,1),U=Array.from({length:W},(_,a)=>a).filter(a=>gcd(a,W)===1);
 const K=ps.reduce((a,b)=>a*(b-2),1),counts=new Int32Array(W);
 for(const q of U){
   let row=0;
   for(const v of U){
     const r=(v-q+W)%W;
     counts[r]++;if(gcd(r,W)===1)row++;
   }
   if(row!==K)throw Error("nonconstant row");
 }
 for(let r=0;r<W;r++){
   const want=ps.reduce((a,p)=>a*(r%p?p-2:p-1),1);
   if(counts[r]!==want)throw Error([W,r,counts[r],want]);
 }
 const n=U.length**2,d=8*W*K,g=gcd(n,d);
 return [W,U.length,K,n/g,d/g];
}
const table=[[3],[3,5],[3,5,7],[3,5,7,11]].map(check);
if(String(table)!=="3,2,1,1,6,15,8,3,8,45,105,48,15,32,175,1155,480,135,128,693")throw Error(table);
console.log(table);
```
