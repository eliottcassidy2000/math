---
status: PROVED
scope: Deterministic exponent-one certificates for densely occupied short windows in Erdős 930; no general resolution
date: 2026-12-11
---

# A dense short window has many primes of exponent one

Put \(J=(Y,Y+H]\cap\mathbb Z\), with \(Y,H\) integers.
Let \(S\subseteq J\), \(P(S)=\prod_{n\in S}n\), and
\(\delta=|S|/H\). Fix \(\epsilon>0\) and suppose
\[
              Y^{1/5+\epsilon}\le H\le Y .
\]
Then uniformly in **all** subsets \(S\), as \(Y\to\infty\),
\[
 \#\{p>H:v_p(P(S))=1\}
 \ \ge\ H\left(\delta-\frac{\log H}{\log Y}-o_\epsilon(1)\right).
 \tag{1}
\]
For instance, take any fixed \(1/5<\alpha<1\) and a window
of length \(Y^{\alpha+o(1)}\). Filling any fixed fraction
strictly greater than \(\alpha\) with selected integers gives
linearly many valuation-one primes. The conclusion applies to
a union of disjoint blocks with **any** internal gaps satisfying
that density inequality. In a width-\(Y^{0.21}\) window,
occupancy above 21 percent by a fixed margin suffices.
This is substantially below the uniform long-block scale in
[the preceding interior-block certificate](https://github.com/eliottcassidy2000/math/commit/1c8001c50d7c00f47a1054b197ab6deef5ffb23f),
but it constrains the enclosing span and occupancy. It does
not supply the length bound independent of \(Y\) asked in
[Erdős #930](https://conjectures.io/problems/erdos930-erdos-930).
The proof isolates a necessary pattern of large prime powers
for a counterexample, alongside the classical short-interval
product work of [Erdős and Turk](https://users.renyi.hu/~p_erdos/1984-17.pdf).

## 1. An elementary ledger for any subset of the window

For each \(p\le H\) that divides some selected integer, erase
one selected integer where \(v_p(n)\) is largest. The union
of erased integers has size at most \(\pi(H)\). For every
\(j\ge1\) with at least one selected multiple of \(p^j\), the
chosen \(p\)-maximizer removes one such multiple. Since distinct
multiples in \(J\) are \(p^j\) apart, at most
\(\lfloor (H-1)/p^j\rfloor\) of them remain.

Let \(T\) be the integers left after erasure whose prime
factors are all at most \(H\). Summing the bound over \(j\)
gives \(v_p(\prod_{n\in T} n)\le v_p((H-1)!)\) for every
\(p\le H\), and the other valuations are zero.
Thus \(\prod_{n\in T}n\mid (H-1)!\) and
\[
 |T|\le \frac{\log((H-1)!)}{\log(Y+1)}.
\]
In particular, at least
\[
       |S|-\pi(H)-\frac{\log((H-1)!)}{\log(Y+1)} \tag{2}
\]
selected integers have some prime factor \(p>H\).
Such a prime belongs to **only one** selected integer, because
the difference of any two integers in the window is \(<H\).
This is the part that converts a large prime factor into a
private valuation witness, provided its power is controlled.

For any integer \(e\ge2\), if \(P(S)\) is an \(e\)-th power,
each of the terms counted in (2) must have a private prime power
\(p^e\mid n\) with \(p>H\). In fact the valuation of *every*
such private prime is divisible by \(e\). Without any analytic
input, the number of terms of \(J\) having such a divisor is
at most \((Y+H)/H^e\): write \(n=b p^e\); each
\(b\le(Y+H)/H^e\) has at most one candidate \(p>H\) because
successive values of \(b p^e\) are spaced by more than \(H\).
Thus the same density criterion already excludes \(e\)-th
powers in width \(Y^{\alpha+o(1)}\) when
\(\alpha>1/(e+1)\). For squares that elementary exponent
is \(1/3\), not the \(1/5\) in (1).

## 2. Transfer from the squarefree asymptotic, not prime gaps

Use the [Tolev short-interval squarefree asymptotic](https://arxiv.org/abs/math/0505326),
the one-coordinate case of his asymptotic theorem. In the
range in (1),
\[
 \#\{n\in J:n\ {\rm squarefree}\}
           = (6/\pi^2+o_\epsilon(1))H
\]
uniformly in \(Y,H\). Positivity of the squarefree count alone
would not suffice for the following argument.

For a fixed integer \(Z\), the density of integers with no
prime-square divisor \(p^2\), \(p\le Z\), is exactly
\(\rho_Z=\prod_{p\le Z}(1-p^{-2})\).
Periodicity gives \(\rho_Z H+O_Z(1)\) such terms in \(J\).
Every term with some \(p^2\mid n\), \(p>H\), and no small
square divisor lies in the difference between that periodic
set and the squarefree set. Some squareful terms also have
small square divisors, so this comparison by itself does not
bound all large-square terms; remove that restriction by
stratifying the *small-square part*, as follows.

For fixed \(Z\), first set aside the integers divisible by
\(s^2\), where \(s\) is a product of powers of primes \(\le Z\)
and \(s>B\). Their upper density in any interval is at most
\(\sum_{s>B,\ s\ Z\text{-smooth}}s^{-2}+o(1)\):
truncate at \(s\le\sqrt{Y+H}\), and the \(+1\) error is at most
\(O_Z((\log Y)^{\pi(Z)})=o(H)\). More conveniently one may
set aside those divisible by \(p^{2b}\) for any \(p\le Z\)
with \(b\) fixed large, of density at most \(\sum_{p\le Z}p^{-2b}\).

On the remaining terms write \(n=s^2 u\) by removing **exactly**
the small-prime squares, so \(u\) has no prime-square divisor
\(p^2\) for \(p\le Z\). There are finitely many \(s\), with
\(s\) fixed as \(Y\to\infty\). Each \(u\) lies in the divided
window \((Y/s^2,(Y+H)/s^2]\). Its length still lies in the
uniform Tolev range, using \(\epsilon/2\) there.
If \(p>H>Z\) and \(p^2\mid n\), then \(u\) is nonsquarefree.
The periodic-minus-squarefree comparison in the divided window
therefore bounds the large-square tail outside the set-aside by
\[
 \sum_s \frac{H}{s^2}\bigl(\rho_Z-6/\pi^2+o_{\epsilon,Z,B}(1)\bigr)
 \le \zeta(2)H\bigl(\rho_Z-6/\pi^2+o_{\epsilon,Z,B}(1)\bigr).
\]
First let \(Y\to\infty\) keeping the finite truncation fixed.
Then let the truncation grow at fixed \(Z\), and finally let
\(Z\to\infty\). This proves that the complete large-square
tail, including simultaneous small squares, has \(o_\epsilon(H)\)
terms. The argument transfers to any uniform squarefree
asymptotic with a fixed power margin on the interval length.

Exclude this \(o(H)\)-size tail from the integers counted in
(2). Every survivor carries a distinct prime \(p>H\) of
valuation one. Use \(\pi(H)=o(H)\) and
\(\log((H-1)!)/\log(Y+1)\le H\log H/\log Y\) to conclude (1).
The same reasoning can use the smaller explicit exponent in
[Pandey's formalized squarefree estimate](https://arxiv.org/abs/2608.06682)
with a fixed power margin, by subdividing uniformly larger
windows, including the finitely many divided windows above.

## Replay

The finite audit checks exact factorial divisibility after erasing
small-prime maximizers for 4,485 selected subsets, and counts
22,955 unique valuation-one prime witnesses. It does not test
the analytic squarefree input.

~~~javascript
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
function val(n,p){let v=0;while(n%p===0){v++;n/=p;}return v;}
let cases=0,pairs=0;
for(let H=2;H<=24;H++)for(const A of [11,37,100,310,700]){
 const ps=Array.from({length:A+H},(_,i)=>i+1).filter(prime);
 for(let t=0;t<40;t++){
  const S=Array.from({length:H},(_,i)=>A+i).filter((_,i)=>(t*7+i*i+13*i)%17>t%11);
  if(!S.length)continue;
  let erased=new Set();
  for(const p of ps)if(p<=H){
   const n=S.reduce((x,y)=>val(x,p)>val(y,p)?x:y);
   if(n%p===0)erased.add(n);
  }
  let smooth=S.filter(n=>!erased.has(n)&&!ps.some(p=>p>H&&n%p===0));
  let product=smooth.reduce((z,n)=>z*BigInt(n),1n),F=1n;
  for(let i=2n;i<BigInt(H);i++)F*=i;
  if(F%product!==0n)throw Error("factorial domination");
  for(const p of ps)if(p>H){
   let multiples=S.filter(n=>n%p===0);
   if(multiples.length>1)throw Error("not unique");
   if(multiples.length&&val(multiples[0],p)===1)pairs++;
  }
  cases++;
 }
}
console.log({cases,pairs});
~~~
