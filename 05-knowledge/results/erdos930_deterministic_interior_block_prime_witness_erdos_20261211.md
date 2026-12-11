---
status: PROVED
scope: A deterministic all-start region for Erdős 930, using valuation-one primes; the length-independent conjecture remains open
date: 2026-12-11
---

# A long interior block can certify Erdős 930

Let \(I_i=[A_i,B_i]\cap\mathbb Z\), \(i=1,\ldots,r\), be
ordered disjoint nonempty positive-integer intervals. Put
\(X=B_r\) and \(H=\max_i|I_i|\). For each fixed \(r\) there
is \(C_r>0\) such that, for all sufficiently large \(X\),
\[
 H\ge C_r X^{21/40}
 \quad\Longrightarrow\quad
 \#\left\{p\text{ prime}:v_p\!\left(\prod_i\prod_{m\in I_i}m\right)=1
       \right\}\gg_r H/\log X .
\]
This is deterministic in the starts and has no lower bound
on the lengths of the other blocks. In particular, no perfect
power occurs in this region. The prime witnesses need not come
from the rightmost block.

For the general [Erdős #930 conjecture](https://conjectures.io/problems/erdos930-erdos-930)
one needs a bound independent of \(X\) on the minimum of
*all* \(r\) lengths. The statement here does not settle it.
The \(r=1\) result of [Erdős–Selfridge](https://www.renyi.hu/~p_erdos/1975-46.pdf)
is far stronger than this estimate in the single-block case.
See [Erdős–Graham](https://users.renyi.hu/~p_erdos/1976-25.pdf)
and [Bauer–Bennett](https://personal.math.ubc.ca/~bennett/Erdos-Graham.pdf)
for the original block questions and square constructions.
The recent [prime-bank gap law](https://github.com/eliottcassidy2000/math/commit/7d0d42866b1a46238c147594df3a4e68f0e98cb0)
uses random starts in a different region. Here the count is
guaranteed for every configuration satisfying the length and
placement condition.

## 1. A scale-sensitive criterion

Write \(\theta=21/40\) and fix \(0<\eta<2-1/\theta\).
For some index \(i\), let \(Y=B_i\) and \(L=|I_i|\).
There are absolute positive constants \(c_\eta,C_\theta\)
such that the following suffices to produce
\(\gg L/\log Y\) witnesses, uniformly as \(Y\to\infty\):
\[
 L\ge C_\theta Y^\theta,\qquad
 \sum_{j>i}|I_j|\le c_\eta L,\qquad
 \left(r+\frac{LXr}{Y^2}\right)Y^\eta
      =o(L/\log Y). \tag{1}
\]
For example, a dominant block ending at
\(Y\ge X^{1/2+\epsilon}\) works with \(L\ge C_\theta Y^\theta\)
as long as the later blocks have small total length compared
with \(L\); choose \(\eta>0\) sufficiently small in terms of
\(\epsilon\). This can require a block much shorter than
\(X^\theta\) if it is well below \(X\).

To prove the criterion, look at primes in the upper half
\(J=(Y-L/2,Y]\) of the chosen interval. In particular
\(p>Y/2\), so the only multiple at or below \(Y\) is \(p\)
itself, which belongs to \(I_i\).
By [Baker–Harman–Pintz](https://doi.org/10.1112/plms/83.3.532),
using the positive lower bound for the number of primes from
the proof, \(J\) has \(\gg_\theta L/\log Y\) primes:
partition off disjoint intervals of length a constant times
\(Y^\theta\) inside \(J\) and sum their lower bounds.
It suffices to remove the primes \(p\) for which some later
interval contains a multiple \(m p\).

For each \(j>i\), these forbidden prime values lie in the
real intervals \([A_j/m,B_j/m]\) intersecting \(J\),
where \(m\ge2\). Such \(m\)'s lie between \(A_j/Y\)
and \(B_j/(Y-L/2)\). There are at most
\[
 O\left(1+\frac{|I_j|}{Y}+\frac{B_j L}{Y^2}\right)
\]
of them by subtracting those two endpoints. Since \(A_j>Y\)
and \(|I_j|\le c_\eta L\le c_\eta Y\), their upper and
lower bounds have ratio bounded by an absolute constant.
Consequently their sum of \(1/m\) is \(O(1)\), not
\(O(\log X)\). Thus the total length of these forbidden
intervals, taken with multiplicity, is
\(O(\sum_{j>i}|I_j|)\).

On forbidden intervals of length at least \(Y^\eta\),
the [Montgomery–Vaughan upper sieve bound](https://doi.org/10.1112/S0025579300004708),
in the Brun–Titchmarsh form with modulus one, gives at most
\(O_\eta(\sum_{j>i}|I_j|/\log Y)\) primes in all of them
combined. Using closed endpoints changes this estimate by at
most the same order, by enlarging each interval by at most two.
On the others, count even all integers; their total count with
multiplicity is
\(O((r+LXr/Y^2)Y^\eta)\).
By (1), the second cost is negligible and the first is a
small fraction of the BHP lower bound. Every surviving prime
divides exactly one selected integer, namely itself.
Its valuation in the product is exactly one.

## 2. Selecting the block without a location assumption

Choose a fixed \(K>1\) large enough that \(1/(K-1)<c_\eta\).
Use an index \(i\) maximizing \(|I_i| K^i\). For \(j>i\)
we have \(|I_j|\le L K^{i-j}\), hence
\(\sum_{j>i}|I_j|\le L/(K-1)\). Also \(L\ge H/K^{r-1}\).
So \(H\ge C_\theta K^{r-1}X^\theta\) implies
\(L\ge C_\theta Y^\theta\) and \(Y\ge L\gg_\theta X^\theta\).
The last condition of (1), after division by \(L/\log Y\),
follows from
\[
 r\log Y\left(\frac{Y^\eta}{L}+\frac{X}{Y^{2-\eta}}\right)
 =o(1)
\]
for fixed \(r\), using \(\theta(2-\eta)>1\).
The surviving count is \(\gg L/\log Y\gg_r H/\log X\).

The transfer works with any uniform lower bound of the stated
short-interval prime-count form at an exponent
\(\theta\in(1/2,1)\), choosing \(\eta<2-1/\theta\).
For instance, substituting the \(0.52\) bound stated in
[Li's preprint](https://arxiv.org/abs/2308.04458) gives the
corresponding \(X^{0.52}\) version. The displayed unconditional
\(21/40\) statement uses the classical published input.

## Exact integer replay

The replay checks that blocking by the later dilated intervals
is exactly equivalent to failure of valuation one for primes
in the chosen upper half. It tests 12,894 prime/configuration
pairs with 8,247 survivors. It does not test the asymptotic
prime-count input.

~~~javascript
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
let s=940812,checks=0,witnesses=0;
const rnd=n=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s%n;};
for(let t=0;t<600;t++){
 let I=[],last=0;for(let j=0;j<3;j++){const a=last+1+rnd(80),L=1+rnd(160);last=a+L-1;I.push([a,last]);}
 for(let i=0;i<I.length;i++){
  const [a,Y]=I[i],H=Y-a+1,L=Y-H/2,J=[];
  for(let j=i+1;j<I.length;j++){
   const [b,z]=I[j];
   for(let m=Math.max(2,Math.ceil(b/Y));m<=Math.floor(z/L);m++)J.push([b/m,z/m]);
  }
  for(let q=Math.floor(L)+1;q<=Y;q++)if(prime(q)){
   let v=0;for(const [a,b] of I)for(let k=a;k<=b;k++){let x=k;while(x%q===0){v++;x/=q;}}
   const blocked=J.some(([a,b])=>a<=q&&q<=b);
   if((v===1)===blocked)throw Error("integer shadow ledger");
   if(!blocked)witnesses++;
   checks++;
  }
 }
}
console.log({checks,witnesses});
~~~
