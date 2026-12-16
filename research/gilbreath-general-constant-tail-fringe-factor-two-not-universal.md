# Constant tails force a primorial; the factor two comes from the named head

The [Gilbreath packet's primorial-or-double law](https://github.com/eliottcassidy2000/math/blob/290481a678bba6622e05055c747b7cb20fe7ccd0/research/gilbreath-constant-tail-all-length-primorial-shift-law.md) depends on the six specific head values. For a general nondecreasing head of length \(s\) followed by a constant \(T\), consider physical even offsets \(2(t_j+ja)\). For any odd prime \(p\le L-s\), a unit slope fills the entire prime clock in the tail and is forbidden. If \(p\mid a\), the head and plateau alone decide admissibility. Thus first check the unshifted constants at those primes; assuming they pass, only primes \(L-s<p\le L\) remain, with forced factor \(M=\prod_{3\le p\le L-s}p\).

For a fringe prime \(p>s\), put \(d=L-p\) and \(D_i=T-t_i\). For a unit slope, the missing tail indices are \(d,\ldots,s-1\) modulo \(p\). If all \(D_i\ne0\bmod p\), the exact forbidden menu is
\[
\bigcap_{j=d}^{s-1}\{D_i/(i-j):0\le i<s,\ i\ne j\}\ \subset\mathbb F_p^\times.
\]
If a deficit does vanish, handle the corresponding equation directly: at \(i=j\), equality \(a(i-j)=D_i\) either is automatic or has no solutions. The formula explains the special factor two more precisely than a bound on the count of head values: at a single fringe prime the first two multiples work iff the scaled forbidden menu does not contain both 1 and 2.

## Sharp engineered multipliers

Fix any odd prime \(p>s\) such that \(p+1,\ldots,p+s-1\) are all composite. Take \(L=p+s-1\), so \(p\) is the only fringe prime. Put \(c=(p-1)M,\ T=(s-1)^2c\); set \(t_i=T-(s-1-i)^2c\) for \(0\le i<s-1\), and \(t_{s-1}=T-c\). This head is nondecreasing and all phases of the unshifted constants vanish at every prime dividing \(M\). At \(p\) every deficit is nonzero. In the formula the single missing tail index is \(s-1\); the forbidden unit slopes are exactly \(-c,-2c,\ldots,-(s-1)c\), which are \(M,2M,\ldots,(s-1)M\) modulo \(p\). The least admissible slope is therefore **exactly \(sM\)**. For a concrete family, \(p=113\) works for each \(2\le s\le14\); at \(s=6\) this gives a six-entry head for which the first five primorial multiples fail.

This is a different head, not a claim about the least shift of the actual Gilbreath packet. It identifies where the exceptional economy comes from: a fixed-size head forces only finitely many slopes, but ruling out two successive small multipliers needs actual arithmetic of its marked deficits, not just a constant tail.

```js
const P=[];for(let q=3;q<=127;q+=2)if(P.every(p=>p*p>q||q%p))P.push(q);
const M=P.filter(q=>q<=112).reduce((a,q)=>a*BigInt(q),1n);
const p=113n,c=(p-1n)*M;
for(let s=2;s<=14;s++){
 const L=112+s,T=BigInt((s-1)**2)*c;
 const head=Array.from({length:s},(_,i)=>T-(i===s-1?1n:BigInt((s-1-i)**2))*c);
 for(let k=1;k<=s;k++){
  const a=BigInt(k)*M;
  const possible=P.filter(q=>q<=L).every(q=>new Set(Array.from({length:L},(_,j)=>
   ((head[j]??T)+BigInt(j)*a)%BigInt(q))).size<q);
  if(possible!==(k===s))throw Error("shift "+s+" "+k);
 }
}
```
