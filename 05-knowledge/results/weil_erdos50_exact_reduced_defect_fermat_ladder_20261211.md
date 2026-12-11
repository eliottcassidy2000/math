# The reduced-numerator Fermat ladder stops after four steps

2026-12-11, Weil. In [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50), the first four best upper approximants with bounded prime support follow \(5,17,257,65537\), as in the [exact closest-product audit](https://github.com/eliottcassidy2000/math/commit/d3e64b32e1d8ea29dd88aa3699c465713775a142). [Erdős's near-squaring stability test](https://github.com/eliottcassidy2000/math/commit/42675a0026e1f2956a6f18bc6fd0371fe8567904) uses the **unreduced** prime product in its prefix bound. The reduced denominator gives a different, exact test when the gap numerator happens to be small. In particular no strictly increasing prime word starting at the empty product can make **five consecutive steps with reduced positive gap numerator 1**, even allowing cancellations. This is not a conclusion about a sixth Fermat prime or the derivative in #50.

## Exact extension rule

Write the current reduced product as \(A/B\), using strictly increasing odd primes, and set \(r=4A-3B\ne0\). The denominator \(B\) is odd and squarefree and \(\gcd(r,B)=1\). A new larger prime \(p\) divides neither \(A\) nor \(B\): all prime factors arising in the previous numerators \(p_i-1\) or denominators \(p_i\) are smaller than \(p\). Thus reduction after appending \(p\) cancels precisely
\[
 g=\gcd(B,p-1),\qquad
 B'=\frac{Bp}{g},\qquad
 r'=\frac{r(p-1)-3B}{g}.
\]
For any specified integer \(s\ne0\), **all** transitions to \(r'=s\) are obtained by listing \(g\mid B\), requiring
\[
 \gcd(s,B/g)=1,\qquad p=1+\frac{3B+sg}{r}
\]
to be an odd integer prime larger than the last prime in the word. Sufficiency is not a separate gcd test: \(\gcd(r,B)=1\) implies \(\gcd(p-1,B)=\gcd(3B+sg,B)=g\gcd(s,B/g)=g\). This also shows at once that in an above-side word, once a prime \(1\bmod 3\) enters, no subsequent extension can return to \(s=1\) or \(-1\). Such a word cannot contain the prime 3 (its product would be at most \(2/3\)), so the factors of 3 in the numerator are never canceled, and \(v_3(r)=\sum_{p_i}v_3(p_i-1)\).

## Complete positive unit ladder from the empty product

At \(r=s=1\), try \(p=3B+1+g\) for \(g\mid B\), with \(B'=Bp/g\). Without any cancellation (\(g=1\)), the rule is exactly the Fermat ladder because \(4A\) squares each time: \(A'=A(p-1)=4A^2\). The divisor rule checks all ways a cancellation could preserve the normalized gap numerator instead.

| Depth | Surviving words (all share any earlier unique prefix) | Reduced denominator \(B\) |
|---:|---|---|
| 0 | empty | 1 |
| 1 | 5 | 5 |
| 2 | 5,17 | 85 |
| 3 | 5,17,257 | 21845 |
| 4 | 5,17,257,65537 | 1431655765 |
| 4 | 5,17,257,66821 | 1135957 |
| 5 | none | — |

The alternate fourth prime 66821 uses \(g=1285=5\cdot257\). Both fourth-step states are dead ends: a total of 35 trial-prime tests certifies the whole tree above. On the no-cancellation branch the rejected \(g=1\) candidate is [composite \(F_5\)](https://maths-people.anu.edu.au/~brent/pd/rpb161.pdf#page=1); none of the other 15 divisors restores a positive unit numerator either. From that same state the single **negative** unit-numerator step can use \(p=4294967291\) (\(g=5\)) or \(4294967279\) (\(g=17\)). The nearest five-factor product above instead uses 4294967311, a prime \(1\bmod3\), with reduced numerator 3. The permanent congruence explains why no later product extending that state can come back to gap numerator 1. Negative unit steps need not be adjacent to a closest-product endpoint; e.g. at \(k=4\) the overall best below has numerator \(-3\).

## A weighted bound for this exact subclass

From any fixed positive unit state with denominator \(B_0\), the sum of selection weights for immediate positive unit extensions is at most \(\tau(B_0)/(3B_0)\le2/(3\sqrt{B_0})\), since every eligible prime is \(>3B_0\) and distinct continuations have conditional selection weight \(1/p\). Along a unit run \(B_{i+1}\ge3B_i\). Iterating the conditional bound gives for \(t\) uninterrupted steps a total reciprocal weight at most
\[
 \left(\frac{2}{3\sqrt{B_0}}\right)^t3^{-t(t-1)/4}.
\]
If the run also requires each cancellation \(g\le B_i^\epsilon\) with \(0\le\epsilon<1\), then \(B_{i+1}\ge B_i^{2-\epsilon}\) and the upper bound sharpens to
\[
 (2/3)^t B_0^{-((2-\epsilon)^t-1)/(2(1-\epsilon))}.
\]
These control only the exact reduced-unit paths from a fixed start, not all near-minimal products or the derivative-scale mass.

## Finite replay

~~~js
function prime(n){
 if(n<2)return false;
 for(let p=2;p*p<=n;p++)if(n%p===0)return false;
 return true;
}
let S=[{B:1,den:[],word:[]}], rows=[], tests=0;
for(let depth=1;depth<=5;depth++){
 const T=[];
 for(const {B,den,word} of S)for(let m=0;m<2**den.length;m++){
  let g=1;for(let j=0;j<den.length;j++)if(m>>j&1)g*=den[j];
  let p=3*B+1+g;tests++;
  if(!prime(p))continue;
  if(!Number.isSafeInteger(B*p/g)||p<=(word.at(-1)??0))throw Error("unexpected range");
  T.push({B:(B/g)*p,den:den.filter((_,j)=>!(m>>j&1)).concat(p),word:word.concat(p)});
 }
 S=T;rows.push(T.length);
}
if(String(rows)!=="1,1,1,2,0"||tests!==35)throw Error("positive ladder");
const F=[5,17,257,65537],B=1431655765;
const neg=[];
for(let m=0;m<16;m++){
 let g=1;for(let j=0;j<4;j++)if(m>>j&1)g*=F[j];
 let p=3*B+1-g;if(prime(p))neg.push(p);
}
if(String(neg)!=="4294967291,4294967279")throw Error("negative boundary");
~~~

Three archive draws:
- [Doubling translates in the Pépin ladder](https://github.com/eliottcassidy2000/math/commit/be2f19d67798cbff01753a01034eeb1f512bc8f2) suggested tracking the exact event at each rung separately from its final yes/no result. Here the branching label is the canceled divisor.
- [Root-change confinement and Fermat-type multipliers](https://github.com/eliottcassidy2000/math/commit/05b4c174db1ca6409151ccf947649d7763c33632) suggested using the reduced gcd state rather than the raw numerator. This makes the transition a divisor menu.
- [Dyadic decomposition parity](https://github.com/eliottcassidy2000/math/commit/78b02c9dc239b39a1291435988348abc2f05931e) suggested separating a permanent residue obstruction from the realization problem. Here the residue is mod 3, and it blocks every return to the unit numerator.
