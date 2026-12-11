# Erased binomial gcds: exact token refinement and the first repeated-digit boundary

Let \(M=2^b\), \(m=2^h\), \(1\le h<b\), and let \(G_m(M)\) be the gcd of the binomial coefficients at proper positive multiples of \(m\). The [zero-sum and borrow-cap proof](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_dyadic_erasure_prime_exponent_cap_zero_sum_digits_20261211.md) detects survival with no carries. Here the same packet gives an exact minimization for **every** valuation.

For an odd prime \(p\), let \(s=s_p(M)\) be the digit sum. Then
\[
 v_p(G_m(M))\le \max\!\left(0,1+\left\lfloor\frac{m-s}{p-1}\right\rfloor\right).
\]
This complements the existing \(\lceil\log_p m\rceil\) cap and the [eventual squarefreeness result](https://github.com/eliottcassidy2000/math/blob/00ad72988c62e9af5eeefcecc826f1724164844e/05-knowledge/results/ramanujan_dyadic_erasure_squarefree_gcd_digit_gap_20261211.md); it is an elementary test at each individual row. In particular repeated odd primes require \(s\le m-p+1\).

**The boundary \(s=m-p+1\) is exact:** on that boundary the exponent is two if and only if
\[
 M=p^j+m-p,\qquad j\ge1,\qquad 0<m-p<p.
\]
For example \(128=5^3+3\) gives a repeated 5 at spacing 8. This does not assert there are infinitely many such parameters.

## Refinement is an exact carry cost

Start with the base-\(p\) digit packet: each digit is represented by its copies of the token \(p^i\). A refinement replaces one token \(p^i\), \(i>0\), by \(p\) copies of \(p^{i-1}\). Then \(v_p(G_m(M))\) is **the least number of refinements after which a proper nonempty subpacket has sum zero modulo \(m\)**.

If the selected sum is \(k\), the two resulting packets represent \(k\) and \(M-k\); they need not be canonical digit packets. Reducing each by carries only decreases its length. After \(r\) refinements their combined length before those carries is \(s+r(p-1)\). Kummer's digit-sum identity thus gives \(v_p\binom{M}{k}\le r\). Conversely, start with the two canonical packets for any admissible \(k\) and \(M-k\); merge \(p\) equal tokens into the next power until their union is canonical for \(M\). The number of merges is exactly \(v_p\binom{M}{k}\), and reversing them gives a refinement with the original two subpackets. This proves the exact minimum.

Any packet longer than \(m\) contains a proper nonempty zero-sum subpacket, by taking \(m\) tokens and comparing their \(m+1\) partial sums modulo \(m\). Each refinement adds \(p-1\) tokens; splitting down to all ones reaches length \(M>m\), so the first length above \(m\) is attainable. This gives the advertised cap without assuming the packet has a gap in its original digit positions.

## The last digit-sum boundary for a repeat

For \(s=m-p+1\) one refinement reaches length exactly \(m\). A minimal zero-sum packet of length \(m\) modulo \(m\) consists of equal residues: in any order its first \(m\) partial sums (including the empty one, excluding the last one) give all residues. Interchanging adjacent tokens changes just one of those partial sums, which must therefore stay fixed. Thus adjacent tokens agree.

If the exponent is two, every one-step refinement must still be minimal zero-sum. The digit at position zero is nonzero because \(p\) is odd; it survives every first step, so all residues after any first step must be 1. Here \(p<m\), so \(p\not\equiv1\bmod m\). On splitting any positive-position token \(p^j\), the new residue 1 forces the original token's residue to be \(p\ne1\), hence it had exactly one copy. Every other token originally had residue 1. No other positive-position token can occur: choosing it for the first split would preserve both the exceptional residue \(p\) and the position-zero residue 1. Thus the original packet is a single \(p^j\) and \(m-p\) ones, with \(m-p<p\).

Conversely for that packet, \(p^j\equiv p\bmod m\). The original packet is minimal zero-sum (the representatives \(p,1,\ldots,1\) sum to \(m\)), and its only first refinement yields \(m\) ones modulo \(m\). No zero-sum proper subpacket appears until at least two refinements, and the cap gives equality.

## Exact replay

The replay checks the cap on 7,448 finite binomial cases by independent factorial valuations and checks the boundary criterion on all 60 boundary cases among them.

```js
console.log((()=>{
function vpFact(n,p){let q=0;while(n){n=Math.floor(n/p);q+=n}return q}
function dig(n,p){let a=[];while(n){a.push(n%p);n=Math.floor(n/p)}return a}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1}
let tests=0,boundary=0,examples=[];
for(let b=2;b<=18;b++)for(let h=1;h<b;h++)for(let p=3;p<260;p+=2)if(prime(p)){
 let M=2**b,m=2**h;
 if(p>=M)continue;
 let D=dig(M,p),S=D.reduce((a,c)=>a+c,0),v=vpFact(M,p),best=Infinity;
 for(let k=m;k<M;k+=m){best=Math.min(best,v-vpFact(k,p)-vpFact(M-k,p));if(!best)break}
 const cap=Math.max(0,1+Math.floor((m-S)/(p-1)));
 if(best>cap)throw Error([b,h,p,S,best,cap]);
 if(S===m-p+1){
  const one=D[0]===m-p&&D.at(-1)===1&&D.slice(1,-1).every(x=>!x);
  if((best===2)!==one)throw Error(["boundary",b,h,p,D,best,one]);
  if(one)examples.push([b,h,p,D.length-1]);
  boundary++;
 }
 tests++;
}
return {tests,boundary,examples};
})());
```
