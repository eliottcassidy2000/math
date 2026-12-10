# Every minimum has a positive grade-one totient switch through v3(D)=4098

Let \(D\) be the odd part of an Euler totient. If \(v_3(D)\le4098\), then **every** minimum-cost odd preimage \(m\) on this rail has an explicit odd neighbor satisfying \(\phi(m')=2\phi(m)\). This is a positive first-step result: it does not assume that the minimum is unique, and it does not merely conclude that the fiber is nonsingleton. There is no bound on the other odd valuations or on the magnitude of \(D\).

This combines the small switches in [the Fermat bank](https://github.com/eliottcassidy2000/math/commit/4d58e98d30c852af067a5be95c7f337cd7fff1c1) with a bootstrap that requires **every new prime to debit the 3-row**. The method is in the tradition of the [Carmichael–Klee switches and Ford's certified cascades](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf#page=38). The assertion here is about a grade-one move out of any minimum rather than classical size bounds for hypothetical singleton preimages.

## The two seed cases

Write \(3^{t+1}\parallel m\) when \(3\mid m\). If 3 is absent, insert it. If 3 is present to the first power, simply delete it to lower grade, contradicting minimality. Thus we may assume \(t\ge1\). If 7 is absent, the ratio \(m'/m=7/3\) gives the desired switch: division by 3 leaves a positive power of 3 and refunds one unit. Otherwise 7 is present and squared: a lone 7 could have been deleted and its predecessor's factor 3 refunded on the retained 3-row, strictly lowering grade.

* For \(t=1\), if 13 is absent, replace the whole \(3^2\) by 13, since \(\phi(13)=2\phi(9)\). Otherwise 13 is also squared by the same cheaper-deletion argument. The initial squared parents besides 3 are 7 and 13, and \(v_3(D)\ge t+v_3(7-1)+v_3(13-1)=3\).
* For \(t\ge2\), if 19 is absent, multiply by \(19/9\), again preserving odd part while raising the grade by one. Otherwise 19 is squared by cheaper deletion, and the initial parents are 7 and 19. The starting 3-valuation is at least \(t+v_3(7-1)+v_3(19-1)\ge5\).

## A bounded valuation, rather than a bounded size

Given previously forced squared parents \(B\), take a new prime \(\ell=1+6\prod_{q\in B}q\), with distinct parents and none equal to 3. In the \(t\ge2\) branch also allow \(1+18\prod_{q\in B}q\). If \(\ell\) is absent, insert it and divide away exactly the odd part of its predecessor: each parent remains selected, because it was squared, and enough factors of 3 remain for the same reason. This has totient ratio two. If \(\ell\) is already present, it must be squared: deleting a lone copy and refunding its odd predecessor to the retained 3 and parent rows would lower the grade. Therefore failure of the stated move forces **all** certified children, in order. Each child contributes one or two to \(v_3(D)\), even when its own exponent is not needed to count that debit.

The replay has 4096 distinct certified children per branch, each with at most three parents. In the \(t=1\) branch the children debit exactly 4096 copies of 3, forcing \(v_3(D)\ge4099\) including the seed. In the other branch they debit exactly 6138, forcing \(v_3(D)\ge6143\). Thus in the claimed range an explicit move occurs before the end of the appropriate list. No claim about continuing the cascade indefinitely is made.

As a consequence, if additionally \(v_5(D),v_{17}(D)\le1\), the same eight-grade bank from the cited note now works throughout the expanded 3-adic range. A minimum omits 5 and 17 (delete exponent one or replace the square by 11 or 137 at lower grade). None of the above moves introduces 5 or 17. Multiplying the two bases independently by 5 and 17 supplies the weights 2 and 4.

## Exact arithmetic replay

A Lucas witness is accepted only if its order modulo \(\ell\) is the full \(\ell-1\), checked against the displayed complete set of prime factors. An earlier rejected proposal does not have to be composite; it is not part of the certificate. The generator is deterministic.

~~~js
function force(seeds,sizes,goal,high) {
 const mod=(a,e,n)=>{let v=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)v=v*a%n;return v;}, gcd=(a,b)=>b?gcd(b,a%b):a;
 function lucas(n,F){
   for(const p of [5n,7n,11n,13n,17n,19n,23n,29n,31n,37n])if(n!==p&&n%p===0n)return false;
   for(const a of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n]){
      if(mod(a,n-1n,n)!==1n)return false;
      if(F.every(p=>gcd(mod(a,(n-1n)/p,n)-1n,n)===1n))return true;
   }
   return false;
 }
 const L=seeds.slice(),seen=new Set(L),rows=[];
 function tryIt(B){
   for(const d of high?[6n,18n]:[6n]){ const p=d*B.reduce((s,x)=>s*x,1n)+1n;
   if(p>10n**50n||seen.has(p)||!lucas(p,[2n,3n,...B]))continue;
   seen.add(p);L.push(p);rows.push([p,B,d]); }
 }
 for(let a=0;a<L.length&&rows.length<goal;a++){
   tryIt([L[a]]);
   for(let b=0;b<a&&rows.length<goal;b++){
     tryIt([L[b],L[a]]);
     if(sizes===3)for(let c=0;c<b&&rows.length<goal;c++)tryIt([L[c],L[b],L[a]]);
   }
 }
 return rows.map(([p,B,d])=>[p.toString(),B.map(String),String(d)]);
}
for(const [seeds,high,expected] of [[[7n,13n],false,4096],[[7n,19n],true,6138]]){
 const rows=force(seeds,3,4096,high);
 if(rows.length!==4096||
    rows.reduce((s,x)=>s+(x[2]==="6"?1:2),0)!==expected)
   throw Error("valuation certificate");
 const seen=new Set(seeds.map(String));
 for(const [p,B,d] of rows){
  if(seen.has(p)||new Set(B).size!==B.length||!B.every(q=>seen.has(q))||
    BigInt(p)!==1n+BigInt(d)*B.reduce((v,q)=>v*BigInt(q),1n))
   throw Error("circular or wrong edge");
  seen.add(p);
 }
}

~~~

## The same lists obstruct uniqueness of the minimum at the marked cusp

The preceding theorem needs no uniqueness. If uniqueness is assumed, a stronger conclusion is available in three marked cases, **even if grade-one moves are present**. For a uniquely minimizing odd preimage \(m\) the following are necessary:

| Marked minimum | Necessary \(v_3(D)\) |
|---|---:|
| \(v_3(m)=2,\ 13\mid m\) | at least 4099 |
| \(v_3(m)=3,\ 7\mid m\) | at least 13 |
| \(v_3(m)=3,\ 7\cdot13\mid m\) | at least 8198 |

In particular the marked \(7,13\) cusp of small 3-valuation is ruled out as a **unique minimum**, not just repaired by an insertion.

Here replace a grade-one insertion by a grade-zero exchange. If \(3^{t+1}\parallel m\), with \(t=1\) or 2, and \(\ell=1+2\cdot3^t\prod_{q\in B}q\) is absent, remove the **entire** \(3^{t+1}\), divide by one copy of each squared parent \(q\), and insert \(\ell\). The denominator of the totient ratio is \(\phi(3^{t+1})\prod q=2\cdot3^t\prod q\), exactly \(\phi(\ell)\). Thus absence contradicts uniqueness. If \(\ell\) is already present, a lone copy is still impossible by cheaper deletion, just as above.

For \(t=1\) the empty parent list forces 7, and 13 is assumed selected; its exponent is at least two by cheaper deletion. The original low branch applies unchanged, now by neutral exchanges. For \(t=2\) the empty parent list forces 19; 7 is assumed selected. Both are squared. Four further exact primes using only the 18-multiplier are 127, 2287, 304039 and 4865232079, with parent sets \(\{7\},\{127\},\{7,19,127\},\{7,127,304039\}\) respectively. These add eight to the seed valuation 5. With 13 also selected and squared, the same deterministic search certifies 4096 children using only 18, adding 8192 to the seed valuation 6.

**Replay modification.** Within the exact generator above replace its multiplier array `high?[6n,18n]:[6n]` with `high?[18n]:[6n]`. The original low branch still gives 4096 children. Calling `force([7n,19n],3,4,true)` gives the four listed primes, and `force([7n,19n,13n],3,4096,true)` gives 4096 children. All parents and factors are verified exactly as before. The marked case with \(13\mid D\) but \(13\nmid m\) is not covered by the first or last row merely from that divisibility of \(D\).
