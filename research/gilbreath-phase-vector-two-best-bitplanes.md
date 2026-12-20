# All wheel phase scores in a single bit-parallel two-best replay

[The maximum-path omission ledger](https://github.com/eliottcassidy2000/math/commit/407b23dc798c15efd5415d566933da07040765dc) reads the phases that preserve the old maximum in one pass. A phase-vector lift gives more: it returns the **new exact maximum at every phase**, including how much a phase loses, without one scalar pass per omitted residue. It also keeps the [two-best predecessor rule](https://github.com/eliottcassidy2000/math/commit/7d539ff341de484a5a944e600e037854e3182afe), including ties with different previous row values.

## Each bit is one actual phase tuple

Index a list of phase tuples by \(j\). At physical site \(i\), let \(V_i\) be the bitset of tuples allowing that site. An index can mean one omitted residue at one new prime, or a **joint** tuple across several new primes. Build \(V_i\) by clearing every index whose own tuple forbids \(i\); no products of marginal witnesses are used. For a putative legal triple of gaps \(a,b,c\) at endpoint \(i\), the arrival mask is
\[
 V_i\cap V_{i-c}\cap V_{i-c-b}\cap V_{i-c-b-a}.
\]
The intersection checks even the phases that use that triple as their fresh start.

A score vector is stored by binary planes: one machine-word mask per score bit. In each individual phase encode absence as zero and encode \(s\) transitions as \(s+1\). Comparisons and selection are channelwise: scan score planes high to low, tracking where the scores are already greater and where they still tie. Increment with carries restricted to the arrival mask. This uses \(O(\log(L+2))\) Boolean word operations per vector comparison or increment if \(L\) bounds segment width.

## Adapt the two-best update, not the path intersection

For each endpoint, last two gaps and lane retain the following vectors:
- \(A\): the best score;
- \(Y\): its last row value (stored in binary planes as well);
- \(B\): the best score with last row value different from \(Y\).

For a predecessor query that excludes \(y\), select \(B\) on the phase mask \(Y=y\) and \(A\) on its complement. Increment on the arrival mask above. A predecessor score of zero then creates score one, a legal fresh triple. Outside that mask the new score is zero and no state changes.

When a candidate with value \(y\) and score \(Z\) arrives at a destination:
- If \(y=Y\), only update the first score where \(Z>A\).
- If \(y\ne Y\) and \(Z>A\), move \(A\) into \(B\), put \(Z\) in \(A\), and set \(Y=y\).
- Otherwise \(y\ne Y\), and \(B\) can be increased by \(Z\).

These rules apply on disjoint masks of phase indices, so ties never merge paths from different tuples. At equal top scores and distinct values the second score records the tie, just as in the scalar invariant. Induction over physical endpoints proves exactness for every tuple simultaneously. Taking the componentwise maximum over all endpoints gives the entire phase-score vector; the previous omission ledger is the level set at the old maximum.

For \(F\) phase tuples and word length \(w\), the arithmetic overhead compared with one scalar top-two scan is \(O(\lceil F/w\rceil\log(L+2))\) word operations per legal base triple, not \(F\). This is a bound when scanning the same segment. Separate scalar recuts can still be cheaper if the new prime splits most phases into tiny subsegments. One can use the phase-vector read to locate the competitive phase tuples and use physical recuts on those when adjoining later primes.

## Replay of one word of phases

The following reference routine operates on 32 phase tuples. I compared its decoded maxima against 4480 independent scalar phase replays on random masked intervals, with no discrepancies. It requires only the base site predicate and the site-to-tuple bit mask; overlapping phase omissions require no independence assumption.


```js
function greater(a,b){let eq=-1,gt=0;for(let j=a.length-1;j>=0;j--){gt|=eq&a[j]&~b[j];eq&=~(a[j]^b[j]);}return gt;}
function equalValue(s,y){let e=-1;for(let j=0;j<s.length;j++)e&=(y>>j&1)?s[j]:~s[j];return e;}
function sel(mask,a,b){return a.map((v,i)=>(mask&v)|(~mask&b[i]));}
function zero(k){return Array(k).fill(0);}
function update(S,y,Z,V){
 const E=equalValue(S.val,y), high=V&greater(Z,S.A), move=high&~E, takeB=V&~E&~high&greater(Z,S.B);
 S.B=sel(move,S.A,sel(takeB,Z,S.B));
 S.A=sel(high,Z,S.A);
 S.val=S.val.map((v,i)=>(v&~move)|((y>>i&1)?move:0));
}
function inc(A,V){let c=V;return A.map(w=>{let z=(w^c)&V;c&=w;return z;});}
function decode(a,j){return a.reduce((z,x,k)=>z+((x>>>j)&1)*2**k,0);}
function packed(lo,hi,H,good,phaseMask,active){
 const K=H+1,L=1+Math.ceil(Math.log2(hi-lo+3)),J=1+Math.ceil(Math.log2(H+1)),n=3*K*K, best=Array.from({length:3},()=>zero(L));
 const state=()=>({A:zero(L),B:zero(L),val:zero(J)});
 const rows=Array.from({length:K},()=>Array.from({length:n},state));
 for(let i=lo;i<=hi;i++){
 const row=Array.from({length:n},state);rows[i%K]=row;if(!good(i))continue;
 for(let c=1;c<=H&&i-c>=lo;c++)if(good(i-c)){
  const old=rows[(i-c)%K];
  for(let b=1;b<=H&&i-c-b>=lo;b++)if(good(i-c-b))
  for(let a=1;a<=H&&i-c-b-a>=lo;a++)if(good(i-c-b-a)){
   const y=Math.abs(Math.abs(a-b)-Math.abs(b-c)),m=y%3,s=old[3*(a*K+b)+m],q=row[3*(b*K+c)+m];
   const V=active&phaseMask(i)&phaseMask(i-c)&phaseMask(i-c-b)&phaseMask(i-c-b-a);
   const Z=inc(sel(equalValue(s.val,y),s.B,s.A),V);
   update(q,y,Z,V);
   best[m]=sel(greater(Z,best[m]),Z,best[m]);
  }
 }
 }
 return best;
}
```

In the code \(\texttt{packed}\) returns three vectors of scores. Decode a phase by \(\texttt{decode}\); subtract one if the score is positive to recover the number of transitions, distinguishing absence from a fresh legal start.

## Atlas connections

- [The radix observation layer](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) separates physical labels from encoding positions. Here each bit denotes an actual joint phase, while each plane denotes a score digit.
- [A missed interaction on the full product chart](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) explains the need to keep joint tuples. Intersecting one-prime maximizing witnesses would not certify that a common path survives.
- [Physically marked starts](https://github.com/eliottcassidy2000/math/commit/d4f802fce6fa84191e75a085772203577752685c) keep one coordinate frame through local congruences. Here all arrivals read \(V_i\) in the original segment coordinates.

This is an exact computational wheel lemma, not an assertion of prime attainment.
