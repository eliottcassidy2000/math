# The seven-gap cover has a sharp fractional margin at 53

For a=6 the [sharp integer cover of the seven-gap packet](https://github.com/eliottcassidy2000/math/blob/f53214a76d9a39df501994d56dad546fdd2c262d/research/gilbreath-seven-gap-actual-eight-consecutive-primes.md) needs largest divisor **59**. Allow a prime to distribute one unit of budget among several legal residues, and ask for the largest uniform coverage over all interior even offsets. The least fractional cap is **53**, and at that cap the exact maximum uniform coverage is **2093/2091**. Thus fractional feasibility barely survives, by two tickets out of 2091, even though no single start can use those mixed residues.

The lower cap 47 is already fractionally impossible in the [first six gaps](https://github.com/eliottcassidy2000/math/blob/5b90bf4cab65381e73b5ee029dd706abd837a06/research/gilbreath-six-gap-exact-fractional-versus-integer-crt-caps.md); retaining one more marked endpoint only reduces the legal masks on those positions. At cap 53 the primal certificate below spends at most 2091 tickets per prime and supplies at least 2093 at every one of the 70 positions. For the matching converse, the position weights total 2091. The sum of the maximum legal residue weights, across all prime buckets, is 2093. Any fractional cover with uniform coverage u would collect at least 2091u weight, proving u≤2093/2091.

```js
const E=[0,12,28,54,82,94,142,154],P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
const X=Array.from({length:77},(_,i)=>2*i).filter(e=>!E.includes(e));
const primal=[[3,2,2091],[5,1,2091],[7,1,684],[7,4,1199],[7,6,208],[11,4,894],[11,7,891],[11,9,306],[13,1,2],[13,5,2],[13,7,786],[13,8,894],[13,9,405],[13,10,2],[17,5,205],[17,10,1197],[17,13,687],[17,16,2],[19,5,490],[19,13,514],[19,14,574],[19,15,513],[23,1,49],[23,3,327],[23,6,130],[23,10,894],[23,15,2],[23,17,687],[23,22,2],[29,1,892],[29,13,1197],[29,22,2],[31,21,682],[31,27,1409],[37,3,513],[37,21,511],[37,33,589],[37,34,478],[41,1,590],[41,2,2],[41,7,586],[41,8,678],[41,18,1],[41,29,45],[41,30,2],[41,37,187],[43,9,707],[43,15,173],[43,21,416],[43,22,795],[47,24,1554],[47,30,512],[47,31,25],[53,19,467],[53,31,1196],[53,37,428]];
const w=[0,28,0,0,45,0,40,7,0,45,42,0,47,0,50,0,14,75,47,0,0,56,0,80,0,79,46,0,68,15,26,84,84,0,0,84,34,84,0,77,84,0,48,0,77,51,0,0,80,0,37,55,0,42,56,9,37,0,0,28,51,0,0,45,1,46,0,30,57,0];
const sum=x=>x.reduce((s,a)=>s+a,0);
if(X.length!==70||w.length!==X.length||sum(w)!==2091)throw Error("positions");
if(primal.some(([p,r,k])=>!P.includes(p)||k<0||!Number.isInteger(k)||E.some(e=>e%p===r)))throw Error("legal votes");
if(P.some(p=>sum(primal.filter(a=>a[0]===p).map(a=>a[2]))>2091))throw Error("prime budget");
if(X.some(e=>sum(primal.filter(([p,r])=>e%p===r).map(a=>a[2]))<2093))throw Error("primal coverage");
const dual=P.map(p=>Math.max(...Array.from({length:p},(_,r)=>r).filter(r=>E.every(e=>e%p!==r))
 .map(r=>sum(w.map((a,i)=>X[i]%p===r?a:0)))));
if(sum(dual)!==2093)throw Error("dual coverage");
```

This is a fractional relaxation of one shared CRT start, not an alternate primality argument. The note on the seven-gap prime packet above gives the integer witness. An independent Lucas replay of that same start is [here](https://github.com/eliottcassidy2000/math/blob/09a966037e5f7fbfc7de63c90f7b210d78fe09ed/research/gilbreath-small-shifts-exact-terminal-lengths-six-and-seven.md).
