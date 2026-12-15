# A binary right-edge barrier certifies both Gilbreath representatives through ten million

The [midpoint test](https://github.com/eliottcassidy2000/math/blob/3afe8bca3bcd417be8900e130ce6c72e9d3b8a50/research/gilbreath-prospective-64-fold-reset-and-midpoint-check.md) reduces *both* representative gaps (full gaps 0 and 2) to one artificial gap-1 evaluation. Its direct full-edge scan stopped at 350,000; the scan of actual gap mergers went to ten million but did not evaluate either representative there. A binary-tail invariant checks the midpoint and actual apex together without generating the deep triangle.

**Finite result.** Every one of the 664,577 prime endpoints from 5 through 10,000,000 has actual apex 1 and both representative apices 1. The largest prime in the scan is 9,999,991. Two independent shallow cutoffs, 192 and 136, give the same result. The uniform cutoff 136 is sharp for this *particular binary-barrier certificate* in this range: the midpoint is still greater than 1 after depth 135 at 7,623,479. The deepest even right-edge entry greater than 2 occurs at depth 134, first at 7,623,457. These are statements about the tested finite range.

## Exact induction

Let \(a_j\) be the full right-edge entry of depth \(j\) at the current odd prime, in half units for the even entries preceding the (odd) apex. When adding the next actual odd prime, its half-gap is the new \(a'_1\); above the old apex the update is
\[
                       a'_{j+1}=|a'_j-a_j|.
\]
For a fixed \(K\), compute the new row only to depth \(K\). If \(a'_K\in\{0,1\}\) and the preceding row has only \(0,1\) at even depths \(j\ge K\), the recurrence keeps the new half entries in \(\{0,1\}\) all the way to the new last even entry. The actual new apex is the absolute difference of *twice* that last even entry and the old odd apex. Thus if the old apex was 1 it stays 1. Initialize with complete right edges only until the barrier first reaches depth \(K\), starting with the edge at the prefix \(2,3\).

For the artificial midpoint, start at height 1 in **full** units and fold against the newly computed even centers \(2a'_1,\ldots,2a'_K\). If the resulting height is 1, all deeper even centers are either 0 or 2 by the invariant, so that height stays 1. The last fold at the actual apex 1 gives zero. The linked midpoint identity then gives both representative apices 1. This retains the odd strand's *height*, not just its address, as in the [staircase survival atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md).

A shallow cutoff smaller than 136 cannot certify the same entire prefix range by this invariant: once it had shown the midpoint height 1 and a binary even tail, every deeper midpoint height on that row would remain 1. The exact shallow calculation at 7,623,479 contradicts this at depth 135.

## Replay

The sieve and the shallow recurrence take \(O(M\log\log M+K\pi(M))\) time and \(O(M+K)\) space. No bitset updating of the full right triangle, probabilistic stopping, or retrospective next-gap cap is needed. A separate word-packed full-edge implementation was also compared coordinate by coordinate against uncompressed iteration through 50,000; both gave the same actual and midpoint apex at every checked prefix.


```js
function cert(M,K){
const S=new Uint8Array(M+1),E=new Int32Array(K);for(let p=2;p*p<=M;p++)if(!S[p])for(let j=p*p;j<=M;j+=p)S[j]=1;
let n=0,prev=3,odd=1,all=0,maxHigh=0,maxBad=0,bound=[0,0],mbound=[0,0],last=3,started=Date.now(),counts={};
for(let p=5;p<=M;p+=2)if(!S[p]){
  const l=Math.min(n+1,K);let x=(p-prev)/2,m=1,lastHigh=0,lastBad=0;prev=p;
  for(let j=0;j<l;j++){
    const old=E[j];E[j]=x;
    if(x>1)lastHigh=j+1;
    m=Math.abs(m-2*x);if(m!==1)lastBad=j+1;
    x=Math.abs(x-old);
  }
  if(n+1<=K){odd=Math.abs(odd-2*E[l-1]);if(odd!==1||m!==odd)return {failure:[p,n+1,odd,m],K};}
  else if(E[K-1]>1||m!==1)return {barrier:[p,n+1,E[K-1],m],K};
  if(lastHigh>maxHigh){maxHigh=lastHigh;bound=[p,maxHigh];}
  if(lastBad>maxBad){maxBad=lastBad;mbound=[p,maxBad];}
  n++;all++;last=p;
}
return {M,K,last,all,maxHigh,maxBad,bound,mbound,ms:Date.now()-started};
}
console.log(cert(10000000,192));
console.log(cert(10000000,136));
```

A global proof would still need a bound or induction providing barriers and midpoint cooling for all later prime rows. The success of a uniform finite cutoff through ten million is not a justification for continuing to use it indefinitely.
