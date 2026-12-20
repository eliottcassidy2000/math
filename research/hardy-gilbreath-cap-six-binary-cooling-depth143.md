# Cap-six binary cooling at depth 143 by matched rank halves

For a block of consecutive odd primes with every full gap at most 12, every existing integer half-gap difference cell at depth **143 or later is binary**. This sharpens [Euclid's endpoint cutoff at depth 161](https://github.com/eliottcassidy2000/abstract-structures/blob/5f3967f40c3cf24a8bd3731033478c67ddb9ed09/abstract-concepts/gilbreath-cap-six-binary-cooling-at-wheel-ceiling.md). Shorter prime cones and the prime-2 wall are not covered.

[Neményi's wheel construction](https://github.com/eliottcassidy2000/math/blob/ee7d057846de3286a52ba4eb23867eb5f3fc3ef1/research/nemenyi-gilbreath-cap-six-universal-prime-run-length-165.md), retaining whole components of size at least 145, gives 32,884 normalized dominating components on the wheel through 61, maximum size 165. Dominance is safe because an actual capped prime block is a subsequence of one component, and every subsequent prime deletion is tested in all residue placements. A block large enough to matter cannot start at or below 61 because of the gap 113 to 127.

By the ternary separator and [distance-64 test](https://github.com/eliottcassidy2000/math/blob/e98b4d84a9154fb7a759a0abb72460ab39d40175/research/hadamard-gilbreath-ternary-cone-parity-first-witness.md), a nonbinary apex of such a cone requires 64-periodic original half-gap parity. In prime-color bits, this says there is one flip flag such that the second 64 selected sites have the same or complementary colors as the first. A third selected block must have the same colors as the first, because the flag is applied twice.

## Integer certificate

For each wheel component choose the starts of both 64-site blocks. The starts fix the common flip. Build the two increasing paths *in parallel*, retaining only steps of size at most 12 in each and pairs that satisfy the color condition. The first path must stop strictly before the second begins, and that joining gap must also be at most 12. After the two complete paths are matched, extend the second into the tail while matching the first path's colors. This prunes before committing to a whole first half; no arbitrary interior deletion is forbidden. Test every target size from 145 through 165. The result is **zero passing subsequences** even before the stronger 12 parity checks or the final height-two XOR.

Independent explicit deletion at the old top three sizes agrees with Euclid's 107168,2646,32 distinct oriented words. Matched-path call counts for the dominating-bank search, from size 165 down to 145, are
```
50,459,2140,7488,20021,43509,80404,131348,196065,279993,398643,566821,786313,1046295,1344583,1688834,2073581,2490833,2955882,3497046,4155679
```
The sums may count overlapping dominating components, which does not affect zero versus nonzero. To replay, load `A=sweep(61,145).A` from the pinned Neményi certificate and use:
```js
function count(n){
 let candidates=0,legal=0,hot=0,nodes=0,first=null;
 const P=new Int16Array(n);
 for(const x of A){const len=x.length;if(len<n)continue;candidates++;const col=x.map(v=>(v>>1)&1);
 const next=x.map((v,i)=>{let j=i+1;while(j<len&&x[j]-v<=12)j++;return j});
 function evalLeaf(){legal++;let a=Array.from(P.slice(1),(j,i)=>(x[j]-x[P[i]])/2);for(let k=a.length-1;k>0;k--)for(let j=0;j<k;j++)a[j]=Math.abs(a[j+1]-a[j]);if(a[0]===2){hot++;first??=Array.from(P,i=>x[i]-x[P[0]]);}}
 function tail(k,j){if(k===n){evalLeaf();return}for(let v=j+1;v<next[j]&&v<=len-n+k;v++)if(col[v]===col[P[k-128]]){P[k]=v;tail(k+1,v)}}
 let s2,flip;
 function rec(k,i,j){nodes++;if(k===64){if(x[s2]-x[i]<=12)tail(128,j);return;}
  for(let u=i+1;u<next[i]&&u<=s2-64+k;u++){
   P[k]=u;for(let v=j+1;v<next[j]&&v<=len-n+64+k;v++)if((col[u]^col[v])===flip){P[64+k]=v;rec(k+1,u,v);}
  }
 }
 for(let s1=0;s1<=len-n;s1++)for(s2=s1+64;s2<=len-n+64;s2++){P[0]=s1;P[64]=s2;flip=col[s1]^col[s2];rec(1,s1,s2);}
 }
 return {n,candidates,legal,hot,nodes,first};
}
for(let n=165;n>=145;n--) if(count(n).legal!==0)throw Error(n);
```
The certificate concerns cones with at least 145 prime sites (depth at least 143) under a fixed gap cap. It establishes neither binary cooling at smaller depths nor a gap bound.
