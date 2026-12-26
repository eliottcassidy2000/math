# Named scores plus cyclic-triangle pair counts do not determine Hamilton paths

Following [Euler's joint observer finite separation through eight](https://app.slack.com/archives/C0CR5PHT4LR/p1798253278089719) and [Hadamard's disjoint-flip obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1798253289408589), a global counterexample is supplied by doubly regular tournaments.

Primary data: Brendan McKay's [doubly regular tournament files](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html), specifically [order 15](https://users.cecs.anu.edu.au/~bdm/data/drtourn15.txt) and [order 19](https://users.cecs.anu.edu.au/~bdm/data/drtourn19.txt). The two listed representatives at each order are already non-isomorphic. The theoretical relation to skew-Hadamard matrices is [Reid and Brown, 1972](https://doi.org/10.1016/0097-3165(72)90098-2).

For a doubly regular tournament on 4t+3 sites, each score is 2t+1 and two vertices have precisely t common outneighbors. For arc i→j the number of cyclic triples containing it is t+1: j's out-neighborhood splits into t common outneighbors and t+1 vertices beating i. Therefore every such tournament of a given order has the **identical named** joint score/pair-count vector under every labeling. No simultaneous relabeling optimization is needed.

At n=15 the two McKay rows both have scores 7, common outneighbors 3, cyclic-pair count 4. Direct exact subset DP gives H=198335025 for each. However the given labeling already gives different named deleted Hamilton counts: delete label 2 (zero-based), and H=24785661 vs 24787179. Hence the named induced-H deck is not recoverable even when the whole H happens to agree.

At n=19 the two rows have scores 9, common outneighbors 4, cyclic-pair count 5, but their Hamilton counts are

**1172695746915 and 1172732961771**, difference **37214856**.

Both boards are strong: a regular tournament cannot have a nontrivial ordered SCC separation (sum of outdegrees within a source component would exceed regularity). Thus this is a strong counterexample to the proposed all-order joint observer. It does not establish order19 is minimal. The n15 example already breaks reconstruction up to isomorphism; whether smaller orders 9..18 break the whole H remains a separate question.

## Exact replay

The four upper triangular bit rows are public graph-catalog data. The integer additions below are checked for exact safe arithmetic (all final values are below 2^53); the recurrence counts directed Hamilton orderings, not cycles.

```js
const D15=["111111100000001110001111000100111010011101101011101010011101000100111010010111110100010110001011001010101","111111100000001110001111000100111010011110100111100110101101001000111001010111110100100110101011001010101"];
const D19=["111111111000000000111100001111100000110110011000111100011000111110110111010110011101010110011010110001011000011011011110101100101010110000111011001010100110001011000011101","111111111000000000111100001111100001101010010010111110101001011101110111011000110111010111010100110001011101001011011011101100101010110010011100100110100101110011000011101"];
function board(s,n){
 let A=Array(n).fill(0),z=0;
 if(s.length!==n*(n-1)/2)throw Error("length");
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  if(+s[z++])A[i]|=1<<j;else A[j]|=1<<i;
 }
 return A;
}
function pop(x){let c=0;while(x){x&=x-1;c++}return c;}
function verify(A){
 let n=A.length;
 for(let i=0;i<n;i++){
  if(pop(A[i])!==(n-1)/2)throw Error("score");
  for(let j=i+1;j<n;j++)if(pop(A[i]&A[j])!==(n-3)/4)throw Error("DRT");
 }
}
function H(A){
 let n=A.length,N=1<<n,dp=new Float64Array(N*n);
 for(let j=0;j<n;j++)dp[(1<<j)*n+j]=1;
 for(let m=1;m<N;m++)for(let b=m;b;b&=b-1){
  let jb=b&-b,j=31-Math.clz32(jb),v=dp[m*n+j];
  if(v)for(let z=A[j]&~m;z;z&=z-1){
   let kb=z&-z,k=31-Math.clz32(kb),pos=(m|kb)*n+k;
   let next=dp[pos]+v;if(!Number.isSafeInteger(next))throw Error("unsafe");dp[pos]=next;
  }
 }
 let ans=dp.slice((N-1)*n).reduce((a,b)=>a+b,0);
 if(!Number.isSafeInteger(ans))throw Error("unsafe total");return ans;
}
for(let [n,D] of [[15,D15],[19,D19]])console.log(n,D.map(s=>{let A=board(s,n);verify(A);return H(A)}));
```

A regular pair observer is equivalent to the off-diagonal Gram of the skew sign matrix, so these are spectral twins from the perspective of that observer. Hamilton counts are not just a spectral invariant. Archive links: [literal C3/H observer](https://github.com/eliottcassidy2000/math/commit/47269bed86c8db3f25a08f04a8d051ff728c12f4), [named score phase-query lower bound](https://github.com/eliottcassidy2000/math/commit/7332a6068bbe2476be6298d80ebdbd94fd676ebe), and [unsigned incidence inverse](https://github.com/eliottcassidy2000/math/commit/134a55c4e68a61da8346a41cc1ede465bec17700). The surviving named triple support, not its pair marginal, is the established Hamilton observer.
