
# Exact linear-time distance to Gilbreath's periodic parity-run code

The [parity-run code](https://github.com/eliottcassidy2000/math/blob/f711cecf059cd564b3326547a8eda526c07a7f6b/research/weil_gilbreath_parity_run_periodic_boolean_code_20261215.md) gives the permitted sign words for a prescribed parity c on a row d of iterated absolute half-gap differences. Put m=d+1, take P=2^r>m minimal, and use x_i=(p_i−1)/2 mod 2. Minimum distance *between* codewords does not give the distance *from an observed prime block*. Here the latter can be computed exactly in O(n+P) operations for any n-site weighted window, including partial periods, puncturing and repeated observations. It does not enumerate 2^m candidates.

## Proof

Lucas identifies binomial(j,h) mod 2 with the monomial indexed by mask h. Remove the forced term c binomial(j,m), by flipping the corresponding observed bits. Pool the cost pair for assigning zero or one at each P-address, summing all observations at that address (both costs zero when no observation). It remains to find a least-cost word in the span C_r(m) of masks h<m. Split at q=P/2, grouping identical lower addresses in the two halves.

* If m≤q, both halves are the same g in C_(r−1)(m). A pair of site costs (a,b), (c,d) reduces to (a+c,b+d).
* If m>q, the halves are (g,g+h), with g completely arbitrary and h∈C_(r−1)(m−q). For each lower address, minimize separately over g given that h bit. The reduced cost pair is (min(a+c,b+d),min(a+d,b+c)).
* The zero code uses only zero costs. A full code chooses the cheaper bit at each site.

Each step halves the number of addresses with just one recursive call. Backtracking recovers a closest word, and storing the number of choices tied for each local minimum gives the number of closest words by sum over ties and multiplication over independent choices. The formula assumes sitewise costs; it does not aggregate them before pairing the shared lower address. This is a literal parallel-versus-series elimination on a two-tap Boolean stencil, not a prediction about a generic random code.

## What the first 20,000 starts say

Sieve through 300,000 and take the first 20,000 starts on the consecutive odd-prime sequence (each length here fits past the last start). Minimum number of prime-sign edits over these starts:

| m | Window length n | Parity 0 | Parity 1 |
|---:|---:|---:|---:|
| 27 | 64 | 7 | 7 |
| 128 | 512 | 130 | 134 |
| 257 | 1024 | 287 | 288 |

These are exact finite minima; sign edits must not be interpreted as actual legal edits of consecutive primes. In particular neither the metric nor the raw period alone rules out rare integer cold runs, or determines their heights. The [sparse wheel splice barrier](https://github.com/eliottcassidy2000/math/blob/330e54cc4623886d52d0d33485cf38d725a75e41/research/gilbreath_sparse_wheel_splices_capped_gap_barrier_20261215.md) separates these finite statistics from pointwise prime arithmetic. A next test is joint decoding with a congruence or wheel cost that charges *physical* changes of the prime addresses, keeping state at the split instead of replacing it by two independent marginal costs.

## Replay (Node.js)

```javascript
function cost(C,m){
 if(!m)return C.reduce((s,c)=>s+c[0],0);
 if(m===C.length)return C.reduce((s,c)=>s+Math.min(...c),0);
 const q=C.length/2,D=[];
 for(let j=0;j<q;j++){const [a,b]=C[j],[c,d]=C[j+q];
   D.push(m<=q?[a+c,b+d]:[Math.min(a+c,b+d),Math.min(a+d,b+c)]);
 }
 return cost(D,m<=q?m:m-q);
}
function distance(x,m,c){
 let P=1;while(P<=m)P*=2;
 const C=Array.from({length:P},()=>[0,0]);
 x.forEach((b,j)=>{b^=(c&&((j&m)===m))?1:0;C[j%P][b^1]++;});
 return cost(C,m);
}
let checks=0;
for(let m=1;m<=7;m++) for(let c=0;c<=1;c++)for(let t=0;t<120;t++){
 const x=Array.from({length:1+t%19},(_,i)=>((i*i+t*11+i*t)%17)%2);
 let best=Infinity;
 for(let A=0;A<1<<m;A++){
  let d=0;for(let j=0;j<x.length;j++){let f=c*((j&m)===m);
   for(let h=0;h<m;h++)if((j&h)===h)f^=A>>h&1;d+=f!==x[j];}
  best=Math.min(best,d);
 }
 if(distance(x,m,c)!==best)throw Error([m,c,t]);checks++;
}
let x=[],N=300000,S=new Uint8Array(N+1);
for(let p=2;p<=N;p++)if(!S[p]){if(p>2)x.push(p>>1&1);for(let j=p*p;j<=N;j+=p)S[j]=1;}
console.log({checks});
for(const [m,n] of [[27,64],[128,512],[257,1024]]){
 let best=[n,n];for(let i=0;i<20000;i++)for(let c=0;c<2;c++)best[c]=Math.min(best[c],distance(x.slice(i,i+n),m,c));
 console.log({m,n,best});
}
```
