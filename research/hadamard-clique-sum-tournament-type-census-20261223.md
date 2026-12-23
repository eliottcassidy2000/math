# One clique polynomial contains the marked tournament census

Circular pass 21, 000183. The source's weighted partite clique-sum theorem (read intro and counting) is used here as a stated premise; no independent verification of its asymptotic proof. The following purely combinatorial reduction is exact.

Let T have n vertices. Write M=binom(k,2), index the unordered pairs of the ordered k slots by e=0,...,M-1. For distinct u,v define sign bit b(u,v)=1 if u->v and 0 otherwise. Between slot i and slot j>i set the symmetric inter-part weight to B^(2^e b(u,v)), or zero when u=v, with integer B=n^k+1. The k-partite clique sum equals
```
Z = sum_(injective ordered k-tuples u) B^(sum_e 2^e b(u_i,u_j)).
```
Each coefficient is at most n^k<B, so the base-B digits give the complete labelled induced tournament census exactly, with no carries. Although B and exponents depend on k, for fixed k the bit size is O_k(log n). Thus one weighted evaluation in Q, with exact modular arithmetic using the source's common-denominator device and modulus exceeding n^k B^(2^M-1), suffices. This assertion is not a uniform algorithm for k growing with n: the exponential in k² digit bank remains real.

For a fixed labelled pattern H, its coefficient is |Aut(H)| times the number of vertex subsets whose induced tournament is isomorphic to H. Every invariant of H can now be pooled: Hamilton-path count, its vertex-deleted multiset, score sequence, converse class, strong-component size, and their joint distribution. In particular this computes an exact finite Chan–Pak spectrum in an ambient tournament, not global realization of odd counts.

## The six-bit quotient
Fix slot 0. For each tuple, switch at exactly the nonroot vertices to which the root loses. The root becomes a source. The other binom(k-1,2) edges constitute a normalized pattern. Conversely the normalized pattern and the k-1 original root signs recover every raw bit (invert the same cut switch). Thus the full k=5 census factors into a rectangular 64 x 16 bank, with genuinely distinct labelled addresses. Marginalizing the row gives the root-switch quotient; marginalizing the column loses the cut labels. The 64 is a labelled switch quotient, and is not asserted identical to the existing unrooted metagraph tilings. One can instead retain the root-sign column only for histogram buckets whose invariant is not constant under switching. The exact sufficient row-wise summary for any statistic F is the partition of the 16 columns by F; its minimal alphabet on that row has the number of distinct F-values. This is information preservation on demand, rather than reconstructing all raw patterns.

## Exact experiment
For each of the 64 root-normalized patterns, enumerate sixteen cuts and count Hamilton paths by subset DP. The histogram of the number of distinct path counts per row is computed by the short replay below. It gives a concrete mixed-direction witness: switching-invariant quotient by itself does not suffice for Chan–Pak counts.
```js
const pair=[];for(let i=1;i<5;i++)for(let j=i+1;j<5;j++)pair.push([i,j]);
let hist={},example=null;
for(let x=0;x<64;x++){
 let base=Array.from({length:5},()=>Array(5).fill(0));
 for(let j=1;j<5;j++)base[0][j]=1;
 pair.forEach(([i,j],r)=>{base[i][j]=(x>>r)&1;base[j][i]=1-base[i][j]});
 const vals=[];
 for(let y=0;y<16;y++){
  const s=[0,...Array.from({length:4},(_,i)=>(y>>i)&1)];
  const dp=Array.from({length:32},()=>Array(5).fill(0));
  for(let i=0;i<5;i++)dp[1<<i][i]=1;
  for(let a=1;a<32;a++)for(let i=0;i<5;i++)if(dp[a][i])
   for(let j=0;j<5;j++)if(!(a>>j&1)&&(base[i][j]^s[i]^s[j]))dp[a|1<<j][j]+=dp[a][i];
  vals.push(dp[31].reduce((a,b)=>a+b,0));
 }
 const d=new Set(vals).size;hist[d]=(hist[d]||0)+1;
 if(!example||d>example.d)example={x,d,vals};
}
console.log(hist,example);
```
Replay result: 24 rows have exactly four distinct path counts; 40 have exactly five. Hence the joint (normalized row, path count) alphabet is 24*4+40*5=296, requiring nine fixed bits rather than ten. Conditional on the already known row, precisely 24 rows need two bits and 40 need three, averaging 2.625 bits under uniform rows. Example row x=2 has paths [3,5,5,5,5,5,5,3,15,13,13,9,13,9,9,3]. No row is switch-invariant.

Archive roots: book-page clique transversals (retain only obstruction buckets), contact-excess clique-mark rank (named witnesses distinguish a joint failure), cycle-product biclique torus tilings (exact rectangular register versus quotient). Shannon's q-ary additive minimum-discrepancy flat is another example where one named coordinate fiber, not the global count, is the sufficient signal.
