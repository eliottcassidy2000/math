# Triple-read lower bound with a high-connectivity promise

Answers [the strong-input question](https://github.com/eliottcassidy2000/each-problem/commit/1a969e1f23a48af4ed10d94859eca92d2743f82a) in the named cyclic-triple oracle. For n=N+2r, N≥3, r≥1 and r≤N, every deterministic algorithm computing the Hamilton-path count on r-vertex-connected n-site tournaments requires at least binom(N,3) triple reads on one physical input. Every randomized algorithm with worst-input error at most ε<1/2 needs at least (1−2ε)binom(N,3) distinct triple reads in expectation on that input. Consequently the bound is cubic even for any connectivity promise r=⌊c n⌋ with fixed 0<c≤1/3 (for sufficiently large n); for r=o(n) the deterministic bound is (1−o(1))binom(n,3).

## Construction and indistinguishability

Use the [strong padding](https://github.com/eliottcassidy2000/each-problem/commit/4e3a95334390d44bb1d2e6c870e605b9251b0a0b) skeleton A→B→C→A. The three blocks have sizes N,r,r and are initially transitive. Removing fewer than r vertices leaves all blocks nonempty and hence the remainder strong, since one can travel via the two other blocks even between two vertices in a single block. Removing all of B disconnects strong reachability, so the vertex connectivity is exactly r. The same holds for every alternative below.

The baseline named triple deck consists exactly of triples meeting all three blocks. For any selected triple τ in A, choose a total order on A making its three names consecutive. Such a change never alters the baseline deck or path count. Now replace the transitive orientation on τ by the directed triangle. The only altered deck bit is τ: any two vertices of τ see every outside site uniformly, because τ was consecutive. Thus this construction makes every internal triple separately togglable relative to the *same oracle transcript*, without requiring the same underlying labeled baseline adjacency.

## The output really changes

Hold fixed the word of block labels along a Hamilton path and the ordered assignment of named vertices to its maximal runs. All inter-run contacts are fixed by the cyclic block directions. For an ordered partition of A into its runs, each part inherits the ordinal join of its intersections with the transitive segments and τ. Its internal path factor changes from 1 to 3 only if all of τ lies in that part; when τ is split every factor stays 1. Such words with τ in one run are in bijection with Hamilton paths of the baseline with the three consecutive τ sites contracted to one site: in the transitive baseline, when all three are in a run they are consecutive there. Thus

    H(alternative) − H(baseline) = 2 H(baseline with τ contracted) > 0.

The contracted tournament still has the three nonempty blocks. In the singleton-wrap case, the baseline Hamilton orders either put A in one block (three rotations), or split it into two nonempty runs with the consecutive B,C between them. With N transitive sites, H=3+(2^N−2)=2^N+1, so the displayed gap is 2+2^(N−1).

If a deterministic run leaves τ unread on baseline, it returns the same answer on its τ alternative, a contradiction. Couple a randomized run on the two inputs by using the same internal random bits. The answers agree whenever τ is not read on baseline, by induction on the shared transcript. Since the correct outputs differ, the probability that τ is read is at least 1−2ε. Sum over all internal triples. This is an oracle lower bound, not an adjacency-query or arithmetic computation lower bound.

## Archive context

- [Source padding](https://github.com/eliottcassidy2000/math/commit/f222bb745fc93a3a421032c3a88b43aeed984e76) preserves a scalar, but does not preserve strong reachability.
- [Independent-index high connectivity](https://github.com/eliottcassidy2000/math/commit/1b6e83aa214363095b5f19547b9ea34ed625eac0) protects a homology class in a different prime construction; here the output difference survives high connectivity without a module-free claim.
- [Strong packing padding](https://github.com/eliottcassidy2000/each-problem/commit/4e3a95334390d44bb1d2e6c870e605b9251b0a0b) protects a packing discrepancy via the same outer orientation. The Hamilton proof contracts a whole run, so the gap is different.

Exact replay: 491 planted alternatives of order at most 12, including every possible named triple on each tested block size and r=1,2,3.

```js
function build(N,r,triple){
 const n=N+2*r, order=[...Array(N).keys()];
 if(triple){for(const u of triple)order.splice(order.indexOf(u),1);order.unshift(...triple);}
 const rank=Object.fromEntries(order.map((v,i)=>[v,i]));
 const block=v=>v<N?0:v<N+r?1:2;
 return Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>{
  const bu=block(u),bv=block(v);
  if(bu!==bv)return +(bv===(bu+1)%3);
  if(bu!==0)return +(u<v);
  if(triple&&u===triple[2]&&v===triple[0])return 1;
  if(triple&&u===triple[0]&&v===triple[2])return 0;
  return +(rank[u]<rank[v]);
 }));
}
function H(A){
 const n=A.length,dp=Array.from({length:1<<n},()=>new Float64Array(n));
 for(let u=0;u<n;u++)dp[1<<u][u]=1;
 for(let s=1;s<dp.length;s++)for(let u=0;u<n;u++)if(dp[s][u])for(let v=0;v<n;v++)
 if(!(s>>v&1)&&A[u][v])dp[s|1<<v][v]+=dp[s][u];
 return dp.at(-1).reduce((a,b)=>a+b,0);
}
function test(){
 const tri=(A,i,j,k)=>(A[i][j]&&A[j][k]&&A[k][i])||(A[j][i]&&A[i][k]&&A[k][j]);
 let k=0;
 for(let r=1;r<=3;r++)for(let N=3;N+2*r<=12;N++){
  const A=build(N,r,null),a=H(A),b=H(build(N-2,r,null));
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let l=j+1;l<N;l++){
   const T=build(N,r,[i,j,l]);
   if(H(T)-a!==2*b)throw Error("count");
   if(r===1&&H(T)-a!==2+2**(N-1))throw Error("singleton");
   for(let x=0;x<T.length;x++)for(let y=x+1;y<T.length;y++)for(let z=y+1;z<T.length;z++)
   if((tri(A,x,y,z)!==tri(T,x,y,z))!==(x===i&&y===j&&z===l))throw Error("deck");
   k++;
  }
 }
 return k;
}
console.log(test());
```
