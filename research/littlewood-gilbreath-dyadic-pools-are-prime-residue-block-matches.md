# Actual-prime dyadic audit pools are residue-block matches

In [Weil's aligned terminal parity law](https://github.com/eliottcassidy2000/math/blob/c22bc8fd43e4e3ac482d6ca9c987a1d9184fd14f/research/weil-gilbreath-terminal-fringe-biased-dyadic-law.md), the last K parity bits come from K pools on disjoint low addresses. For actual consecutive half-gaps there is an additional deterministic identity: the pools are the differences of K+1 *pooled prime residues*. This removes the need to model the pooled bits as independent.

Write q_i=(p_i−1)/2 mod 2 for the mod-4 bit of the i-th odd prime. Then the parity x_i of the half-gap is q_i XOR q_(i+1). For aligned length mK with K a power of two let J be the submasks of m−1. In right-oriented coordinates put E_j= XOR_(h∈J) q_(hK+j). Each input pool to the short Pascal transform is U_j=E_j XOR E_(j+1), with j=0,…,K−1. The terminal parity block vanishes iff E is constant. This holds for arbitrary tapes of odd integers as well; it is an identity, not a distribution statement.

In the two-block phase m=1+2^s let D=K·2^s. Now E_j=q_j XOR q_(D+j). So the terminal block is zero precisely when the two named blocks of K+1 mod-4 residues agree in every position, or are complementary in every position. The two events are different; keep their counts separate. Reversing the coordinates for right fringe versus left-to-right rank changes neither count.

## Consecutive primes through 30 million

For K=8, slide over all possible starts for each named rank separation. The last column predicts the zero count by drawing two gap-parity words independently from their exact empirical marginals at that separation. It keeps all eight within-block dependencies, but destroys the coupling of corresponding ranked blocks.

| D | number of starts | equal residue blocks | complementary blocks | expected combined from independent observed words |
|---:|---:|---:|---:|---:|
| 8 | 1,857,842 | 4,120 | 4,418 | 8,177.33 |
| 16 | 1,857,834 | 3,953 | 4,147 | 8,177.29 |
| 64 | 1,857,786 | 4,283 | 3,959 | 8,177.02 |
| 1,024 | 1,856,826 | 3,925 | 3,787 | 8,172.32 |
| 8,192 | 1,849,658 | 3,921 | 4,117 | 8,139.48 |
| 524,288 | 1,333,562 | 3,257 | 2,984 | 5,862.92 |

Over the ten tested dyadic separations, the empirical law of the XOR of the two gap-parity words is 0.01637–0.01786 in total variation from uniform and 0.00391–0.00584 from the product-of-observed-words XOR control. Applying the final Pascal transform leaves both TV comparisons unchanged. These overlapping starts are not independent replicates; the table is a finite census and makes no significance or asymptotic claim.

[The consecutive-residue work of Lemke Oliver and Soundararajan](https://arxiv.org/abs/1603.03720) supplies context for using observed consecutive words rather than equidistribution of individual prime residues. The ranked two-block equality/opposition test here additionally requires separated correlations and is not implied by their marginal pattern conjectures. Neither this identity nor the finite census establishes a uniform bound for the true prime audit.

## Exact-count replay

```js

function audit(N){
 const sieve=new Uint8Array(N+1),p=[];
 for(let i=2;i<=N;i++)if(!sieve[i]){p.push(i);for(let j=i*i;j<=N;j+=i)sieve[j]=1;}
 const signs=Uint8Array.from(p.slice(1),x=>(x>>1)&1);
 const G=new Uint8Array(signs.length-1);
 let g0=0;for(let i=0;i<G.length;i++){G[i]=signs[i]^signs[i+1];g0+=G[i]===0;}
 const K=8,S=1<<K, words=new Uint8Array(G.length-K+1);let v=0;
 for(let j=0;j<K;j++)v|=G[j]<<j;
 for(let j=0;j<words.length;j++){words[j]=v;if(j+1<words.length)v=v>>1|G[j+K]<<(K-1);}
 const out=[];
 for(const D of [8,16,32,64,128,256,1024,8192,65536,524288]){
  const A=new Int32Array(S),B=new Int32Array(S),C=new Int32Array(S);
  let same=0,opp=0;const m=words.length-D;
  for(let i=0;i<m;i++){
   const x=words[i],y=words[i+D];A[x]++;B[y]++;C[x^y]++;
   if(x===y){if(signs[i]===signs[i+D])same++;else opp++;}
  }
  const U=new Float64Array(S);for(let x=0;x<S;x++)for(let y=0;y<S;y++)U[x^y]+=A[x]*B[y];
  let emp=0,unif=0;for(let j=0;j<S;j++){emp+=Math.abs(C[j]/m-U[j]/m/m)/2;unif+=Math.abs(C[j]/m-1/S)/2;}
  out.push({D,m,same,opp,prod0:U[0]/m,emp,unif});
 }
 return {g0,G:G.length,out};
}
const z=audit(30000000);
const want=[[4120,4418],[3953,4147],[4080,4254],[4283,3959],[4118,4139],
 [4057,4243],[3925,3787],[3921,4117],[3901,3860],[3257,2984]];
if(JSON.stringify(z.out.map(x=>[x.same,x.opp]))!==JSON.stringify(want))throw Error(JSON.stringify(z));
```
