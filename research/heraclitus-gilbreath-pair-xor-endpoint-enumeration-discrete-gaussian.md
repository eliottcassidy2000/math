# How many optimal Gilbreath pair banks are there at the balanced endpoints?

Use the [two endpoint optimizer classifications](https://github.com/eliottcassidy2000/math/blob/7bc6d7ef3fe34f1fbf4638fe344d3a2afd28df91/research/gilbreath-balanced-pair-xor-two-endpoint-all-optimizers.md). The two shores are named, each has even size s, and the mixed cut demand is 4s−4−t. Count **labelled** banks, so shore-preserving relabelings are not identified. The exact counts and limiting distributions are quite different at t=s−2 and t=s−1.

## Exact counting

Write G(d) for the number of labelled simple graphs of a prescribed degree vector. For an exceptional bank with maxima α,β (α+β=t+2), the omitted cross block uses β vertices of shore A and α of shore B. The remaining graph has size s−β on A and s−α on B; their degrees are α−2 and β−2. Thus that profile contributes exactly

    binom(s,β) binom(s,α) G((α−2)^(s−β), (β−2)^(s−α)).

Degrees with zero multiplicity are ignored. At t=s−2, add the regular-shore contributions G(j^s,(s−2−j)^s) for 0≤j≤s−2. The two kinds are disjoint and the high-vertex labels are uniquely recovered from a bank, so no orbit divisors are needed.

At **t=s−1**, the number of optimizers without any cross omission *outside the compulsory block* is exactly binom(2s,s+1). Indeed each leftover shore then has degree one less than its size, so disjoint cliques give the single leftover graph with no cross edges. Sum the two block-label choices by Vandermonde. This count is much smaller than the number of optimizers with arbitrary leftovers.

| s | Regular at t=s−2 | Exceptional at t=s−2 | All at t=s−1 | No leftover cross edge at t=s−1 |
|---:|---:|---:|---:|---:|
| 2 | 1 | 0 | 4 | 4 |
| 4 | 111 | 36 | 56 | 56 |
| 6 | 37926715 | 7350 | 4392 | 792 |
| 8 | 55371968146941859 | 21566860 | 4401840 | 11440 |
| 10 | 397433485190868562554831345726 | 902356529130 | 56515552760 | 167960 |

For s=4 the two totals 147 and 56 were independently checked by enumerating the four- and seven-edge omission graphs and testing all mixed cuts directly. Thus at the literal width-11 setting the first extra-omission rung has 56 optimal fixed banks, not just one example.

## Two discrete Gaussians as s grows

Take a uniformly chosen optimal labelled bank with even s→∞.

* At **t=s−2**, regular-shore banks have probability tending to 1. The exceptional fraction has base-two logarithm −(2H₂(1/4)−1/2)s²+O(s log s), where H₂ is binary entropy. If the omitted degrees on the shores are (s−2)/2+j and (s−2)/2−j, then signed j converges to the discrete law on Z with weights **exp(−8j²/3)**. Equal degrees have limiting probability about **87.80%**.
* At **t=s−1**, all banks have the cross block. Its signed imbalance δ=α−β converges to the law on odd integers with weights **exp(−δ²/2)**. In particular the side sizes differ by one with limiting probability about **98.20%**. Almost every bank has leftover cross edges, despite the simpler disjoint-clique construction attaining the optimum.

### Asymptotic proof

We use the uniform dense degree-count formula [McKay–Wormald, Theorem 2](https://users.cecs.anu.edu.au/~bdm/papers/highdeg.pdf), with n the graph order, mean degree d, λ=d/(n−1), R=1/(2λ(1−λ)), and γ_k=Σ_i((d_i−d)/(n−1))^k. The Gaussian penalty in its logarithm is −R(n−R)γ₂. The other degree-dependent terms are bounded by O(γ₂²+n|γ₃|+nγ₄) when λ remains in a fixed compact subinterval of (0,1).

For the regular-shore case, n=2s and λ→1/4. The mean is fixed across j and the deviations are ±j; therefore −R(n−R)γ₂→−8j²/3 for each fixed j. The other centered terms vanish there. The counts for |j|≤n^(1/2+ε) are bounded relative to j=0 by C exp(−c j²) for a fixed small ε: the cubic and quartic remainder is o(j²) uniformly away from zero. Outside this zone use the independent-edge graph with mean λ, under which every graph at the prescribed total edge count has the same mass. The degree contrast between the shores is a sum of independently weighted edge indicators in [−2,2]. A contrast of 2sj has probability ≤exp(−c j²) by Hoeffding, while the j=0 degree event costs only exp(−O(n log n)) by the same dense formula. Thus the omitted far profiles have negligible total mass, justifying normalization of the pointwise limiting weights.

Counting all graphs with the required total edges gives regular-family entropy at most 2H₂(1/4)s²+O(s), and the central profile supplies a lower bound with an O(s log s) loss. The exceptional bank's leftover graph has s vertices, giving at most s²/2+O(s) bits including the label choices. The balanced exceptional α=β=s/2 profile attains s²/2−O(s log s) bits by the dense count. Subtracting these entropies proves the exceptional fraction.

For t=s−1 use n=s−1, a=α−1, b=β−1, δ=a−b, n=a+b. The mean degree is (n−2)/2+δ²/(2n); the deviations are bδ/n and −aδ/n. Hence γ₂=abδ²/(n(n−1)²), and the Gaussian penalty tends to −δ²/2 for fixed δ. The main mean-degree prefactor changes by o(1) in log from δ=1 for fixed δ, since λ=1/2+O(1/n); the binomial block-label ratio also tends to 1. In the uniform zone |δ|≤n^(1/2+ε) the mean-degree log variation is O(1+δ⁴/n²) and the other centered terms are o(δ²) away from zero, so the same Gaussian domination works. Beyond that zone, in the independent fair-edge graph, the difference of the two leftover degree sums has expectation δ(n−1)/2 whereas the required sequence gives δ(n−1); Hoeffding again contributes exp(−c δ²). The central degree event costs exp(−O(n log n)), and the high-block binomial weights never exceed their central value. This proves the claimed limiting normalization. Finally no-leftover-cross banks have only O(s) bits, versus s²/2−O(s log s) bits even in a single central profile.

## Exact recurrence replay

Choose the neighbors of one fixed vertex by degree class. For each allocation, multiply by the binomial label choices, remove the vertex, and decrement the chosen degrees. Memoization can sort the residual degree sequence because its labelled count is invariant under a permutation of the assigned degrees. This is counting, not merely testing graphicality.

~~~js
const M=new Map;
function bin(n,k){if(k<0||k>n)return 0n;let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n+1-j)/BigInt(j);return v;}
function count(D){
 D=D.filter(x=>x!==0).sort((a,b)=>b-a);if(!D.length)return 1n;
 if(D.some(x=>x<0)||D[0]>=D.length||D.reduce((a,b)=>a+b,0)%2)return 0n;
 const key=D.join(','); if(M.has(key))return M.get(key);
 const [d,...R]=D,G=[];for(const x of R){if(G.at(-1)?.[0]===x)G.at(-1)[1]++;else G.push([x,1]);}
 let z=0n;
 function choose(j,k,m,S){if(j===G.length){if(!k)z+=m*count(S);return;}
   const [x,n]=G[j],left=G.slice(j+1).reduce((s,a)=>s+a[1],0);
   for(let i=Math.max(0,k-left);i<=Math.min(n,k);i++)
    choose(j+1,k-i,m*bin(n,i),S.concat(Array(n-i).fill(x),Array(i).fill(x-1)));
 }
 choose(0,d,1n,[]);M.set(key,z);return z;
}
const dp=(a,d,b,e)=>Array(a).fill(d).concat(Array(b).fill(e));
const oddfact=n=>{let a=1n;for(let i=n;i>1;i-=2)a*=BigInt(i);return a;};
function endpoint(s,t,reg=true) {
 const T={exceptional:0n,withoutCross:0n,regular:0n,rows:[]};
 for(let a=1;a<=s;a++){
  const b=t+2-a;if(b<1||b>s)continue;
  const u=s-b,v=s-a;if((u&&a<2)||(v&&b<2))continue;
  const W=bin(s,a)*bin(s,b),N=count(dp(u,a-2,v,b-2));
  T.exceptional+=W*N;
  const C=t===s-1?1n:(u%2||v%2?0n:oddfact(u-1)*oddfact(v-1));
  T.withoutCross+=W*C;T.rows.push([a,b,W.toString(),N.toString()]);
 }
 if(reg&&t===s-2)for(let a=0;a<=t;a++)T.regular+=count(dp(s,a,s,t-a));
 return {...T,regular:T.regular.toString(),exceptional:T.exceptional.toString(),withoutCross:T.withoutCross.toString()};
}

console.log(endpoint(4,2),endpoint(4,3));
console.log(endpoint(8,6),endpoint(8,7));
~~~

These are fault-tolerant read-bank counts, not prime-window counts.
