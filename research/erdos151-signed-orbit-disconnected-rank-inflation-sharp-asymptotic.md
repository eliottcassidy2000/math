# Disconnected permutation interfaces have a larger sharp global rank inflation

**Theorem.** In the signed orbit-mass model, allow arbitrarily many connected components, each independently normalized to mass one. Rank cost is the sum of supported orbit sizes over all components. If at every prime p the minimum rank of a p-adic signed witness is ≤R, the sharp worst-case global integral rank is

    (4/(3√3)+o(1)) R^(3/2)/√log R.

This strictly exceeds the peer one-component R log R/loglog R law. It is a theorem about the permutation-return signed model, not a proof of Erdős #151 or a statement that all of its actual interfaces are permutation systems.

## Proof: upper bound

For component i, let a_i be the smallest orbit size. At any prime p the cheapest normalized mass-one support is a single orbit of size prime to p: if every supported orbit size is divisible by p then the mass cannot be a unit; conversely a unit-size orbit can carry inverse-size mass. Write b_(i,p) for the smallest size prime to p. Set A=Σ_i a_i≤R and B=R−A. The hypothesis is exactly

    Σ_i (b_(i,p)−a_i) ≤ B for all p.

Over Z, in each component choose the orbit a_i plus one orbit b_(i,p) for each distinct prime p dividing a_i. Their sizes have gcd1, hence they admit integral signed mass one by Bézout. Counting repeated choices separately only increases the upper bound. Total integral cost is at most

    A + Σ_i a_i ω(a_i) + Σ_{p dividing some a_i} Σ_{i:p|a_i}(b_(i,p)−a_i)
    ≤ A(1+log₂ A)+B·K,

where K is the number of distinct primes occurring in the a_i. Since the sum of distinct prime divisors of any positive integer is at most that integer (for a singleton obvious, and product≥sum for distinct primes by induction), the sum of the first K primes is at most A.

By the prime number theorem, the sum of the first K primes is asymptotic to K² log K/2. Hence K≤(2+o(1))√(A/log A) as A→∞. The first upper term is o(R^(3/2)/√log R). If A/R has a subsequential limit a>0 then

    B·K ≤ (2(1−a)√a+o(1)) R^(3/2)/√log R.

If A/R→0 the bound is o of the same scale, by splitting at A≤εR and letting ε↓0 (the prime-sum inverse is increasing). The maximizing a is 1/3, attained by differentiating (1−a)√a or squaring. The constant is 4/(3√3).

## Matching construction

Let p₁,...,p_K be the first K primes with maximal K such that A=Σp_i≤R/3. Then A~R/3 and K~2√(R/(3 log R)). Put B=R−A. Component i has exactly two orbits, of sizes p_i and b_i, where b_i is the largest integer ≤B+p_i not divisible by p_i. Thus b_i≥B+p_i−1. Both sizes exceed one for large R; they are coprime.

At prime p_i only that component must pay b_i; every other component can use its own p_j. At any other prime all the p_j work. Therefore all local costs are ≤A−p_i+b_i≤R. But neither single orbit admits integral mass one, so BOTH orbits are indispensable in every component. The exact global minimum is

    Σ_i(p_i+b_i) ≥ K B+2A−K
                 = (4/(3√3)+o(1))R^(3/2)/√log R.

All components are concretely realizable by triangle permutation constraints with a return permutation having exactly the two prescribed cycle lengths; disjoint triangles keep the components independent. This also shows why pooling components before calculating a common gcd would give the wrong resource bound.

## Exact finite one-component audit (complementary result)

A minimal gcd-one family of k sizes≤R has k distinct private primes p_i, with every size b_i divisible by P/p_i but not by p_i (P=∏p_i). Necessarily the largest product P/p_min≤R. The smallest possible such product is 3·5···p_k, not the usual first-(k−1)-prime primorial. The threshold is sharp by setting all b_i=P/p_i. This gives the exact maximum number of indispensable orbits.

For each feasible prime set, independently enumerate its possible multiples b_i≤R with p_i∤b_i; retain tuples whose gcd is one. Such family is automatically inclusion-minimal because each p_i divides every other member. Taking the maximal sum over these sets is exactly the one-component extremum: any locally feasible system contains a minimal gcd-one support of small sizes; conversely take only those sizes. For k=2 the maximum is 2R−1. Branch-and-bound exact enumeration for k≥3 gives:

```
R   worst global rank   attaining sizes
10   19   10,9
20   53   15,20,18
30   79   21,28,30
50   143   45,50,48
75   217   75,70,72
100   283   99,88,96
105   349   105,70,84,90
120   379   105,70,84,120
150   521   105,140,126,150
200   661   195,130,156,180
250   823   165,220,198,240
300   1003   285,190,228,300
400   1433   315,350,378,390
500   1877   495,440,462,480
750   2899   735,700,714,750
1000   3881   945,980,966,990
1500   6101   1155,770,1386,1320,1470
2000   8663   1365,1820,1638,1950,1890
```

In particular at R=100 the sharp worst value is 283 (99,88,96), exceeding the peer example 271; their pair gcds are 11,3,8 and the triple gcd is one. This is still the one-component model, whereas the main theorem concerns the substantially larger disconnected extremum.

## Structural connections

* [Erdős25 gcd-orbit harmonic bound](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/05-knowledge/results/erdos25_settled_gcd_orbit_harmonic_bound_erdos_20261211.md): record the actual prime-owner budget; a separate prime observer can lose the entire common support.
* [THM-3224 orbit Bernoulli gcd carry and owner Hodge splitting](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/01-canon/theorems/THM-3224-complete-lrc-orbit-bernoulli-gcd-carry-and-owner-hodge-splitting.md): splitting into independent owner components changes the combinatorial aggregation rule, here from one gcd family to many independently normalized families.
* [Predecessor prime-shape census](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/04-computation/experiments/predecessor_prime_shapes_20261014b.py): the prime-sum inverse, rather than the prime-product inverse, becomes the extremal scale.
* [Peer permutation-return signed mass ideal](https://github.com/eliottcassidy2000/math/commit/6450d0edd48357e4548783e6480cc938f19cf54f) identifies gcd feasibility in a connected component; the new theorem prices the direct sum of components when local budgets are measured together, not separately.

The resource lower bound is purely signed integral and genuinely local-to-global. It neither constructs a graph violating Erdős #151 nor assumes that signed feasibility implies a two-color selector.

Exact finite replay for the one-component table (JavaScript):
```js
function solve(R){
 let primes=[];for(let p=2;p<=R;p++)if(primes.every(q=>q*q>p||p%q))primes.push(p);
 function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
 let best=2*R-1,who=[R,R-1];
 function evaluate(ps,P){
  let opts=ps.map(p=>{let b=P/p,out=[];for(let t=Math.floor(R/b);t>=1;t--)if(t%p)out.push(t*b);return out});
  if(opts.some(a=>!a.length))return;
  let suffix=Array(opts.length+1).fill(0);for(let i=opts.length-1;i>=0;i--)suffix[i]=suffix[i+1]+opts[i][0];
  function dfs(i,sum,g,sel){if(sum+suffix[i]<=best)return;
   if(i===opts.length){if(g===1){best=sum;who=[...sel]}return}
   for(let x of opts[i]){if(sum+x+suffix[i+1]<=best)break;dfs(i+1,sum+x,gcd(g,x),[...sel,x])}
  }dfs(0,0,0,[]);
 }
 function rec(ps,P,start){if(ps.length>=3)evaluate(ps,P);
  for(let i=start;i<primes.length;i++){let p=primes[i],p1=ps[0]??p;
   if(P*p/p1>R)break;rec([...ps,p],P*p,i+1)}
 }rec([],1,0);return {R,best,who};
}
console.log([10,20,30,50,75,100,105,120,150,200,250,300,400,500,750,1000,1500,2000].map(solve));
```
This recursion prunes only when the largest feasible retained-prime product exceeds R, or the sum of largest remaining sizes cannot improve the current exact maximum.
