# Fixed prime-residue reads above the close-prime aperture

Continue the [adaptive separating-factor law](https://github.com/eliottcassidy2000/math/blob/364314d363403befea4e07314433718cdfebff0e/research/gilbreath-prime-residue-adaptive-separating-factor-all-multiples.md) and the [fault multiplicity criterion](https://github.com/eliottcassidy2000/math/blob/048c100f0063a97381c8cf3d4a85778de2e4b308/research/ramanujan-gilbreath-prime-residue-fault-multiplicity.md). This note allows fixed banks to use a modulus divisible by more than one safe prime. The input is still a prime candidate, not the next consecutive prime.

Let S be the finite safe prime set, M its product, and q=2e+s+1 for e bad reports and s erasures. Every safe prime must appear in at least q distinct reported moduli, and this suffices. Necessity: omit all reports divisible by a given safe prime a; an arbitrarily large unsafe prime agrees with a on the remaining reports by Dirichlet. If there were at most q−1 omitted reports then the two words cannot be distinguished with the stated faults. Sufficiency: any unsafe prime differs from a at every report whose modulus is a multiple of a, and decision only distinguishes safe from unsafe.

## Exactly one extra read: a product partition

With q+1 fixed reads a prime may be omitted from at most one modulus. Partition S into q+1 omission groups S_i (empty allowed), and write M_i for each group product. If E groups are empty, the smallest maximum modulus attached to this partition is

    max( E·M, max_{i:S_i nonempty} M/M_i ).

For an empty group use distinct full multiples M,...,EM. For each nonempty group M/M_i is already a distinct proper divisor. If all primes are omitted from one reading, it may use modulus 1 (or any unused harmless small modulus); this does not change the optimum. A prime present in all readings can be assigned to an arbitrary omission group in the lower-bound partition, which cannot increase the displayed bound. This proves the exact optimum upon minimizing over partitions. For at least q+1 safe primes an optimum has no empty groups and reduces to maximizing the smallest omission-group product.

At root **263** the ten safe primes are 269,271,277,281,283,293,307,311,313,317. For q=3 there is a four-read fixed bank of minimum cap **45800101693029355471**. Its omission groups are {269,271,277}, {281,283,293}, {307,317}, {311,313}. For the lower bound, a group of one prime is too small, and with ten primes at least two groups have size two if all groups have size at least two. To maximize the smaller of the two pair products one may use the largest four primes and pair the extremes. This gives 307·317=97,319, below the other product 311·313=97,343. The remaining six primes can be split into two triples greatly exceeding that minimum. In contrast four adaptive reads suffice at **1,585** by the separating-factor result. The two banks decide the same prime-candidate predicate; they pay drastically different largest moduli.

## Pair-only aperture: a graph with degree capacity q

Suppose C is below the least product of three distinct safe primes, and the q single-prime multiples a,2a,…,qa fit for every a and bear no other safe prime. Make a graph of distinct prime pairs ab≤C, with edge multiplicity floor(C/(ab)). In this aperture, that multiplicity is exactly the number of legal moduli bearing that pair. Write b_q for the largest number of edges (counting multiplicity) in a selected subgraph of degrees at most q. Then the exact minimum number of fixed reads is

    q|S| − b_q.

To see this, retain the pair readings and top up each deficient vertex with singles. If a vertex has degree exceeding q, delete any edge incident to it; the other vertex can need at most one new single, so the cost does not increase. After these deletions, each edge saves one report against an all-single bank. Conversely, pair moduli for distinct pairs cannot coincide in this aperture and available singles cannot coincide with any pair modulus, so every degree-bounded subgraph achieves its proposed cost. This is an exact structural reduction; adaptive decisions need not follow this graph.

At root 263 before the first pair product 72,899, at admissible caps ≥951, the fixed cost is 30. The threshold for **15 fixed reads** is **88,013**, where a 3-factor first appears. Selected intermediate thresholds and the full change list are below. Throughout this displayed table each edge multiplicity is one.

```
72899 : 29
74513 : 28
75067 : 27
75589 : 26
76151 : 25
76693 : 24
77837 : 23
78817 : 22
81161 : 21
83197 : 20
84197 : 19
84823 : 18
86267 : 17
86881 : 16
88013 : 15
```

## Exact pair replay

```js
const S=[269,271,277,281,283,293,307,311,313,317];
function maxPairs(C){
 const M=new Map();
 function go(i,l){
  if(i<=0)return 0;
  const key=[i,...l.slice(0,i+1)].join(",");if(M.has(key))return M.get(key);
  const V=[];for(let j=0;j<i;j++)if(l[j]&&S[j]*S[i]<=C)V.push(j);
  let m=0;
  function choose(k,c){
   if(k===V.length||c===l[i]){m=Math.max(m,c+go(i-1,l));return;}
   const j=V[k];choose(k+1,c);l[j]--;choose(k+1,c+1);l[j]++;
  }
  choose(0,0);M.set(key,m);return m;
 }
 return go(S.length-1,Array(S.length).fill(3));
}
const caps=[...new Set(S.flatMap((p,i)=>S.slice(i+1).map(q=>p*q)))].sort((a,b)=>a-b);
let old=30;for(const c of caps){const n=30-maxPairs(c);if(n<old)console.log(c,n);old=n;}
if(maxPairs(88012)!==14||maxPairs(88013)!==15)throw Error("15-read threshold");
```

The two reductions fit the [named-source atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/local-checks-two-charts-for-fault-addresses.md): the first partitions what can be *omitted*, the second matches which primes can *share* a report. Compare the [residue-tree erasure bank](https://github.com/eliottcassidy2000/math/blob/87fb770a6b474d9b9aa4293ab26a085c489d464b/research/gilbreath-newton-swap-erasure-residue-tree-even-compactness.md) and the [private-site CRT phase exchange](https://github.com/eliottcassidy2000/math/blob/930e7f7706ec639eb8803b2b0dc977d92830e10b/research/gilbreath-one-tie-crt-cover-phase-rigidity.md): all three price named shared resources rather than only the lcm or the nominal number of reads.
