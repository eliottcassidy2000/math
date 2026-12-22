# Full four- and five-slot prime simplices and exact two-unit adaptive read costs

Building on [Erdos's three-slot full actual-prime simplices](https://github.com/eliottcassidy2000/math/blob/45953a903d93000fd346304cdfe2baa6b5bdb01f/research/erdos-gilbreath-actual-three-gap-full-simplex-and-interval-budget.md), the following are complete larger actual consecutive-prime fibers with one hidden unit. The general [overlap simplex formula](https://github.com/eliottcassidy2000/math/blob/0877ff6ff50eb5d0ff0ffc6643d92f8ce2df2065/research/weil-gilbreath-periodic-overlap-simplex-and-parity-extinction.md) proves there are no additional positive integer candidates with the stated observations.

## 1. Four and five distinct apices on full actual simplices

Each listed family has K periodic classes, baseline b, integer q=Q/2, and L=len(b). At vertex j its half-gap tape is b_i+q[j=i mod K]. The baseline minima in each class are between 1 and q, so the hidden simplex has C=1. The family shares every overlapping K-gap sum, and all prime positions share the ordered residues modulo Q:

| K,L,Q | Base | Vertex starts in order | Apices in order |
|---|---|---|---|
| 4,4,60 | 2,1,3,14 | 3881887;5796247;4729687;3056227 | 20;16;18;38 |
| 4,5,12 | 9,2,3,4,2 | 277183;129919;48571;73999 | 9;3;1;5 |
| 5,6,30 | 3,5,10,2,1,2 | 448561;257791;2315161;3207361;1247761 | 3;2;1;5;0 |

Every family member is an actual consecutive-prime window, with EVERY intervening integer independently checked by trial division. For Q=60 and Q=12 the entire half-gap parity triangle is also identical across all vertices because q is even. The first family has full span 100 and common ordered residues (7,11,13,19,47) mod 60. The second has overlapping sums (24,17) and residues (7,1,5,11,7,11) mod 12. The third has overlapping sums (36,35) and residues (1,7,17,7,11,13,17) mod 30, but parity is not asserted identical there. Its five apex values are all distinct, including zero. Since these are full one-unit simplices, the fixed and adaptive apex-read counts are exactly 2 and 2 for the tetrahedral cases and 3 and 3 for the five-vertex case (cyclic interval reads). Fixed counts follow from [the generalized cut theorem](https://github.com/eliottcassidy2000/math/blob/52f7a4506e887b3dc394217d0703c04c8e2bf64c/research/weil-gilbreath-simplex-contiguous-span-fixed-budget-cut-law.md); adaptive counts come from the unit interval membership decision tree. These are interior-prime facts, not a leading prime-2 wall theorem.

## 2. Two hidden units: exact adaptive census through K=12

For C=2 on the full formal simplex, fixed noiseless span-read cost is K−max(1,floor(K/3)). To extend [Euclid's exact adaptive K=9,C=2 example](https://github.com/eliottcassidy2000/math/blob/aea67cf7d13284a3a11a2ca4bebfd8b266e3dc80/research/euclid-gilbreath-multiunit-simplex-interval-cut-fault-budgets.md), represent each occupancy as unordered pair (i,j), allowing i=j. A cyclic interval read has three outcomes. Because the total is known, every cyclic interval is equivalent to a nonwrapping interval or its complement; enumerate the unordered pairs of named boundaries. For any surviving state set A, the exact minimax recurrence is

    T(A)=0 if |A|=1, otherwise
       1+min_(q splits A) max_(v=0,1,2; A_v nonempty) T(A_v).

This is exact even for arbitrary adaptive strategies, since the worst-case depth of a rooted decision tree is one plus the maximum over its child problems. A query that does not split A cannot improve the optimum. The following table results from this recurrence, with no heuristic branch cutoff other than the elementary lower bound ceil(log_3 |A|) and a valid upper bound from binary searching the two ordered units.

| K | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| fixed | 1 | 2 | 3 | 4 | 4 | 5 | 6 | 6 | 7 | 8 | 8 |
| adaptive | 1 | 2 | 3 | 4 | 4 | 5 | 5 | 5 | 6 | 6 | 6 |

In particular K=12 saves **two** reads, not merely the one at K=9. The table is for whole occupancy recovery; the apex on a particular prime fiber may be easier to identify. No closed form for all K is claimed.

## Replay

```js
let cases=[
 [4,30,[2,1,3,14],[3881887,5796247,4729687,3056227],[20,16,18,38]],
 [4,6,[9,2,3,4,2],[277183,129919,48571,73999],[9,3,1,5]],
 [5,15,[3,5,10,2,1,2],[448561,257791,2315161,3207361,1247761],[3,2,1,5,0]]
];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
for(let [K,q,b,starts,aps] of cases){
 let S=null,R=null,P=null;
 for(let j=0;j<K;j++){
  let g=b.map((x,i)=>x+q*+(i%K===j)),p=[starts[j]];
  for(let x of g)p.push(p.at(-1)+2*x);
  let actual=[];for(let i=p[0];i<=p.at(-1);i++)if(prime(i))actual.push(i);
  if(actual.join()!=p.join())throw Error("adjacency");
  let a=[g];while(a.at(-1).length>1){let x=a.at(-1);a.push(x.slice(1).map((v,i)=>Math.abs(v-x[i])))}
  let s=Array.from({length:g.length-K+1},(_,i)=>g.slice(i,i+K).reduce((a,b)=>a+b,0)).join(),r=p.map(x=>x%(2*q)).join(),pp=a.flat().map(x=>x%2).join();
  if(a.at(-1)[0]!=aps[j]||S!==null&&s!==S||R!==null&&r!==R||q%2==0&&P!==null&&pp!==P)throw Error("marks");
  S=s;R=r;P=pp;
 }
}
function solve(K){
 let W=[];for(let i=0;i<K;i++)for(let j=i;j<K;j++)W.push([i,j]);
 let Q=[];
 for(let i=0;i<K;i++)for(let j=i+1;j<K;j++){
  let parts=[0n,0n,0n];W.forEach(([a,b],k)=>parts[+(i<=a&&a<j)+ +(i<=b&&b<j)]|=1n<<BigInt(k));Q.push(parts)
 }
 let M=new Map();
 function pop(x){let n=0;for(;x;x&=x-1n)n++;return n}
 function f(s){
  if((s&(s-1n))==0n)return 0;
  if(M.has(s))return M.get(s);
  let n0=1,t=pop(s);while(n0<t)n0*=3;
  let lower=0;while(n0>1){n0/=3;lower++}
  let best=2*Math.ceil(Math.log2(K))+1;
  let opts=Q.map(q=>q.map(p=>p&s).filter(x=>x)).filter(ps=>ps.length>1).sort((a,b)=>Math.max(...a.map(pop))-Math.max(...b.map(pop)));
  for(let p of opts){
   let n=0;for(let t of p.sort((a,b)=>pop(b)-pop(a))){n=Math.max(n,1+f(t));if(n>=best)break}
   if(n<best)best=n;if(best==lower)break;
  }
  M.set(s,best);return best;
 }
 return f((1n<<BigInt(W.length))-1n);
}
for(let K=2;K<=12;K++)if(solve(K)!=[1,2,3,4,4,5,5,5,6,6,6][K-2])throw Error("minimax "+K);
```

The K=12 calculation was run with 219821 memoized nonterminal states (including states reached while comparing suboptimal queries). It is much slower than the direct prime checks.

Three archive mechanisms:

- [Twin-sandwich 2,4,6,8 tetrahedral gate](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md): its four-state vertex split extends to five one-hot labels by adding a marked flag. Here the first tetrahedral and then four-simplex prime fibers are literal one-hot sets of all feasible words, with apex separating every vertex; no sieve flag is treated as primality.
- [Prime-cycle surfaces, support counts and Petersen](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/prime_cycle_surfaces_20261207/README.md): its five-label two-site supports form the Petersen graph by disjointness. At C=2 the state pairs are likewise marked support-two objects plus the diagonal doubles; discarding the diagonals would invalidate the decision tree.
- [Level-five converse cusps](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/level-five-converse-modular-cusps-and-volume-cutoffs.md): keeping named labels above an unlabelled quotient is essential. The modulus 60 example and the level-five modular index are not equated; the actual surviving prime-residue word and positions specify the physical comparison, not a numerical echo.

The next question is a complete actual four-slot C=2 fiber with several distinct apices, or an exact decision-tree recurrence for two units that goes beyond finite K.
