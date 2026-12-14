# Unoriented cycles give an exact tournament fiber tree and repair budget

Fix labels. The unsigned report keeps the triples that are directed cycles, but not their direction. This is coarser than the [anchored triangle-circulation report](https://github.com/eliottcassidy2000/abstract-structures/commit/eb3d51aa0800bc0c31a0fe58003636b401962133) that has a cyclic cut clock. The relevant structure is instead the **strong-module tree**. We give the exact fiber cardinality, noisy arc budget, and typical extra ambiguity above the unavoidable global reversal.

## Independent decisions at the tree nodes

A module has uniform arc direction to each vertex outside it. A strong module is one that does not partially overlap any module. Recursively partition every nonsingleton node into its maximal proper strong modules. By Gallai decomposition their quotient is either transitive (a list of the children) or indecomposable (call it prime here). The [original C3-structure theorem of Boussaïri, Ille, Lopez and Thomassé](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf), Corollaries 1–2 and Theorem 4, gives the needed input precisely: equal unsigned C3 reports force the same maximal strong-module partition, and an indecomposable quotient has only its two labeled directions. Applying this recursively, all compatible boards share the same tree. Within a transitive quotient no cycle is present so any ordering is possible; at a prime quotient choose its orientation or total reversal.

These local decisions are independent. Every triple wholly in one child is decided there. A triple with two vertices in one child and a third outside cannot cycle because the outside contact is uniform. A triple sampling three children is decided by their quotient, whose unsigned cycle report is unchanged. Thus the number of labeled boards in the fiber is exactly
```
2^(number of prime nodes) · product_(transitive nodes v) (k_v!),
```
where k_v is the number of children. This distinguishes permutation, reversal, and cyclic rotation; none is interchangeable. For order four the eleven reports are: one empty cycle set with 24 orientations, four single-cycle reports with four orientations each, and six two-cycle reports with four each. The last case is a prime triangle quotient with one two-leaf transitive child. This calculation uses actual labels, not ordinary unlabeled A000568 counts.

The [module-run bijection](https://github.com/eliottcassidy2000/abstract-structures/commit/977c939f6bf3fc8a091db19ea893149531fcadac) explains why the larger fiber still preserves induced path counts and the stated odd-cycle inventory. The new enumeration is about how much orientation information those invariants leave out.

## Exact arc repair, including shared adversarial errors

An arc between leaves belongs to exactly one node, their lowest common ancestor. At a prime node any such arc reads its single reversal bit. At a transitive node it compares the order of one unordered pair of children. Keeping every other node fixed, a prime flip changes only the arcs of its own node; swapping adjacent children at a transitive node changes only the arcs between that pair. Every child pair can be adjacent somewhere in its local order.

Let s replies be adversarially false and e be visibly erased. Write D=2s+e+1. After the complete unsigned report, the exact minimum **nonadaptive** number of labeled arc reads is
```
D · (number of prime nodes + sum_(transitive nodes v) binom(k_v,2)).
```
Count repeated reads as separate cost if allowed. Necessity follows by comparing a prime flip or an adjacent swap with its unchanged surroundings: each of the indicated disjoint classes of reads must contribute distance at least D. Sufficiency reads D representatives of each class, then recovers each bit by unique decoding. If repeats are disallowed, the same minimum is feasible **if and only if** each prime node has at least D arcs between its children, and at each transitive node every pair of children of sizes a,b satisfies ab≥D. So a pair of singleton children is an exact obstruction to any distinct-read error tolerance. In the noiseless adaptive model a prime node costs one question and a transitive node is an ordinary comparison-sorting problem on its children; costs add since the choices are independent (an adversary can maintain the worst remaining decision-tree depth at each local transcript). This is not the arc budget for the finer anchored report.

## The random excess above global reversal is mostly a two-leaf module

For a uniform labeled tournament on n vertices, the probability that its unsigned report has **more than two** compatible orientations is
```
(1+o(1)) binom(n,2) · 2^(−(n−2)).
```
Indeed a prescribed k-vertex module has probability 2^((1−k)(n−k)). At k=n−1 the union bound is O(n·2^(-n)). For 3≤k≤n−2, the exponent is at least 2n−6 and the crude binomial bound 2^n yields O(n·2^(-n)) over all k. Two candidate pair modules sharing a vertex imply a three-vertex module. To bound clustering without charging this implication too often, for each specified shared-vertex pair the probability is at most the three-module probability 2^(−2(n−3)); summing O(n³) such pairs is negligible. For disjoint pairs there are 2(n−4) independent external equality constraints plus uniformity of their four mutual arcs, giving probability 2^(−2n+5) and negligible total. Thus the leading event is exactly one pair module and no other nontrivial proper module. Its root quotient is prime, and its one pair child is transitive, giving a fiber of exactly four. An indecomposable tournament has only the two converse charts. The scale here differs from the source/sink scale for the anchored cut-clock ambiguity.

## Exact finite replay

The replay enumerates every labeled tournament through order six, recovers its strong modules directly, and checks the predicted cardinality and clean arc budget are constant across each unsigned report. The numbers of reports at orders 2 through 6 are 1,2,11,208,8563.

```js
function census(n){
 const U=(1<<n)-1, E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const G=new Map(),V=Array.from({length:n},(_,i)=>i),L=m=>V.filter(i=>m>>i&1);
 for(let g=0;g<1<<E.length;g++){
  const A=Array.from({length:n},()=>Array(n).fill(0));
  E.forEach(([i,j],k)=>{A[i][j]=g>>k&1;A[j][i]=1-A[i][j]});
  function cycle(i,j,k){return A[i][j]===A[j][k]&&A[j][k]===A[k][i];}
  let C=0,t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)C|=+(cycle(i,j,k))<<t++;
  const modules=[];
  for(let m=1;m<=U;m++){
   const p=L(m),q=L(U^m);
   if(q.every(j=>p.every(i=>A[i][j]===A[p[0]][j])))modules.push(m);
  }
  const strong=modules.filter(x=>modules.every(y=>!(x&y)||!(x&~y)||!(y&~x)));
  let count=1,budget=0;
  for(const x of strong){
   const Y=strong.filter(y=>x!==y&&!(y&~x)&&!strong.some(z=>z!==x&&z!==y&&!(y&~z)&&!(z&~x)));
   if(!Y.length)continue;
   const R=Y.map(y=>L(y)[0]);let p=false;
   for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++)for(let k=j+1;k<R.length;k++)p||=cycle(R[i],R[j],R[k]);
   if(p){count*=2;budget++;}else{for(let i=2;i<=R.length;i++)count*=i;budget+=R.length*(R.length-1)/2;}
  }
  const z=G.get(C)??{k:0,count,budget,tree:strong.join()};
  if(z.count!==count||z.budget!==budget||z.tree!==strong.join())throw Error('fiber structure');z.k++;G.set(C,z);
 }
 if([...G.values()].some(x=>x.k!==x.count))throw Error('fiber count');
 const h={};for(const x of G.values())h[x.k]=(h[x.k]??0)+1;
 return [n,G.size,h];
}
const result=[2,3,4,5,6].map(census);
if(String(result.map(x=>x[1]))!=='1,2,11,208,8563')throw Error('report census');
console.log(result);
```

This is a finite tournament dictionary, not a translation of the integer Gilbreath height or a global Frobenius claim.

## All-order report count: sets at linear nodes

Let T(z)=sum_n 2^binom(n,2) z^n/n! be the EGF of labeled tournaments, S(z) the EGF of nonempty strongly connected ones, and I(z)=sum_{k≥3} I_k z^k/k! for indecomposable labeled quotients (singletons and the two-point transitive case excluded). Set T_+=T−1. Condensation and the strong-module decomposition give
```
T = 1/(1−S),    S = z + I(T_+).
```
Let F include the empty unsigned report and G be its strongly connected nonempty reports. Where ordinary condensation is an ordered list, the unsigned report forgets the order completely. At a prime quotient it instead identifies the two orientations, not all permutations. Thus
```
F = exp(G),      G = z + I(F−1)/2.
```
The division by two is legitimately on labeled quotient orientations, before substituting reports on their labeled blocks; converse acts freely for k≥3. These formulas successively compute integer coefficients without iterating over tournaments. The labeled report counts at n=0,…,10 are
```
1, 1, 1, 2, 11, 208, 8563, 680426, 101747483, 28904318404, 15824793243139.
```
This contrasts with the [log-series for the anchored report](https://github.com/eliottcassidy2000/abstract-structures/commit/c2e89f45539f65d0f39a75ce39c5a051ab83f909), where the linear condensation becomes a circular list, not a set.
