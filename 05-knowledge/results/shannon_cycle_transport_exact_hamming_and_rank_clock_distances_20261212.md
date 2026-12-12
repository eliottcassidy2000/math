# Exact cycle transport for two permutation clocks

This extends [Cauchy's six- and eleven-seam calculations](https://github.com/eliottcassidy2000/math/blob/99ad8dc2f4c0f87b5f8b2d3a266008984b490d6f/05-knowledge/results/cauchy_collatz_frobenius_minimum_seams_27_20261212.md). It allows an arbitrary relabeling, not one constrained by lower digits.

**Theorem.** Compare two cycle-type multisets on the same number of states. First remove all matching equal cycles in pairs. Let r and s be the remaining numbers of cycles. Let c be the largest number of disjoint balanced bundles into which the remaining named cycles can be partitioned. A bundle is balanced when the sum of its lengths on each side agrees. The case of no remaining cycles has r=s=c=0. Then:
```
minimum number of changed successors    = r+s−c
minimum rank of the permutation-matrix difference = r+s−2c
```
The rank formula holds over every field. The same arrangement of the two clocks can achieve both minima.

## Shared paths give the first formula

The common directed arrows of two permutations consist of unchanged cycles and common directed paths, including isolated vertices as paths. After removing unchanged cycles, the number of paths is precisely the number of changed successors. Each path lies in one cycle from either list, so its length contributes to a transportation matrix on the named cycle lengths, with those lengths as margins. The support graph is bipartite; its connected components give balanced bundles. A support graph with r+s vertices and c' components needs at least r+s−c' edges, hence at least that many shared path blocks.

It is safe to insist on retaining all possible equal cycles. In a balanced decomposition on the full lists, score an ordinary balanced bundle with one unit, and an unchanged equal singleton pair with a second unit. If two unused cycles of equal length sit in different bundles, merge those two bundles and peel off the equal pair. The residual still balances; the bundle count does not fall and the new pair gains the second unit. If the pair was in the same bundle, just peel it off, or designate it unchanged if those were its sole members. Repeat. This never weakens the lower bound from the optimal bundle score.

Conversely, in each of c optimal residual bundles greedily transport one margin at a time, exhausting at least one named cycle on each step. This yields an integer support forest with at most r_i+s_i−1 nonzero cells per bundle. As c was maximal, the final support has exactly c components; hence each bundle's support is a tree. Make each positive cell a common directed path with that number of vertices, and glue the paths cyclically as dictated by their row cycles for one clock and by column cycles for the other. This attains the first formula.

## Matrix rank and simultaneous sharpness

The rank of P−Q equals n minus the number of cycles of P^(-1)Q: vectors in the kernel are exactly the coordinate vectors constant on each cycle of that relative permutation. This is also the minimum number of transpositions taking P to Q. In any such sequence, start with the original cycles as components and merge components each time a transposition joins previously disconnected components. A joining transposition necessarily merges two current cycles. The final components balance the original and target cycle sizes. If there are t final components, at least r−t merges occurred; the cycle-count identity then forces at least r+s−2t total transpositions. On the full lists the optimal balanced-bundle count can again be chosen to peel every equal pair, by the merging-and-peeling argument above (now only the count matters). This proves the lower bound.

In the shared-path construction the nonterminal vertices are fixed by P^(-1)Q. On path terminals the relative permutation goes forward around column blocks and backward around row blocks. On a tree support this terminal permutation is a single cycle. Indeed remove a leaf path: one of the two local permutations fixes its label and the other inserts it into a cycle, so deleting the leaf simply deletes its label from an existing relative cycle. The single-edge case starts the induction. Thus the relative permutation has exactly one terminal cycle per residual bundle, giving rank (r+s−c)−c as claimed.

## Ternary examples

- Multiplication by 4 on Z/27 versus Frobenius on F27: after common cycles are peeled, the lists are (9,9) and six 3's. There are two balanced bundles. Exactly **6** successors or matrix rank **4** must change.
- A cyclic inverse clock of length 27 versus field Frobenius: one side is a single cycle and the other has 11. Exactly **11** successors or matrix rank **10**.
- Multiplication by 4 on Z/3^9 versus Frobenius on F_(3^9): remove the three common fixed points and two common cycles of each length 3 and 9. The residual integer clock has 12 cycles of lengths at least 27, all powers of 3; the field has 2,188 residual cycles of lengths 3 or 9. Every integer cycle can be its own bundle, packing larger field cycles before smaller ones since the lengths divide the bin capacities. The exact distances are **2,188** changed successors and matrix rank **2,176**.
- The lists (2,2,2) and (3,3) show why raw cycle counts can fail: no proper balanced bundle exists, so the change costs are 4 and 3, even though neither list has four cycles.

The replay confirms both distances over all 918 ordered pairs of cycle types through eight states, by enumerating actual labeled permutations independently of the transportation argument.

```js
function solve(A,B) {
 A=A.slice();B=B.slice();const shared=[];
 for(let i=A.length-1;i>=0;i--){const j=B.indexOf(A[i]);if(j>=0){shared.push(A[i]);A.splice(i,1);B.splice(j,1);}}
 const sum=X=>{const table=Array(1<<X.length).fill(0);for(let u=1;u<table.length;u++){const b=u&-u;table[u]=table[u^b]+X[31-Math.clz32(b)];}return table;};
 const a=sum(A),b=sum(B),memo=new Map();
 function f(p,q){if(!p){if(q)throw Error("unbalanced");return 0;}const k=p+q*a.length;if(memo.has(k))return memo.get(k);
 let best=0;for(let u=p;u;u=(u-1)&p)if(u&(p&-p))for(let v=q;v;v=(v-1)&q)if(a[u]===b[v])best=Math.max(best,1+f(p^u,q^v));
 memo.set(k,best);return best;
 }
 const c=f(a.length-1,b.length-1);return [A.length+B.length-c,A.length+B.length-2*c];
}
function test(n){
 const Ps=[];function partition(p,k,last){if(!k){Ps.push(p.slice());return;}for(let x=last;x<=k;x++)partition([...p,x],k-x,x);}partition([],n,1);
 function representative(part){const p=[];let o=0;for(const x of part){for(let i=0;i<x;i++)p.push(o+(i+1)%x);o+=x;}return p;}
 function type(p){let B=0,R=[];for(let i=0;i<n;i++)if(!(B>>i&1)){let q=i,z=0;do{B|=1<<q;z++;q=p[q];}while(q!==i);R.push(z);}return R.sort((a,b)=>a-b).join();}
 function perms(p){if(p.length===n){const t=type(p);for(let i=0;i<Ps.length;i++){const d=p.reduce((s,x,j)=>s+(x!==refs[i][j]),0);const u=refs[i].map((_,j)=>refs[i].indexOf(p[j]));const rank=n-type(u).split(',').length;const old=C[i].get(t)??[n,n];C[i].set(t,[Math.min(old[0],d),Math.min(old[1],rank)]);}return;}
 for(let i=0;i<n;i++)if(!p.includes(i))perms([...p,i]);}
 const refs=Ps.map(representative),C=refs.map(()=>new Map());perms([]);
 for(let i=0;i<Ps.length;i++)for(const p of Ps)if(solve(Ps[i],p).join()!==C[i].get(p.join()).join())throw Error("census");
 return Ps.length**2;
}
const vals=Array.from({length:8},(_,i)=>test(i+1));
if(vals.reduce((s,x)=>s+x,0)!==918)throw Error("missing types");
if(solve([9,9],[3,3,3,3,3,3]).join()!=="6,4")throw Error("27-clock");
```
