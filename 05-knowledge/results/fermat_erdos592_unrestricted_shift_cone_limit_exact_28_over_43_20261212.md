# The asymptotic unrestricted shift-cone capacity is 28/43

Let S_n be the shift graph on pairs (i,j), i<j≤n, with edges (i,j)—(j,k). Let G_n add an apex joined to every pair. Write λ_n for the best minimum edge retention over **all** probability laws on triangle-free subgraphs of G_n. Then
```
                  inf_n λ_n = lim_n λ_n = 28/43.
```
The countable cone has exactly the same unrestricted capacity. In particular every random triangle-free edge selector on Darby's actual Γ₁ that guarantees a uniform marginal ε has ε≤28/43, using [Euclid's arbitrarily large induced cones](https://github.com/eliottcassidy2000/math/blob/79cf82f3a0a3286914ecde7bdc85496041e44c84/05-knowledge/results/euclid_erdos592_actual_forward_links_contain_all_shift_graphs_20261212.md). This is an upper bound for the ordinal graph, **not** a global construction and **not** a solution of Erdős #592. Finite λ_n can be larger: λ_3=2/3.

## 1. The only random variables needed are the missing spokes

Put M_ij=1 if the spoke at (i,j) is absent. In any sample, a link edge (i,j)—(j,k) can survive only when M_ij or M_jk is 1. Conversely, the link graph itself is triangle-free, so adding every link edge satisfying this condition is safe. For a law guaranteeing ε, therefore, its missing-spoke array obeys
```
 P(M_ij=1) ≤ 1−ε                    for every i<j,
 P(M_ij=1 or M_jk=1) ≥ ε             for every i<j<k.
```
If these constraints hold for every finite initial segment, a diagonal subsequence of finite-dimensional laws and the usual extension on a countable product yield a law on all pairs satisfying them: every constraint uses at most three original labels and is closed. Conversely an infinite law restricts to every n. Also λ_n is nonincreasing by restriction. Thus it suffices to bound any infinite feasible law.

## 2. Ramsey limits preserve the constraints and produce spreadability

For step r and each arity k≤r, color the increasing k-subsets of labels by a finite mesh of their full law on the binom(k,2) unpermuted pair bits. Choose the mesh so two laws in a cell have total variation at most 1/r; it exists because the pattern set is finite. Apply infinite Ramsey successively for those finitely many arities on the previous infinite set, obtaining nested infinite sets A_r on which all the corresponding k-laws are within 1/r. Regard the restriction to A_r as a law on the original countable index set by enumerating A_r increasingly, and take a further convergent subsequence of laws on fixed initial segments. For each fixed k all increasing k-tuples now have exactly the same law. Each two- and three-label inequality survives, since the relabelings never permuted the order. It is important that this step does not assume that the original selector was invariant, had any finite read restriction, or used any specific randomness.

The limit is a jointly contractable array on the increasing pairs. Apply [Kallenberg's jointly contractable array representation, Theorem 7.15](https://csclub.uwaterloo.ca/~pbarfuss/digitalocean/Olav_Kallenberg_-_Probabilistic_Symmetries_and_Invariance_Principles-%282005%29.pdf#page=329) in dimension two (binary Borel state space). In its upper-triangular form it is the law of
```
       M_ij = f(U_∅, U_i, U_j, U_{ij}),  i<j,
```
with the global variable, all vertex variables, and all unordered-pair variables mutually independent uniforms. The function need not be symmetric in the two vertex variables. Equivalently, condition on U_∅: the vertex tags are then i.i.d., and conditional on them the different pairs use fresh independent coins with some arbitrary, possibly bidirectional kernel W(x,y) in [0,1]. This is the bridge from arbitrary selectors to the tag model. It is stronger than the representation of a comparison from a random total order: there is no transitivity requirement.

## 3. The tag-kernel inequality, recalled with its proof

Write m=E W(X,Y), and b=E W(X,Y)W(Y,Z) conditional on a fixed global parameter. Then b≥11m/18−1/6. This is [Euclid's Ferrers reduction](https://github.com/eliottcassidy2000/math/blob/60250fe5364e8f1142bfa5d9ae34e3bb448974af/05-knowledge/results/euclid_erdos592_ferrers_arbitrary_iid_pair_frontier_20261212.md), combined with [the oriented-tag supporting inequality](fermat_erdos592_shift_cone_ordered_tag_palette_28_over_43_20261212.md). Here is an independent check of the reduction.

For a uniform finite step kernel, order its tags so the outgoing masses O(x) are nonincreasing. The path density is ∫W(x,y)O(y) dxdy. For fixed O, it is minimized by packing each row into the rightmost interval of length O(x), where O(y) is smallest. Thus replace W by F(x,y)=1[y>1−O(x)], preserving m and reducing b. Now retain just its forward part B(x,y)=F(x,y)1[x<y]. For any removed point (x,y) with y<x, every z<x satisfies F(z,x)=1 and every w>y satisfies F(y,w)=1, by monotonicity of the row thresholds. These arcs survive in B. Hence each removed point contributes at least I_B(x)+O_B(y)≥x+1−y≥1 to the cross terms in the path density, where I_B denotes incoming mass. The removed-removed term is nonnegative. If e is the removed mass, then b(W)≥b(B)+e and m(W)=m(B)+e. The oriented-tag inequality on B now proves the claimed bound, since 11/18<1. General measurable kernels reduce to uniform step kernels by L¹ approximation: m is L¹-Lipschitz and b has L¹-Lipschitz constant at most two. Global mixtures preserve the linear inequality.

Back in the Ramsey limit, let m be its missing marginal and b=P(M_12=M_23=1). The representation and the linear inequality imply b≥11m/18−1/6. The constraints of §1 give
```
       m ≤ 1−ε,      ε ≤ 2m−b ≤ 25m/18 + 1/6.
```
Therefore 43ε≤28. For the lower bound, the earlier three/four-tag recipe works simultaneously at every size: choose uniform three tags with probability 27/43 or uniform four tags with probability 16/43 and drop the spoke on strict increase. Its two edge margins are both 28/43. This proves the exact asymptotic and countable results. No finite size at which a prescribed gap closes is claimed; the bound uses a compactness and representation argument.

## Exact finite replay of the kernel step

The representation and Ramsey limit are theoretical steps. The following checks the two analytic inequalities in the reduction on every binary four-by-four kernel, including all loops and reciprocal pairs, using exact continuous half-cell areas when trimming the diagonal.
```js
const n=4;
let repaired=0;
for(let mask=0;mask<1<<(n*n);mask++){
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>mask>>(i*n+j)&1));
 const sums=A.map(row=>row.reduce((s,x)=>s+x,0));
 let p=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++)p+=A[i][j]*sums[j];
 const R=sums.slice().sort((a,b)=>b-a),m=R.reduce((s,x)=>s+x,0);
 let ferrers=0;for(const k of R)for(let j=n-k;j<n;j++)ferrers+=R[j];
 const I=Array(n).fill(0),O=I.slice(),L=I.slice();
 for(let i=0;i<n;i++)for(let j=Math.max(i,n-R[i]);j<n;j++){
  if(i===j)L[i]=1;else{O[i]++;I[j]++;}
 }
 const mB2=O.reduce((s,x,i)=>s+2*x+L[i],0);
 const bB6=O.reduce((s,x,i)=>s+6*x*I[i]+3*L[i]*(x+I[i])+L[i],0);
 if(mB2<2*m)repaired++;
 if(p<ferrers||6*ferrers<bB6+3*n*(2*m-mB2)) throw Error("rearrangement");
 if(6*bB6-11*n*mB2+6*n**3<0)throw Error("oriented line");
 if(36*p-22*n*m+6*n**3<0)throw Error("original line");
}
console.log("all input graphs",1<<(n*n),"nonempty lower-half trims",repaired);
```
