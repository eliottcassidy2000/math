# Erdős #592: a two-profile factor is harmless even when its diagonal is special

**Restricted positive theorem.** At the first unresolved host of [Erdős #592](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/592.lean), $\alpha=\omega^{\omega^3}$, split the finitely supported ordinal coefficient tape into two marked suborders $I$ and $J$, each of full type $\omega^3$. Regard the vertices as pairs $(x,y)$ from the two tape factors. For a fixed unordered pair in the first factor, its **profile** is the Boolean edge function of the second pair, including equal second coordinates. Allow arbitrary symmetric profiles: no rank, state, locality, or algebra hypothesis on the second factor.

Suppose there are at most **two profiles for distinct first-factor pairs**, and at most finitely many additional profiles for equal first-factor pairs. Then any triangle-free blue graph of this form has a red set of type $\alpha$. The theorem allows the equality profile to be separate from both off-diagonal profiles. It strengthens the [archived one-bit Boolean tensor barrier](https://github.com/eliottcassidy2000/math/blob/a3322f53e294a88a2f6f538c149b83d38b9be4f6/05-knowledge/results/cauchy_erdos592_boolean_tensor_barrier_and_folkman_bridge_20261212.md): only one factor has a profile bound, and its equality mark need not be collapsed into the nonedge class. The result leaves arbitrary colorings and the actual [Darby host](https://doi.org/10.1006/jctb.1999.1903) unresolved.

## Separate the off-diagonal board from the equality mark

First restrict the first coordinate to a full-type set with one common equality profile, by the finite natural-sum pigeonhole bound for $\alpha$. Edge symmetry is required in each coordinate pair separately (as in the archived symmetric-reader model). Call the equality profile $W(y,y')$. Its blue graph is triangle-free because it is realized on each fixed first coordinate.

The two off-diagonal profiles either agree on equal second coordinates or disagree. If both read zero on equal second coordinates, an entire first-factor fiber is red. If both read one, there is a triangle in that fiber. Thus when there is no immediate solution, the equal-second-coordinate read distinguishes two profiles, say $U$ and $V$. The first-axis graph $A$ is triangle-free, with $V$ on its edges and $U$ on its nonedges. If $A$ already has a full independent set we are done.

A triangle-free graph with no induced single-edge triple is edgeless or complete bipartite: for a fixed edge, every outside vertex sees exactly one endpoint, and each missing cross edge between the two resulting parts would create a single-edge triple. Such a graph has a full independent set by the same finite pigeonhole principle. So $A$ contains adjacent $x,x'$ and a third site $z$ nonadjacent to each. If $U(y,y')=1$ for any second pair, then $(x,y),(x',y),(z,y')$ form a blue triangle. Hence $U$ is **identically zero**, including on pairs of different second labels.

All potentially blue pairs now have one of only two forms:
```
same first label:                 W(y,y')=1;
different and adjacent in A:      V(y,y')=1.
```
There is no constraint of positive codegree hidden in the diagonal. For an edge of $A$, this normal form forces every $V$-neighborhood on distinct second labels to be independent for $W$: a $W$-edge $yy'$ inside $N_V(t)$ would make a blue triangle on $(x,y),(x,y'),(x',t)$. Indeed the converse also holds for triangle-freeness, given $A,W$ triangle-free: a triple with all first labels distinct would need a triangle in $A$, and a triple with exactly two equal uses the mixed $W,V,V$ pattern. The axis rule $V(y,y)=1$ is kept, but loops are excluded when writing $N_V(t)$.

## Two ways to assemble the full order

Choose a bounded increasing independent sequence $(x_j)$ of first labels. Such a sequence exists by ordinary infinite Ramsey applied to the first $\omega$ points of the first-factor full-type set; one more point is a bound. All its support positions are bounded in the first coordinate order below $\omega^3$. Restrict the second coefficient tapes to vary only in positions above this support bound in the **original** common position order. This preserves type $\alpha$ because $J$ has full type $\omega^3$ and the bound is a position below $\omega^3$. In that restriction, distinct second labels order the pairs involving the chosen $x_j$, since all differences in the first coordinates have lower position.

1. **If $V$ has a full independent set** on this second subhost, use a monotone diagonal between the entire full-type first coordinate set and that $V$-independent set, not the shorter sequence $(x_j)$. The diagonal is red: unequal first labels can only create an edge through $V$. Both coordinate lists increase in the signed-largest-difference order, so their diagonal in the original combined order has type $\alpha$ even if the first-coordinate support is no longer bounded.
2. **Otherwise every full-type second tail has arbitrarily high neighbor ranks in $V$.** Here is the reason, also used in the [ranked-slot owner lemma](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos592_ranked_biclique_owners_and_tensor_slots_erdos_20261212.md): if all $V$-neighborhoods in a tail have order type below one bound $L<\alpha$, increase $L$ to a power of $\omega$ still below $\alpha$. Since $L\cdot\alpha=\alpha$, partition into successive $L$-slots. Enumerate their countably many indices in an ordinary sequence. At each step, the finite previous choices exclude only a finite union of smaller-than-$L$ traces, so one independent representative per slot is possible, contradiction.

In the second case choose increasing $\gamma_j\to\omega^3$. In a tail beyond the earlier selections, choose a $V$-neighborhood of type strictly greater than $\omega^{\gamma_j}$ and take its initial $\omega^{\gamma_j}$ points as a bounded wing $Y_j$. Each is $W$-independent by the mixed triangle rule. The set of pairs $(x_j,y)$ with $y\in Y_j$ is red within each wing (rule $W$), and red between wings (the first labels are $A$-independent and $U=0$). The second labels control its order by the support separation, so its type is $\sum_j\omega^{\gamma_j}=\alpha$.

Thus in this symmetric product model a negative witness needs at least **three distinct profiles on *different* pairs in each factor**, even after the finite equality-profile thinning. The proof uses genuine ordinal rank and cofinally increasing wings, not just arbitrarily large finite grids. The [Pascal guard mark](https://github.com/eliottcassidy2000/math/commit/423ea8902b818a56edbb3966174ca3155e9bfde6) motivates asking whether keeping equality separate changes a two-state obstruction; its finite linear recursion is not used as a partition theorem.

The argument works as written for any infinite countable additively indecomposable exponent $\beta$ in place of $\omega^3$, provided both marked position sets have full type $\beta$. It gives no conclusion for factors with at least three distinct off-diagonal profiles, infinite equality-profile families, or a joint reader that fails separate symmetry.

## Hostile control: more than one bit on the other factor really is allowed

For a concrete separation of the *interface hypothesis*, split the second factor into two equally large named banks. Let $W$ match corresponding bank elements, and let $V$ be any desired graph within the first bank with no other distinct-label edges. This satisfies the $W,V,V$ prohibition, irrespective of the complexity or rank of $V$. Use a first-axis triangle-free graph $A$ with both edges and nonedges, and take $U=0$. As the second pair varies over a $W$ edge, a $V$ edge, and a pair in neither, its three first-pair profiles are equality, $A$-adjacency, and identically zero. Thus the second interface itself need not fit the old one-bit test. This hostile control has large red fibers; its role is to verify the scope, not to model a negative witness.

For a finite check of the normalized triangle criterion, the following loops through all 4,096 competing $W,V$ pairs on four second labels, with $A$ an edge plus an isolated label. The fixed second-coordinate read $V(y,y)=1$ is included in the mixed test, so overlap of a distinct $W$ and $V$ edge is rejected without a separate convention.

```js
const A=[[0,1,0],[1,0,0],[0,0,0]];
const p=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)p.push([i,j]);
const table=h=>Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?0:(h>>p.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j)))&1));
let checks=0;
for(let h=0;h<64;h++)for(let g=0;g<64;g++){
 const W=table(h), V=table(g);for(let i=0;i<4;i++)V[i][i]=1;
 let trigger=false;
 for(const [i,j] of p)if(W[i][j])for(let y=0;y<4;y++)
  if(V[i][y]&&V[j][y]||W[i][y]&&W[j][y])trigger=true;
 const edge=(i,j)=>Math.floor(i/4)===Math.floor(j/4)?W[i%4][j%4]:A[Math.floor(i/4)][Math.floor(j/4)]*V[i%4][j%4];
 let tri=false;for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)for(let k=j+1;k<12;k++)if(edge(i,j)&&edge(j,k)&&edge(i,k))tri=true;
 if(tri!==trigger)throw Error([h,g]);checks++;
}
console.log(checks);
```

**Subsequent extensions.** The [finite symmetric-profile theorem](https://github.com/eliottcassidy2000/math/commit/fadaae5936d773802dd567d27ed1aaa4aca6eec4) and the [ordered finite-profile theorem with arbitrary equality graphs](https://github.com/eliottcassidy2000/math/commit/ddbbf16383be7a7242bdc016b0337f910a8b93a7) extend this barrier. In the latter, a pair of incidence masks retains which endpoint can witness a given directed profile, replacing the constant-equality hypothesis. The two-profile normal form above remains a separate exact description at the smaller interface.
