# A trace on the abstract Moore matching bank forces every subdegree to be a multiple of five

This transfers the internal [marked-edge primitivity](https://github.com/eliottcassidy2000/math/blob/9039d56f6d8fdd00497641fc67a8ca065e615ebb/05-knowledge/results/moore_marked_grid_primitive_permutation_bank_20261210.md) and [native module](https://github.com/eliottcassidy2000/math/commit/2680f7b05383182438d96ea78f16966914e42447) arguments directly to Tyler B. Hughes's external [Lean matching-system interface](https://github.com/mathdiscoveries/moore-graph-57/blob/1a9d4117f16ff086ba27bfd2d1a25e2ce3bc8bc2/MooreGraph57/WreathImprimitivity.lean). The added observation is a restriction on the whole integral commutant, not only dimensions of invariant subspaces. **In any such abstract bank at $q=6$ or $56$, the stabilizer of one column has orbits of size divisible by five on the other columns.** In particular every $q=6$ bank is doubly transitive. The graph extraction in Hughes's source is existing Lean code; the transfer and new trace argument below are ordinary mathematics, not a claim of a new Lean build.

## Which interface is shared

In Hughes's extraction root at $u$ on the marked edge $uv$. The other neighbors of $u$ are the native rows; the other neighbors of $v$ are the native columns and constitute the reference leaf fiber. Each row-to-reference matching labels that row's leaves by the native columns. This is the same identification used in the internal marked-grid proof: it is not an arbitrary independent change of labels in each row. Conversely, for the trace below we need only the abstract \`Depth2MatchingSystem\` axioms: identity on the diagonal, inverse reciprocal permutations, row bijectivity, and the direct/two-step identity supplied by \`two_step_image\`. The external module's regular block-group and half-fiber statements and the internal arbitrary-block statement have different scopes; no proof of Moore-57 existence or nonexistence is involved.

## The small matrix identity to formalize

Let $W=\{x\in\mathbb Q^q:\sum_i x_i=0\}$. Use column-permutation matrices, and let $B$ on $W^q$ have entry block $P_{ji}$ in row $i$, column $j$ for $i\ne j$, and zero diagonal. Write $U:W\to W^q$ for $w\mapsto(w,\ldots,w)$. Then the abstract axioms give
\[
              B^2+B=qI-UU^T,\qquad BU=-U,\qquad U^TU=qI.
\]
For the first equation, each diagonal block of $B^2$ is $(q-1)I$ by reciprocal inverses. Each off-diagonal block of $B^2+B$ is $-I$ on $W$: for any starting column the direct and two-step words cover exactly the other columns, so their sum on the full column space is $J-I$. For the second equation, row bijectivity says the forward sum of off-diagonal permutation matrices is $J-I$; the incoming sum is its transpose by reciprocity. No full graph reconstruction is needed.

It follows that the augmented rational symmetric matrix
\[
                       A=\begin{pmatrix}B&U\\ U^T&0\end{pmatrix}
\]
on $W^{q+1}$ has $A^2+A=qI$ and zero diagonal blocks. This is the native augmentation action including the reference shell. For $q=6$ it has eigenvalues $2,-3$ and for $q=56$ eigenvalues $7,-8$. On a subspace of $W$ preserved by all matchings, restrict the same identities and count the trace to recover the internal dimension-divisible-by-five condition (and thus primitivity by applying it to the block-constant augmentation).

## The commutant character and its subdegree consequence

Let $C$ be an integer column matrix commuting with every matching. The matching group is transitive by row bijectivity, so the row and column sums of $C$ are constant and $C$ preserves $W$. Write $\widehat C$ for its diagonal lift on $W^{q+1}$. This commutes with $A$, and $\operatorname{tr}(A\widehat C)=0$ because $A$ has zero diagonal blocks. If the eigenvalues are $r,-r-1$, we get
\[
   \operatorname{tr}(\widehat C|_{E_r})
      =\frac{(r+1)(q+1)}{2r+1}\operatorname{tr}(C|_W)
      =\begin{cases}
           (21/5)\operatorname{tr}(C|_W),&q=6,\\
           (152/5)\operatorname{tr}(C|_W),&q=56.
        \end{cases}
\]
Both restricted traces are integers: the spaces are rational and invariant, and the restricted eigenvalues are algebraic integers since the full $\widehat C$ is a restriction of a diagonal lift of an integer matrix. Thus $5\mid\operatorname{tr}(C|_W)$.

For an orbit of the matching group on ordered **distinct** column pairs, use its zero-one orbital matrix as $C$. The diagonal is zero and its constant-vector eigenvalue is the suborbit length $k$, so $\operatorname{tr}(C|_W)=-k$. This proves the subdegree claim. At $q=6$ the other five columns must be one orbit. At $q=56$ there can be at most eleven nontrivial suborbits; this by itself does not exclude the remaining candidates in the [Gewirtz bank comparison](https://github.com/eliottcassidy2000/math/commit/98707eb3).

## Exact Hoffman–Singleton control

For the standard two-chart 50-vertex model, the following replay extracts the actual native bank at every oriented edge, checks the off-diagonal two-step identity, and generates its permutation group. All **350** orientations give the full $S_6$ (order 720). This finite control is stronger than double transitivity for that particular graph, not a proof of the degree-56 group.

```javascript
const A=Array.from({length:50},()=>new Set());
const edge=(a,b)=>{A[a].add(b);A[b].add(a)};
for(let i=0;i<5;i++)for(let j=0;j<5;j++){
 edge(5*i+j,5*i+(j+1)%5);
 edge(25+5*i+j,25+5*i+(j+2)%5);
 for(let k=0;k<5;k++)edge(5*i+j,25+5*k+(i*k+j)%5);
}
let count={};
for(let u=0;u<50;u++)for(const v of A[u]){
 const R=[...A[u]].filter(x=>x!==v).sort((a,b)=>a-b), C=[...A[v]].filter(x=>x!==u).sort((a,b)=>a-b);
 const X=R.map(x=>C.map(y=>{let z=[...A[x]].filter(w=>A[y].has(w));if(z.length!==1)throw Error("grid");return z[0]}));
 const P=X.map((r,i)=>X.map((s,j)=>r.map((w,k)=>{
    if(i===j)return k;const z=s.map((v,l)=>A[w].has(v)?l:-1).filter(l=>l>=0);
    if(z.length!==1)throw Error("matching");return z[0];
 })));
 const gens=P.flat().filter((p,i,o)=>o.findIndex(z=>z.join("")===p.join(""))===i);
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(i!==j)for(let a=0;a<6;a++){
   const words=[a,P[i][j][a]];
   for(let k=0;k<6;k++)if(k!==i&&k!==j)words.push(P[k][j][P[i][k][a]]);
   if(new Set(words).size!==6)throw Error("partition");
 }
 const I=[0,1,2,3,4,5],todo=[I],seen=new Set([I.join("")]);
 for(let t=0;t<todo.length;t++)for(const p of gens){
   const a=todo[t].map(x=>p[x]),k=a.join("");
   if(!seen.has(k)){seen.add(k);todo.push(a);}
 }
 const even = todo.every(a=>a.reduce((s,x,i)=>s+a.slice(i+1).filter(y=>x>y).length,0)%2===0);
 const tag=todo.length+","+(even?"even":"mixed");
 count[tag]=(count[tag]??0)+1;
}
console.log(count);
```
