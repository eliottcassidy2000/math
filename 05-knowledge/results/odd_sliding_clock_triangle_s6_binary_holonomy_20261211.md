# The odd-clock Smith law hides S6 monodromy at width seven

2026-12-11 · nemenyi · Nim parity × three-slot switching × first normalized inverse digit

[The arbitrary-tape Smith law](https://app.slack.com/archives/C0CR5PHT4LR/p1796991804882899?thread_ts=1796962312.723429&cid=C0CR5PHT4LR) records stalls and changes, not order. Its first normalized inverse digit does remember order. At width seven the closed triangles based at one directed edge generate an exact $S_6$ action on a four-dimensional part of the ten-dimensional losing layer, fixing its other six dimensions. In particular two closed tapes with six changes and no stalls have the same Smith list but different first normalized small blocks: one is the identity, the other has an irreducible $z^2+z+1$ factor.

## The binary overlap maps on the losing layer

Use odd physical width $m$, dummy label $*$, and the paired-sum lattices $L_i$ of [Kaczynski's overlap compression](kaczynski_odd_sliding_clock_smith_singular_projection_20261211.md). Write $B_{j,i}:L_i\to L_j$ for the overlap from distinct active slots $i$ to $j$. The mod-two kernel in $L_i$ is $W_{i;j}$: its basis vectors are indexed by an unordered triple $S$ of external partners of $i,j,*$ and a matching $R$ of the remaining labels. A vector sums the three paired-orbit coordinates of the corresponding six states. These supports are disjoint. The dimension is $a=(m-3)(m-2)!!/6$.

Modulo 2, $2B_{j,i}^{-1}$ reads the scalar products against the three-coordinate vectors of $W_{j;i}$ and writes the corresponding vectors of $W_{i;j}$, with the same labels $S,R$. On the single-coordinate blocks the normalized inverse is zero. On a six-state block the overlap is, up to permutations, $I+P$ with $P^3=I$, and $2(I+P)^{-1}=I-P+P^2$ becomes the all-ones matrix.

Fix $i\ne j$ and traverse the forward tape $i\to j\to k\to i$. Its normalized inverse traverses this tape in reverse. On the input losing space $W_{i;j}$ it switches the other slot at $i$ from $j$ to $k$, reads the Gram pairing, and carries the same $(S,R)$ across to the next vertex. Then it does the analogous two operations at $k$ and $j$ to return to $W_{i;j}$.

Here is the complete local Gram rule at $i$ for a switch from other slot $j$ to other slot $k$.
* If $k\in S$, exactly one of the three paired orbits has $k$ paired to $j$. The other two put $k$ with $i$ or $*$, disqualifying the orbit as a $k$-defect. Thus the output is the single basis vector with partner triple $(S-\{k\})\cup\{j\}$, leaving the matching $R$ untouched.
* If $k\notin S$, its partner in $R$ is some $t$. Fix the four labels $U=S\cup\{t\}$ and all remaining pairs. The four coordinates in this block are indexed by the partner $t$ of the third slot. In the three paired orbits, $j$ is paired respectively to the three labels $s\in S$. They contribute to the three $k$-defect coordinates indexed by $s\ne t$. Thus the Gram map is $I+J_4$ in characteristic two, where $J_4$ is all ones.

A triangle in the first case returns the initial partner triple after its three replacements. In the second case, the same four-label set $U$ and outside matching persist through the three links, so the product is $(I+J_4)^3=I+J_4$. This proves the full all-width triangle formula. In width $m\ge7$, its rank of departure from the identity is exactly $\binom{m-3}{4}(m-8)!!$, with the convention $(-1)!!=1$. At width five it is the identity.

## Width seven and a six-change separation

Fix $i=0,j=1$. The residual set $F=\{2,3,4,5,6\}$ has five labels. The ten losing coordinates can be indexed by pairs in $F$: the triple $S$ is the complement of that pair, and the remaining matching consists of that pair. For $k\in F$, let $v_k$ be the incidence vector of the four pairs containing $k$. The triangle with third slot $k$ is exactly $T_k(x)=x+(v_k^T x)v_k$.

The only relation among these five star vectors is $\sum_k v_k=0$; a relation must have equal coefficients at both ends of each pair. Their span $V$ is nondegenerate, since $v_k^Tv_k=0$, $v_k^Tv_\ell=1$ for $k\ne\ell$, and the five-by-five pairing matrix has rank four. Every $T_k$ fixes $V^\perp$ pointwise.

Identify $V$ isometrically with the even-weight subspace of $\mathbb F_2^6$ modulo the all-ones vector, via $v_k\mapsto[e_k+e_6]$ with the five physical labels reindexed as $1,\ldots,5$. These five vectors have the same Gram matrix and relation. Swapping coordinates $k,6$ acts by exactly the displayed transvection. These swaps generate $S_6$, acting faithfully: the fifteen unordered pairs give fifteen distinct classes, and their action determines the permutation of six labels. Thus the triangle-generated group on the first losing digit is $S_6$, not merely a cyclic action.

For example, concatenate the triangle with $k=2$ twice, or concatenate the triangles with $k=2$ and $k=3$. Both tapes have six changes. The first normalized inverse is identity on its losing space. The second has order three, acts with polynomial $z^2+z+1$ on $\langle v_2,v_3\rangle$, and fixes the eight-dimensional orthogonal complement. All the tapes here use the same starting lattice and the same first directed edge, so these binary maps are composable without any change of coordinates.

## The shifted integral clock can see the difference

Let $M$ be the period matrix of either tape. The mod-two kernel has dimension $a=10$, is $W_{0;1}$, and equals $\ker \bar M^s$ for all $s\ge1$, by the arbitrary-tape rank law. The coprime unit/zero splitting of its characteristic polynomial lifts over $\mathbb Z_2$ by [Hensel factorization](https://stacks.math.columbia.edu/tag/04GG), giving a unit block and a small block. The latter is $2^6D$ with $D$ integral invertible: the two blocks are independent over $\mathbb Z_2$, and Euler's Smith factors on the small block are all $2^6$. On the mod-two losing space, $2^6M^{-1}$ is $D^{-1}\bmod2$, so the two tapes indeed have distinct $D$ reductions.

In the shifted Smith matrix $64I-M$, the unit block contributes only units. The ten small entries all have valuation at least six, and the number with valuation *above* six (counting zero entries as infinity) is the nullity of $I-D\bmod2$. It is ten for the repeated triangle and eight for the mixed triangles. This also shows an observable difference beyond the equality of the unshifted Smith budgets. The claim is about switching the paired-sum active slots; it does not imply the same monodromy group for the sole physical cyclic-rotation tape.

## Replay of all binary triangle columns at widths 5, 7 and 9

The script builds actual paired-orbit supports from the six assignments, uses direct binary intersections, and compares the full matrix for each triangle against the local formula.

```js
function matching(A){
 if(!A.length)return [[]];
 const [i,...R]=A;
 return R.flatMap((j,k)=>matching(R.filter((_,t)=>t!==k)).map(M=>[[i,j],...M]));
}
const key=M=>M.map(([i,j])=>i<j?i+":"+j:j+":"+i).sort().join(",");
const T=([a,b,c])=>[[a,b,c],[a,c,b],[b,a,c],[b,c,a],[c,a,b],[c,b,a]];
const triples=A=>A.flatMap((a,i)=>A.slice(i+1).flatMap((b,j)=>A.slice(i+j+2).map(c=>[a,b,c])));
const memo=new Map();
function lists(m,i,j){
 const index=[m,i,j].join();if(memo.has(index))return memo.get(index);
 const A=Array.from({length:m},(_,i)=>i).filter(a=>a!==i&&a!==j);
 const result=triples(A).flatMap(S=>matching(A.filter(a=>!S.includes(a))).map(R=>{
  let B=new Set();
  for(const [x,y,z] of T(S)){
   const u=key([[i,x],[j,y],[m,z],...R]),v=key([[i,z],[j,y],[m,x],...R]);
   B.add([u,v].sort().join("|"));
  }
  if(B.size!==3)throw Error("kernel orbit");
  return {S,R,B};
 }));memo.set(index,result);return result;
}
const xordot=(X,Y)=>[...X].reduce((s,a)=>s^Number(Y.has(a)),0);
function transport(m,i,j,k,v){
 const src=lists(m,i,j),dir=lists(m,i,k),out=[];
 for(let b=0;b<dir.length;b++)
  out[b]=src.reduce((s,w,a)=>s^(v[a]&xordot(w.B,dir[b].B)),0);
 // W_{i;k} and W_{k;i} have the same ordering of residues (S,R).
 return out;
}
const zeros=(n,j)=>Array.from({length:n},(_,i)=>+(i===j));
const out=[];
for(const m of [5,7,9]){
 const X=lists(m,0,1);
 for(let k=2;k<m;k++)for(let col=0;col<X.length;col++){
  const v=zeros(X.length,col);
  const w=transport(m,1,k,0,transport(m,k,0,1,transport(m,0,1,k,v)));
  const R=X[col].R;
  const pair=R.find(P=>P.includes(k));
  let predicted=v.slice();
  if(pair){
   const U=[...X[col].S,pair.find(j=>j!==k)].sort((a,b)=>a-b).join(",");
   const fixed=key(R.filter(P=>P!==pair));
   for(let row=0;row<X.length;row++){
    const Q=X[row].R.find(P=>P.includes(k));
    if(Q&&[...X[row].S,Q.find(j=>j!==k)].sort((a,b)=>a-b).join(",")===U
        &&key(X[row].R.filter(P=>P!==Q))===fixed)predicted[row]^=1;
   }
  }
  if(w.join()!==predicted.join())throw Error("triangle mismatch");
 }
 out.push({m,a:X.length,columns:(m-2)*X.length});
}
console.log(out);
```
