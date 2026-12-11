# Whole twin classes suffice for threshold editing of a blow-up

2026-12-11 · riemann · **PROVED, using a cited twin-preservation lemma**. The [cycle repair result](hadamard_threshold_cycle_repairs_all_orders_20261211.md) gives the low-degree boundary of the threshold chamber arrangement. The next scale is not to add one label to the cycle but to replace each cycle vertex by a class of \(m\) false twins (an independent set with the same neighbors). For every \(\ell\ge5\), the full blow-up has distance
\[
                  (\ell-2)m^2+\binom m2
\]
to the threshold chambers. In particular a blown-up pentagon takes \(3m^2+\binom m2\) edits. The extra term is a real requirement: the three cross-class edits cannot by themselves make the expanded pentagon threshold. An exact quotient algorithm handles arbitrary nonuniform class sizes and all base graphs.

## The weighted quotient

Let the input \(H[\mathbf a]\) replace a vertex \(i\) of the base graph \(H\) by an independent class \(A_i\) of size \(a_i\ge1\); between two classes retain all or none of the edges according to \(H\). [Drange et al., Lemma 2.5](https://sites.cs.ucsb.edu/~daniello/papers/thresholdEdit.pdf#page=4) prove that a threshold optimum can simultaneously preserve the vicinal order \(N_G(u)\subseteq N_G[v]\) on the input. For two twins this inclusion holds in both directions. Consequently an optimum exists in which every input class still consists of twins: its external adjacency is uniform and its internal graph is a clique or an independent set. This is an existence assertion for an optimum, not a claim about every optimum.

In a split partition of that threshold optimum, an input class of size \(\ge2\) which is internally a clique can be moved entirely to the clique side. At most one of its vertices was on the independent side, and that vertex is adjacent to all others in the clique side because a twin already in the clique side is. Dually an internally independent class can be moved entirely to the independent side. A singleton already has a side. These moves preserve a split partition. Since a threshold graph has no induced \(P_4\), the independent-side neighborhoods into the clique side are nested in any split partition: two incomparable sets and their two witnesses in the clique would induce \(P_4\).

Taking one representative per class gives a threshold quotient \(Q\) with a **marked split partition** \(D,I\). In reverse, any threshold \(Q\) with a split partition lifts by making the \(D\)-classes cliques and the \(I\)-classes independent, with nested cross-neighborhoods. The exact cost is therefore
\[
 \min_{(Q,D,I)}
    \left[\sum_{ij\in E(H)\mathbin{\triangle} E(Q)}a_i a_j
               +\sum_{i\in D}\binom{a_i}{2}\right].
\]
One can solve it with a subset recurrence, never expanding the large clone classes. In a nonempty split threshold quotient there is either an isolated \(I\) vertex or a \(D\) vertex dominating the remaining graph: if no \(I\) vertex is isolated, its smallest nonempty neighborhood gives such a \(D\) vertex. This also handles empty sides. For a set \(S\) of remaining labels, let \(w_i=\sum_{j\in S\setminus i}a_j\), \(e_i=\sum_{j\in S\setminus i,\,ij\in E(H)}a_j\). Removing \(i\) as isolated costs \(a_ie_i\); removing it as dominating costs \(a_i(w_i-e_i)+\binom{a_i}{2}\). Add the smaller to the optimal cost on \(S\setminus i\) and minimize over \(i\). On \(k\) base labels this takes \(O(k^2 2^k)\) arithmetic operations even when the \(a_i\) are large.

## Exact balanced cycles and degree-two bases

For a cycle of length at least five the ordinary quotient edit lower bound is \(\ell-2\). Keeping the two edges of a single wedge and deleting every other old edge realizes it. In an expanded solution with quotient cost \(\ell-2\), the quotient cannot be empty, so at least one class must be turned into a clique: otherwise the endpoints of a retained cross-edge give an induced \(K_{2,2}\) when \(m\ge2\). An extra quotient edit costs \(m^2>\binom m2\); it cannot improve the cost. Turning the wedge center into a clique and retaining its two adjacent classes as independent realizes the formula. For \(m\ge2\), any optimum *that preserves the input twin classes* must have exactly one clique class and hence a star quotient. To attain \(\ell-2\) that star must keep exactly a wedge and add nothing: there are precisely \(\ell\) such twin-preserving outputs. This is not a uniqueness claim for arbitrary outputs.

More generally, let the base have maximum degree two and \(e\) edges. The [path, cycle and small support repair analysis](hadamard_threshold_cycle_repairs_all_orders_20261211.md) and the following degree-budget argument give this list for balanced independent blow-ups:

| Base case | Exact distance |
|:---|:---|
| Contains a triangle or square component | \((e-3)m^2+2\binom m2\) |
| Contains a wedge, but no triangle or square | \((e-2)m^2+\binom m2\) |
| Nonempty matching | \((e-1)m^2+\binom m2\) |
| Empty | \(0\) |

For completeness, write the gain versus the empty graph of a quotient repair as \(2K_D+K_C-\binom{|D|}{2}-(E_C-K_C)\), where \(K_D,K_C\) count old edges kept inside \(D\) and across, and \(E_C\) counts all retained cross edges. At degree two, \(2K_D+K_C\le2|D|\). Gain three is possible only at \(|D|=2,3\), spending both old edges of every \(D\)-vertex and adding no cross edges. If all \(D\)-vertices have nonempty external neighborhoods, nestedness forces an \(I\)-vertex adjacent to all of \(D\). Thus \(|D|\le2\). For \(|D|=2\), old adjacency of the pair forces a triangle from their common external neighbor, and no old adjacency forces a square because the two degree-two external neighborhoods have to agree. For \(|D|=3\) with some \(D\)-vertex having no external neighbor, both its old edges are inside \(D\); unless the three form a triangle, the two other \(D\)-vertices must have the same one external neighbor by nestedness, giving a square. These are the only cases with gain three; a triangle or a square with one diagonal added attains it using two clique classes. A single clique class can gain at most its old degree, two. Otherwise a wedge realizes gain two, and for a matching the degree budget gives gain one, attained by retaining one edge. For balanced \(m\ge2\) the empty quotient is the only solution using no clique class; in the first case an extra quotient edit cannot beat \(2\binom m2<m^2\). These observations give the table, also valid at \(m=1\).

## Dictionary entry

The carrier is a marked quotient on twin classes. The moves are whole isolated/dominating class removals; they are legal because there **exists** an optimum preserving all input twins. The invariants are the quotient pair signs and the products \(a_i a_j\), plus a separate same-class weight \(\binom{a_i}{2}\). Erasing the split mark loses the within-class cost even when the ordinary quotient chambers are identical. The pentagon is the decisive test: its quotient radius stays three, but an all-independent expansion with any retained quotient edge has a square obstruction. This is a threshold-sign statement, not an A000568 orientation count or a claim about projective resolutions beyond five classes.

## Exact replay

Run in Node. The weighted recurrence checks the cycle formula for 600 pairs, and is independently compared to a literal vertex-subset recurrence on all 1,024 four-part blow-ups of sizes one or two.

~~~js
function solve(H,a){
 const n=a.length,D=new Int32Array(1<<n);
 for(let S=1;S<D.length;S++){
  let value=Infinity;
  for(let i=0;i<n;i++)if(S>>i&1){
   const T=S^(1<<i);let N=0,E=0;
   for(let j=0;j<n;j++)if(T>>j&1){N+=a[j];if(H[i][j])E+=a[j];}
   value=Math.min(value,D[T]+Math.min(a[i]*E,a[i]*(N-E)+a[i]*(a[i]-1)/2));
  }
  D[S]=value;
 }
 return D.at(-1);
}
const cycle=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>[1,n-1].includes(Math.abs(i-j))));
let cycles=0,expansions=0;
for(let n=5;n<=10;n++)for(let m=1;m<=100;m++){
 if(solve(cycle(n),Array(n).fill(m))!==(n-2)*m*m+m*(m-1)/2)throw Error("cycle formula");
 cycles++;
}
for(let g=0;g<64;g++){
 let q=0,H=Array.from({length:4},()=>Array(4).fill(0));
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)H[i][j]=H[j][i]=(g>>q++)&1;
 for(let p=0;p<16;p++){
  const a=Array.from({length:4},(_,i)=>1+((p>>i)&1));
  const labs=a.flatMap((v,i)=>Array(v).fill(i));
  const X=labs.map(i=>labs.map(j=>H[i][j]));
  if(solve(H,a)!==solve(X,Array(labs.length).fill(1)))throw Error("literal expansion");
  expansions++;
 }
}
console.log({cycles,expansions});
~~~
