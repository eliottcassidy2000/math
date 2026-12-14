# Neutral charge on forest score wires: the exact integral and modular obstruction

The [signed quarter clock](https://github.com/eliottcassidy2000/abstract-structures/blob/4879bfb6278f91c56bb04f01374e1a771fe73182/abstract-concepts/exact-score-path-endpoint-quarter-clock.md) makes the low-digit neighbor charge constant along particular paths. For an arbitrary forest, leaf cancellation gives the exact charge criterion over the integers and modulo every modulus. **Even bounded-degree trees can pass every prescribed finite dyadic depth while failing exact neutrality.** This is an obstruction to a prescribed low-digit mark, not a hardness result, an obstruction to all wire constructions, or a proof of Erdős #600.

## Shift off the private page and eliminate a leaf

Let F be the movable forest. In the base, complete every movable edge with its own private size-one page. Write the size at movable vertex i as B m_i+r_i, tracking the signed low residue r_i. The low linear charge at i is d_F(i)+Σ_(j∼i)r_j, since each old edge contributes one private page. A common value ℓ at every site cancels against any balanced sign vector. Write z_i=r_i+1; the condition becomes simply
```
A_F z = ℓ 1.
```
In fact the algorithm handles an arbitrary prescribed RHS ℓb. If t is a leaf with neighbor p, the t equation determines z_p=ℓ b_t. Delete t and p and, at each remaining neighbor v of p, replace b_v by b_v−b_t. The removed p equation recovers z_t after the rest is solved. No divisions are used. Iterate until only isolated rows remain with coefficients b'_1,…,b'_s, and let g=gcd(|b'_1|,…,|b'_s|), with g=0 for an empty list or all zeros. Then:
- Over the integers a nonzero constant level exists exactly when g=0.
- Modulo M the specified level ℓ is possible exactly when M divides gℓ.
- More generally over any commutative ring, the remaining condition is gℓ=0, since g generates the same integer ideal as the surviving coefficients.

The variable recovery runs in reverse order; a row removed by this pivot imposes no hidden integrality condition. The number of arithmetic updates is linear in the forest size (each removal visits each incident old edge only once).

For a path on n≥2 vertices, put a=ℓ−2 and x=r_1. The endpoint and interior equations generate the repeating residues (x,a+1,a−x,−1). The far endpoint requires r_(n−1)=a+1. For n≡0 (mod 4) take x=−1; for n≡2 take x=a+1; for n≡3 any x is possible; and for n≡1 the necessary and sufficient condition is ℓ=0 in the coefficient ring. The n=1 case directly requires ℓ=0. Thus at level two the specific quarter clock is one solution, not the complete list of path neutralizers.

## Subdivision hides an arbitrary prescribed dyadic depth

Let T be any tree with bipartition U,V. Subdivide every edge once to obtain F. In the A_F system the two blocks are the unsigned vertex–edge incidence matrix I of T and its transpose. The transpose equations z_u+z_v=ℓ always have a solution (assign ℓ on one shore). For the other block, multiply rows on one shore by −1. The oriented tree incidence image over any ring is precisely the zero-total subspace: one direction is sum cancellation, and leaf removal proves the other with unit pivots. Hence the complete condition is
```
(|U|−|V|) ℓ = 0.
```
For a bounded-degree example, start with a path on 2m old vertices and attach one leaf at each of the m vertices on a chosen shore. The resulting T has maximum degree three and imbalance m. After subdivision it gives a movable tree on 6m−1 vertices, still of degree at most three. Take m=2^s and prescribe ℓ=2. All moduli 2^j with j≤s+1 pass, modulus 2^(s+2) fails, and the integral system has no solution. The corresponding triangle-decorated base has maximum degree six. This separates dyadic precision from the graph’s local degree, and shows why a finite parity palette alone cannot justify exact cancellation. It does not stop one choosing the trivial level ℓ=0 or a different wire.

## Even exact neutralizers can need linear residue magnitude

Every square minor of A_F is 0 or ±1: view its positions as edges of the bipartite row–column double cover of F, a disjoint union of two forests. A selected bipartite subgraph cannot have two distinct perfect matchings, since their symmetric difference would contain a cycle. Thus, when A_F z=1 is solvable, a maximum nonsingular minor and zero free variables give an integral solution, with each |z_i| at most the rank by the cofactor formula.

This linear bound is sharp in order even at degree three. Take a rooted complete binary tree of height h as the index set. For each index i create a matched pair a_i,b_i. Add edges from a_parent to b_child. The resulting graph is a tree with a perfect matching, so its adjacency is invertible (equivalently its row–column minors of full size have the unique matching). The a-equations force z_(b_leaf)=1 and z_(b_parent)=1−Σ_child z_(b_child). Hence the unique root value is (1+2(−2)^h)/3 on a graph of 2(2^(h+1)−1) vertices. A bounded-degree forest can therefore require unbounded residue magnitude even when the nonzero level is feasible. Scaling gives the corresponding statement at any fixed nonzero integer level, including two.

## Replay and archived transfers

```javascript

function peel(n,edges){
 const N=Array.from({length:n},()=>new Set()), b=Array(n).fill(1n), alive=Array(n).fill(true), rows=[];
 edges.forEach(([u,v])=>{N[u].add(v);N[v].add(u);});
 const steps=[];
 for(;;){
    const l=N.findIndex((s,i)=>alive[i]&&s.size===1);
    if(l<0)break;
    const p=N[l].values().next().value;
    const others=[...N[p]].filter(v=>v!==l);
    steps.push([l,p,b[l],b[p],others]);alive[l]=alive[p]=false;
    for(const v of others){b[v]-=b[l];N[v].delete(p);}
 }
 for(let i=0;i<n;i++)if(alive[i])rows.push(b[i]);
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 return {g:rows.reduce(gcd,0n),rows,steps};
}
for(let n=2;n<45;n++){
 const E=Array.from({length:n-1},(_,i)=>[i,i+1]);
 if(peel(n,E).g!==(n%4===1?1n:0n))throw Error("path");
}
for(let j=0;j<=8;j++){
 const m=2**j,U=Array.from({length:2*m-1},(_,i)=>[i,i+1]);
 for(let i=0;i<m;i++)U.push([2*i,2*m+i]);
 const E=U.flatMap(([u,v],i)=>[[u,3*m+i],[v,3*m+i]]);
 if(peel(6*m-1,E).g!==BigInt(m))throw Error("modular obstruction");
}
for(let h=0;h<=8;h++){
 const n=2**(h+1)-1,E=[];
 for(let i=0;i<n;i++){E.push([i,n+i]);if(2*i+1<n)E.push([i,n+2*i+1],[i,n+2*i+2]);}
 const P=peel(2*n,E);
 const z=Array(2*n).fill(0n);
 for(const [l,p,u,v,others] of P.steps.reverse()){z[p]=u;z[l]=v-others.reduce((s,i)=>s+z[i],0n);}
 if(P.g||z[n]!==BigInt((1+2*(-2)**h)/3))throw Error("height");
 const a=Array(2*n).fill(0n);E.forEach(([u,v])=>{a[u]+=z[v];a[v]+=z[u];});
 if(a.some(x=>x!==1n))throw Error("reconstructed word");
}
console.log("43 paths, 9 subdivided caterpillars and 9 height families");
```

- The [tree-path Smith-index ladder](https://github.com/eliottcassidy2000/math/blob/098003415f9c50e17a16acb6937cab1148bc67e6/01-canon/theorems/THM-2774-tree-path-smith-index-ladder-and-binary-ternary-lattice-defects.md) separates an ambient coordinate split from a marked quotient charge. Here the matrix itself has only unit Smith pivots; the large integer sits in the *right-hand side* invariant.
- The [septimal ancestry endpoint detector](https://github.com/eliottcassidy2000/math/blob/9dbc5b7a28246f81580c6a308f7219c825d4a1da/01-canon/theorems/THM-2421-all-clock-septimal-ancestry-endpoint-event-detector.md) keeps a signed endpoint event before aggregating. Here subtracting the current leaf charge, not an unsigned boundary count, produces the exact residual.
- The [July metagraph Smith diagram](https://github.com/eliottcassidy2000/math/blob/35900f5184070c671727ac058aaa8a5d20d82f02/07-reflections/the-smith-diagram-of-the-metagraph-opus-S307.md) uses a boundary read after an elimination. There the carrier is a Laplacian; here it is the unlooped adjacency with a distinguished constant load.

The [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) is the place to reuse the distinction between low congruence and a physical signed mark. Next: which trees allow neutrality in a *fixed small signed alphabet*, not just with a magnitude bound?

## Fixed alphabet: an exact binary decomposition

For unprescribed positions on a forest, the natural physical residue alphabet {−1,0,1} at level two gives a sharper dichotomy. It works exactly when there is a set S such that **every vertex has exactly one neighbor in S** (an efficient open dominating set). Equivalently, a solution, when it exists, can use only residues −1 and +1. This does not give permission to change a payload position which was required to have residue zero.

More generally, every integer vector z with 0≤z≤ℓ and A_F z=ℓ·1 (ℓ a positive integer) is a sum of ℓ binary vectors with A_F y=1. Indeed, impose A_F y=1 and the integral box constraints
```
max(0,z_i−ℓ+1) ≤ y_i ≤ min(1,z_i).
```
The fractional point y=z/ℓ lies in the box. The block [A_F; −A_F; I; −I] is totally unimodular by the forest-minor argument above and expansion along any identity row. Hence this nonempty bounded polytope has an integral vertex, necessarily binary. The difference z−y has entries between zero and ℓ−1 and load ℓ−1, so iterate. At ℓ=2 translate back by r=z−1, and duplicate any one binary solution to obtain residues only ±1. All its tags then look identical to a plain mod-two color read, even though their signs supply the actual cancellation. More generally an integer-prescribed r=0 at a position means the two binary marks must be opposite there; the present claim does not discard those constraints.
