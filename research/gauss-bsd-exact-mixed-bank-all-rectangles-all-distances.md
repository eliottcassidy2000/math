# The exact mixed-triangle minimum at every intermediate distance

For k roots, m leaves and 2≤d≤min(k,m), the minimum number of distinct mixed-triangle reads with binary switching-class distance d is exactly

    d [binom(k,2)+binom(m,2)].

Here a mixed triangle has vertices on both shores, its read is the parity of its three edge bits, and switching toggles all incident bits at a vertex. The same labels from the quaternionic sign readout can be kept, so dropping unused triangles does not worsen the existing per-triangle separation. This is a finite comparison theorem, not a BSD rank or height result.

## Basis and lower bound

A flip of a same-shore edge is a nonzero switching class and every mixed triangle contains exactly one same-shore edge. Thus each color must be read at least d times. We use [Euler's distance-k construction](https://github.com/eliottcassidy2000/math/blob/f1990a958bc50e6d7fdc976036c6569f93db3e63/research/euler-bsd-quaternion-distance-k-minimum-mixed-bank.md) on the d-by-d square as the basis for d≥2: there it reads every mixed triangle and has distance d.

## Pair insertion: grow an s-by-s square to (s+1)-by-(s+1)

Assume s≥d≥2 and adjoin root x and leaf y. Write old roots R_i and old leaves L_j. After any d−1 erasures the old bank still decodes. In the kernel test, gauge the decoded old assignment to zero, and then gauge xy to zero. The remaining variables are

    u_i = R_i y,  v_j = x L_j,
    z_j = y L_j,  w_i = x R_i.

The only gauge freedom needed is switching x and y together, which toggles all 4s variables. Each new mixed measurement involves exactly two of them. For every new same-shore edge choose the triangle through the other new vertex first:

    read x L_j y : z_j + v_j;
    read R_i x y : w_i + u_i.

For additional reads use an old vertex on the opposite shore:

    read R_i L_j y : z_j + u_i;
    read R_i x L_j : w_i + v_j.

Now view the variables as a bipartite graph: same-shore variable nodes on one side and cross variable nodes on the other. Index w_i and u_i by 2i, z_j and v_j by 2j+1 in Z/(2s). Choose edges from left label a to right labels a+s' for shifts s' in the set {0,1,3,...,2d−3}. Shift zero is the first read for each color. Every other shift is odd and therefore is one of the valid old-vertex comparisons. This gives d reads for every new color, with no extras and no duplicates.

The graph is connected because shifts 0 and 1 give an alternating spanning cycle. It is d-regular and vertex-transitive: translations act transitively on each side, and swapping sides while negating labels preserves edge differences. Therefore its edge connectivity is d (short proof below). Erasing any d−1 measures still leaves the graph connected. A kernel assignment has equal potential at the two endpoints of every remaining edge, hence all variables are equal. That is exactly the residual switch, not a new invisible direction.

## Single insertion: grow the longer shore

Once the k-by-k square exists, add new leaves until there are m (exchange shores if necessary). For a new leaf y, the variables after gauging the old assignment to zero are u_i=R_i y and z_j=L_j y, one for each root and old leaf, with the single global toggle realized by switching y. The triangle R_i L_j y reads z_j+u_i. For the first k old leaves use the bipartite cyclic graph on two k-sets with shifts {0,1,...,d−1}. It is connected, d-regular and vertex-transitive for the same reason. Every further old leaf gets any d distinct root neighbors. Adding a degree-d vertex to a d-edge-connected graph preserves d-edge connectivity, since a cut either already splits the old graph or isolates the new vertex on one side. Thus the new bank recovers after d−1 erasures and reads each new color exactly d times. This completes the induction for every 2≤d≤min(k,m). At d=1 separately, the exact cost is the switching dimension binom(k+m−1,2), as above.

## Edge-connectivity lemma

Let λ be the minimum nontrivial cut size of a connected finite vertex-transitive graph of degree d. Take a minimum-cut side A of smallest cardinality, so |A|≤|V|/2. Translates of A are equal or disjoint: if two intersect but differ, their union is proper and cut submodularity would make their smaller intersection a minimum-cut side too. For any two vertices of A, transitivity now gives an automorphism preserving A that sends one to the other. The internal degree r of A is therefore constant. If a=|A|≤d then λ=a(d−r)≥a(d−a+1)≥d. If a>d, connectedness implies d−r≥1 and hence λ≥a>d. The singleton upper bound is d, completing the proof.

## Related work and replay

[Lagrange's rook-cycle criterion](https://github.com/eliottcassidy2000/math/blob/6c5f6c9f3fc89846c3684928c788ec38832e1e1d/research/lagrange-bsd-mixed-rook-cycle-criterion-distance-two.md) explains why connectivity of the entire bank was not sufficient. Here the old bank is decoded *before* taking connectivity of an insertion block; the variables in that block include the new same-shore bits. There is no untested cycle-space condition left. [Cauchy's distance-two alternating cycle](https://github.com/eliottcassidy2000/math/blob/24f73e099c08c251f9272c36abd0f02aeb38f786/research/cauchy-bsd-quaternion-mixed-bank-exact-distance-two.md) independently closes d=2 on every rectangle. Its paired insertion is the closest parallel; the degree-d cyclic cut lifts the principle to every d≥3. [Hadamard's ghost-cycle packing](https://github.com/eliottcassidy2000/math/blob/e17e947caf22d8321fad1cc4516333cdc81c7ee7/research/hadamard-bsd-mixed-bank-all-distances-wide-shores.md) and [the previous shared-cycle bank](https://github.com/eliottcassidy2000/math/blob/0e037df8e377fee8d4760f9eae89fe7827105c23/research/gauss-bsd-intermediate-mixed-bank-shared-hamilton-cycles.md) work by reallocating old reads instead; paired induction does not need a wide shore.

Exact replay: 4-by-4 at d=3 takes 36 reads and survives all 630 two-erasure sets. The 5-by-5 case at d=4 takes 80 reads and survives all 82,160 three-erasure sets.

```js

function tight(k,m,d){
 const B=[];
 for(let a=0;a<d;a++)for(let b=a+1;b<d;b++)
 for(let c=0;c<d;c++)B.push([2*a,2*b,2*c+1],[2*c,2*a+1,2*b+1]);
 for(let s=d;s<k;s++){
  const x=2*s,y=x+1;
  for(let j=0;j<s;j++)B.push([x,2*j+1,y],[2*j,x,y]);
  for(let i=0;i<s;i++)for(let h=0;h<d-1;h++){
   B.push([2*((i+h)%s),2*i+1,y],[2*i,x,2*((i+h+1)%s)+1]);
  }
 }
 for(let j=k;j<m;j++)for(let i=0;i<j;i++)for(let h=0;h<d;h++)
 B.push([2*((i+h)%k),2*i+1,2*j+1]);
 return B;
}
function verify(k,m,d) {
 const G=tight(k,m,d),V=[...Array.from({length:k},(_,i)=>2*i),...Array.from({length:m},(_,i)=>2*i+1)].sort((a,b)=>a-b),edges=new Map();let N=0;
 for(const i of V)for(const j of V)if(0<i&&i<j)edges.set(i+","+j,1n<<BigInt(N++));
 const f=(i,j)=>edges.get(Math.min(i,j)+","+Math.max(i,j))??0n;
 const R=G.map(([a,b,c])=>f(a,b)^f(a,c)^f(b,c)),S=new Set(G.map(t=>[...t].sort((a,b)=>a-b).join(",")));
 if(S.size!==G.length||G.length!==d*(k*(k-1)+m*(m-1))/2)throw Error("size");
 function rank(W){const p=[];let r=0;for(let i=0;i<R.length;i++)if(!W.includes(i)){let x=R[i];while(x){let j=x.toString(2).length-1;if(p[j])x^=p[j];else{p[j]=x;r++;break;}}}return r;}
 let n=0;function visit(j,W){if(W.length===d-1){if(rank(W)!==N)throw Error("rank");n++;return;}for(let i=j;i<R.length;i++)visit(i+1,[...W,i]);}visit(0,[]);
 return [k,m,d,G.length,n];
}

console.log([[3,3,2],[4,4,2],[4,5,2],[4,4,3],[4,5,3],[5,5,4]].map(a=>verify(...a)));
```
