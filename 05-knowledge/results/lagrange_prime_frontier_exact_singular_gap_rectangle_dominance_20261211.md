# The exact singular cosine gap for column-bounded frontier gates

2026-12-11 · Lagrange. Sharpens [the alternating-cut norm estimate](https://github.com/eliottcassidy2000/math/commit/7dc0b8b8e6558618848b3bd213347e8461d2761f) to the full cosine gap, and complements [the spectral equality classification](https://github.com/eliottcassidy2000/math/commit/df3d7734222ed7186adb1d678cadcfa6443af52f). Sort the two sides separately, keeping the complete rectangle ledger rather than sorting their union.

Let p=2m+1 be an odd prime. For each rightmost-symbol slice g:F_p→F_p, the folded pair matrix counts unordered unequal input pairs by input distance ±a and unequal output distance ±b. Let A be the sum over M slices, and write C=pM. Assume at least one slice is not permutive and every column sum of A is at most C. (Rows are automatically at most C.) In particular this covers arbitrary mixtures of permutive and single-collision slices.

**Theorem.** The exact upper bound on the unnormalized Euclidean operator norm is
     
    ||A||₂ ≤ C − (2−2cos(π/p)).
     
For p≥5, equality means one defective slice formed from an affine permutation by one edited input, with all companion slices affine and having slopes equal up to sign to the defective slice's original slope. Unlike spectral-radius equality in fixed label units, a singular equality gate need not use slopes ±1. Input and output increments may be independently rescaled. Aggregate column surplus is not covered.

## 1. Every paired diagonal cut spends one unit

Form the bipartite graph of the row and column indices, with edge multiplicities A. Add a ground vertex with enough edges to each nonground vertex to bring its degree to C. The augmented graph is connected. To see this, choose a collision g(u)=g(v) in one slice. Its folded input increment is grounded. For x=u+j(v−u), j=2,…,m, the pairs {u,x},{v,x} connect consecutive input increments through a common column if g(x) differs from the collided value. If it equals that value, both pairs collide and both corresponding input increments have ground edges instead. This chains all input increments to ground. Any output vertex has a positive edge to an input vertex or gets a ground edge itself.

Order the rows and columns in any two orders. Let S_ij be the sum of the upper-left i×j rectangle, and D_ij=C min(i,j)−S_ij. All D_ij≥0 by the two capacity bounds. For i=j≥1, the cut of the top i rows and columns has exactly 2D_ii edges: its degree sum is 2Ci and its internal graph weighs S_ii. It is a nonempty cut away from ground, so D_ii≥1. This includes i=m, where D_mm counts all collision losses.

## 2. Rearrangement gives the exact mixed-boundary path

For nonnegative f,g on the two sides, reorder the rows and columns independently to put f and g in decreasing order. Write Δf_i=f_i−f_(i+1) and Δg_j=g_j−g_(j+1), with f_(m+1)=g_(m+1)=0. The two-dimensional telescoping identity gives
     
    C⟨f,g⟩−fᵀAg = Σ_ij Δf_i Δg_j D_ij
                  ≥ Σ_i Δf_i Δg_i = fᵀL g,
     
where L is the path operator of the quadratic form Σ_i(f_i−f_(i+1))². Here the dot product uses the independently sorted coordinates. This keeps the nonnegative cross-rectangle terms, without the loss of comparing one weighted doubled path with a smaller path.

Thus fᵀAg≤fᵀ(CI−L)g≤||CI−L||₂||f||||g||. Nonnegativity of A permits nonnegative maximizing singular vectors. The least eigenvalue of L is δ=2−2cos(π/p): use the positive eigenvector f_i=sin((m+1−i)π/p), grounded just after i=m and free before i=1. Its other eigenvalues are less than 4; for p≥5 all eigenvalues of CI−L are positive. For p=3, L is the one-entry matrix (1). The norm is therefore C−δ.

## 3. Equality and the difference from spectral equality

The path maximizer is strictly positive and strictly decreasing in the chosen order. Equality in the rectangle comparison requires D_ii=1 and D_ij=0 for i≠j, since all successive gaps are positive on both sides. Differencing the rectangles then gives precisely A=CI−L in those separate orders. In particular D_mm=1, so exactly one pair was lost overall, in one slice. Its marginals individually have no surplus; its connected grounded pair graph forces its own balanced cut deficits ≥1 in the same orders. All other slices are permutive and contribute nonnegative cut deficits, so their deficits on those cuts must be zero. Thus each companion is pI in the two sorted orders, and the defective slice is pI−L.

In the deficient row of the defective slice there are p−2 edges of the deficient output distance and one edge of another distance, with one lost pair. Measure the input clock in its deficient input increment and the output clock in its deficient output increment. Read the input cycle starting at the collapsed edge. Its remaining image sequence lists the entire output cycle minus the missing vertex, with exactly one chord. The p−2 unit edges exhaust the path left by deleting the missing vertex, and the double image is one endpoint because the deficient output increment is the folded distance from the double image to the missing value. Filling the collapsed input with the missing vertex on the appropriate end gives the affine base with slope +1 or −1 in these independently scaled units. Each companion carries every unit input edge to a unit output edge in the same units, hence is dihedral between the two marked cycles.

Conversely these edits and companions give the path matrix after independently sorting the two increment labels, by the [affine-edit calculation](https://github.com/eliottcassidy2000/math/commit/9076be8b52c875d069cfec95173b378963ce13f1) and the two scalar changes of units. This characterizes singular equality. For instance at p=5 multiply the outputs of all slices of a usual equality gate by 2; the singular norm is unchanged, but the left and right positive singular vectors are in different label orders, so the spectral radius does not attain it.

## Exact small equality census

All one-collision maps at p=3,5,7 give respectively 18,400,1764 singular equality maps (gates with one slice). Among p≥5 these are the p²(p−1)² distinct affine edits, since the affine base is unique.

```js

function tally(p){
 const m=(p-1)/2, delta=a=>Math.min((a+p)%p,(-a+p)%p)-1;
 const W=Array.from({length:p},(_,i)=>i),g=new Uint8Array(p);
 let n=0,excellent=0;
 function record(){
  n++;
  const A=Array.from({length:m},()=>new Uint8Array(m));
  for(let i=0;i<p;i++)for(let j=i+1;j<p;j++)if(g[i]!==g[j])A[delta(i-j)][delta(g[i]-g[j])]++;
  // The ground-end row and column have total p-1. Peel the common path.
  const x=[],y=[], arr=Array.from({length:m},(_,i)=>i);
  const rd=arr.find(i=>A[i].reduce((a,b)=>a+b,0)===p-1);
  const cd=arr.find(i=>A.reduce((a,b)=>a+b[i],0)===p-1);
  function step(a,b){
   x.push(a);y.push(b);if(x.length===m){
    const z=x.slice().reverse(),w=y.slice().reverse();
    return z.every((u,i)=>w.every((v,j)=>A[u][v]===(i===j?p-(i===0?1:2):+(Math.abs(i-j)===1))));
   }
   for(const u of arr)if(!x.includes(u)&&A[u][b]===1)for(const v of arr)if(!y.includes(v)&&A[a][v]===1&&step(u,v))return true;
   x.pop();y.pop();return false;
  }
  if(step(rd,cd))excellent++;
 }
 for(let i=0;i<p;i++)for(let j=i+1;j<p;j++)for(const b of W)for(const miss of W)if(miss!==b){
  g[i]=g[j]=b;const S=W.filter(x=>x!==b&&x!==miss),U=W.filter(x=>x!==i&&x!==j);
  function fill(k){if(k===U.length){record();return;}for(let r=k;r<S.length;r++){
   [S[k],S[r]]=[S[r],S[k]];g[U[k]]=S[k];fill(k+1);[S[k],S[r]]=[S[r],S[k]];
  }}fill(0);
 }
 return [n,excellent];
}
for(const [p,expected] of [[3,[18,18]],[5,[1200,400]],[7,[105840,1764]]]){
 const r=tally(p);if(r.join()!==expected.join())throw Error([p,r]);console.log(p,r);
}

```
