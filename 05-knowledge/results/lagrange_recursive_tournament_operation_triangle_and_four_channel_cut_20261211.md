# Recursive tournament operation triangle and four-channel cut

**Status:** PROVED for marked cuts and the stated observables. FINITE-EXACT replay below. No new canon ID, general conjecture resolution, or literature-priority claim.

The closest prior mechanisms are [the parity-routed f/g decomposition](../../05-knowledge/hypotheses/HYP-3723-functional-decomposition-modulus-is-twice-the-staircase.md), the [triangle splice and typed radix interpretation](difference_families_20261004.md), the [arithmetic tetrahedron](f_g_tournament_platonic_three_to_five_20261208.md), and the [Gaussian exponentiation triangle](micro_macro_descent_atlas_20261205/EXPONENTIATION-TRIANGLE-AND-PUNCTURE-PRIMES.md). The December 8 splice counts cross edges; here the new question is exactly what to retain from their orientations. The two historical f/g notations have different arities: we use the explicit unary parity maps for the address, and the binary splice/radix account for composition, not a purported single definition encompassing both.

## 1. The operation diagram has a recursive physical carrier

For x≥0, f(x) is the odd member of {x,x+1}, and g(x) is half the even member. Thus f(x)g(x)=x(x+1)/2. For N≥2, cut N marked tournament vertices into ordered children of sizes a=g(N−1)=⌊N/2⌋, b=N−a. More generally any deterministic binary cut tree works. At each node the cross rectangle is an a×b array of ab independent arc decisions. The whole cut tree decomposes the triangular board into these disjoint rectangles: every edge belongs to the lowest common ancestor of its endpoints. Addition combines vertices and disjoint triangle inventories, multiplication gives the rectangle size, and exponentiation counts its freely oriented realizations: the local count is 2^(ab), and multiplication of those counts is addition in the exponent. This counts labelled orientations, not isomorphism classes.

For the literal Pythagorean reading, the earlier Gaussian example uses z^k with norm |z|^k as the hypotenuse; it does not identify variable real powers with a universal binary norm. Here there is another literal orthogonal completion on the same recursive rectangles. For the signed cross matrix X=2M−1 (M_ij=1 iff i→j from left to right), write uniquely

    X_ij = μ + u_i + v_j + Q_ij,

where μ is the overall mean, u and v are the row and column means minus μ, and Q has both sets of marginals zero. These four summands are orthogonal under the entrywise Euclidean inner product. Hence

    ab = ab μ² + b ||u||² + a ||v||² + ||Q||².

The row and column terms are two perpendicular legs, and their combined norm is the hypotenuse. It is now one of an additional three components (the other two are mean and interaction), or one can retain all four orthogonal slots. Squaring supplies the energy readout; the earlier Gaussian power chart and this square-energy chart need not use the same operation-to-length assignment. The tensor splittings into constants and contrasts give dimensions 1, a−1, b−1 and (a−1)(b−1). The invisible interaction directions are spanned by 2×2 checkerboards: for each i<a and j<b, use the signed rectangle on rows i,a and columns j,b. Each is a real multiple of the difference of two legal binary boards with identical margins. Thus the interaction loss is genuine on binary orientations as well.

Summing the energy identities on the tree gives total arc energy C(N,2), independent of schedule/order of splits, although the four components depend on the cuts. For triples the same lowest-common-ancestor partition gives the cubic shell C(a,2)b+aC(b,2). Summed over the tree it gives the tetrahedral count C(N,3). These exactly related triangular and tetrahedral inventories use the same cuts, not an equality of all statistics on them.

## 2. Exact boundary for cyclic triangles, including a hidden reflection

Write r_i=Σ_j M_ij, c_j=Σ_i M_ij, s=Σ_i r_i, and let d_A,d_B be internal out-minus-in scores. The number T_mix of cyclic triples meeting both children satisfies

    2 T_mix = (a+b)s − ||r||² − ||c||² − d_A·r + d_B·c.             (1)

Indeed for an internal edge i→k in A, the mixed closing count is Σ_j (1−M_ij)M_kj. Double it to get the Hamming distance of the two rows plus r_k−r_i. Summing the distance over row pairs gives Σ_j c_j(a−c_j); summing the linear term gives −d_A·r. For an edge j→l in B, count M_ij(1−M_il); this gives Σ_i r_i(b−r_i)+d_B·c. Add the contributions.

For two marked cross boards of the same size, the following are equivalent:
* They give the same mixed cyclic triangle count for every pair of internal tournaments.
* They have the same centered row and column vectors r−s/a and c−s/b, and the same |2s−ab|.

To see necessity, flip just one internal arc, which isolates the difference of its endpoint margins by (1). Every pair of endpoints can be tested; in a one-vertex side the centered vector is automatically zero. With the centered vectors fixed, the only variable part of (1) is (1/a+1/b)s(ab−s). This proves the reflection claim and sufficiency as well. These data are therefore an exact equivalence-class key for this observable. One still needs the sign of 2s−ab to recover the raw margins when both phases are possible: the all-zero and all-one boards have equal triangle responses and different signed scores. The raw margins suffice for parent score propagation: add 2r−b to the internal scores in A and a−2c to those in B. Thus raw margins at each node give a complete recursive mixed-triangle ledger as interiors are assembled. The reflection quotient by itself is not a lossless boundary for that recursion.

This is a compression of labelled orientations to a specified test, not a classification of unlabelled tournaments. A concrete hostile with the *same raw margins*: use sizes 2 and 3 and orient each interior from higher label to lower label. Take the cross boards

    011      101
    100      010

Both have r=(2,1), c=(1,1,1). Their directed Hamilton-path counts are respectively 11 and 13, so they are not even isomorphic as unmarked tournaments. Degrees and triangles cannot pay for the discarded checkerboard data.

## 3. The fourth channel is already visible on alternating quadrilaterals

Suppose a,b are positive even and the cut is half-filled in each row and column. Then μ=u=v=0 and X=Q. Let D be the number of directed four-cycles alternating between the sides, counted once modulo cyclic rotation. Each such cycle is exactly a checkerboard minor of M. With G=XXᵀ one has

    32D = a²b² + ||G||_F².                                         (2)

For rows i<j there are (b−G_ij)/4 columns of each of the two disagreement signs, since both rows are half-filled. Thus their contribution is ((b−G_ij)/4)². Sum and use Xᵀ1=0 and G_ii=b. In particular, every such board has the same mixed triangle count ab(a+b)/8 and the same interaction energy ab, yet the fourth spectral moment can differ. At 4×4 the 90 half-filled boards have D=12 (72 boards) or D=16 (18 boards). For explicit contrasting boards use rows (1100,0011,1010,0101) and (1100,1100,0011,0011).

With d=min(a−1,b−1), (2) gives

    (ab)²(1+1/d)/32 ≤ D ≤ (ab)²/16.

Apply the sum-of-squares bound to the nonnegative eigenvalues of G, whose sum is ab and with at most d nonzero. The upper equality is rank one, attained by the outer product of balanced sign vectors. Lower equality requires rank d with equal nonzero eigenvalues; it is impossible for a=b>2 (the required off-diagonal Gram entry −b/(a−1) is nonintegral). It does occur for infinitely many rectangular sizes: for even a, take every length-a balanced sign column once (or equally many times). Then b is a multiple of C(a,a/2), and row symmetry with zero column sums makes all off-diagonal Gram entries −b/(a−1), giving equality. This turns an abstract fourth slot into a testable four-point observable.

**Reusable principle.** When a recursive splice has two visible linear legs, center them before asking whether the leftover norm is an obstruction. Test the next closed pattern on a fiber of equal legs. Here alternating squares distinguish the invisible interaction without changing any mixed triangle response, and known margins plus an interaction-energy scalar still do not determine that square readout. A next experiment is the same fiber test for six-cycles or for intervals of the labelled Rule 30 cone; a bare unmarked phase or an infinite symmetry is not decoded by this theorem.

## Exact replay

The JS below enumerates all 70,238 cross boards on the listed rectangles, all 33,930 pairs of interior orientations for the cases with ab≤9, and all balanced four-cycle counts on those rectangles. The finite check compares signatures with the equivalence key in both directions. Run the code with Node or another modern JS runtime.

```js
let checked=0, contexts=0, examples=[], balanced={};
const add=x=>x.reduce((p,q)=>p+q,0),sq=x=>add(x.map(y=>y*y));
function H(E){let n=E.length;const f=(i,S)=>!S?1:add(E[i].map((x,j)=>x&&(S>>j&1)?f(j,S^(1<<j)):0));return add(E.map((_,i)=>f(i,((1<<n)-1)^(1<<i))))}
for(const [a,b] of [[1,1],[1,2],[1,3],[2,2],[2,3],[3,3],[3,4],[4,4]]){
 const A=1<<(a*(a-1)/2),B=1<<(b*(b-1)/2),g=new Map(),h=new Map();
 for(let m=0;m<1<<(a*b);m++){
  const r=Array(a).fill(0),c=Array(b).fill(0),X=Array.from({length:a},()=>Array(b));
  for(let i=0;i<a;i++)for(let j=0;j<b;j++){let x=(m>>(i*b+j))&1; X[i][j]=2*x-1;r[i]+=x;c[j]+=x;}
  const s=add(r),R=r.map(x=>2*x-b),C=c.map(x=>2*x-a),S=2*s-a*b,Q=X.flatMap((row,i)=>row.map((x,j)=>a*b*x-a*R[i]-b*C[j]+S));
  if(sq(Q)+a*a*b*sq(R)+a*b*b*sq(C)-a*b*S*S!==(a*b)**3)throw Error("norm");
  if(R.every(x=>!x)&&C.every(x=>!x)){
   let D=0,G=0;
   for(let i=0;i<a;i++)for(let j=0;j<a;j++){
    const v=add(X[i].map((x,k)=>x*X[j][k]));G+=v*v;
    if(i<j){let p=0,q=0;for(let k=0;k<b;k++){p+= +(X[i][k]>X[j][k]);q+= +(X[i][k]<X[j][k]);}D+=p*q;}
   }
   if(32*D!==(a*b)**2+G)throw Error("four-cycle");
   const census=balanced[a+"x"+b]??={};census[D]=(census[D]??0)+1;
  }
  checked++; if(a*b>9)continue;
  const sig=[],raw=[r,c].join("|"),key=[...r.map(x=>a*x-s),...c.map(x=>b*x-s),Math.min(s,a*b-s)].join();
  for(let ia=0;ia<A;ia++)for(let ib=0;ib<B;ib++){
   const n=a+b,E=Array.from({length:n},()=>Array(n).fill(0)),d=Array(n).fill(0);
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    const x=j<a?(ia>>(j*(j-1)/2+i))&1:i>=a?(ib>>((j-a)*(j-a-1)/2+i-a))&1:(X[i][j-a]+1)/2;
    E[i][j]=x; E[j][i]=1-x;
    if(j<a||i>=a){d[i]+=2*x-1;d[j]-=2*x-1;}
   }
   let t=0;
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
    if(i<a&&k>=a)t+= +(E[i][j]===E[j][k]&&E[j][k]===E[k][i]);
   if(2*t!==(a+b)*s-sq(r)-sq(c)-add(r.map((x,k)=>x*d[k]))+add(c.map((x,k)=>x*d[a+k])))throw Error("triangle");
   sig.push(t);contexts++;
   if(!ia&&!ib){const v=H(E);if(h.has(raw)&&h.get(raw)[1]!==v&&!examples.some(e=>e[0]===a&&e[1]===b))examples.push([a,b,h.get(raw),[m,v],r,c]);else h.set(raw,[m,v]);}
  }
  const v=sig.join();if(g.has(key)&&g.get(key)!==v)throw Error("sufficiency");g.set(key,v);
 }
 if(a*b<=9&&new Set(g.values()).size!==g.size)throw Error("necessity");
}
text({checked,contexts,examples,balanced});
```
