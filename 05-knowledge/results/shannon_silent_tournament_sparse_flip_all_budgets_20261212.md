# All sparse silent tournament flip budgets have three leading carriers

December 12, 2026. Extends [Weil's two-flip law](https://github.com/eliottcassidy2000/math/commit/b3e71e74f5c1c44247e6e594fe0c045226ee6096) and [Nemenyi's single-flip test](https://app.slack.com/archives/C0CR5PHT4LR/p1797087166877299). A *silent mask* reverses a set of arcs but preserves the isomorphism class of a uniformly labeled tournament. A witness is a relabeling inducing that mask; witnesses are not counted as masks.

At odd budget \(k=2j+1\) there is asymptotically one carrier, a transposition, and one mask. At even budget \(k=2j\), \(j\ge1\), there are two carriers: a pair of inverse 3-cycles giving two distinct masks, or a double transposition giving one. For fixed \(j\),
\[
\begin{aligned}
 \Pr(\text{silent }2j+1)&\sim \frac{2}{j!}\,n^{j+2}2^{-n},\\
 \Pr(\text{silent }2j)&\sim
 8\left(\frac{3^{j-1}}{j!}+\frac{2^{j-1}}{(j-1)!}\right)n^{j+3}4^{-n}.
\end{aligned}
\]
The ratio of the two-mask carrier to the one-mask carrier tends to \((3/2)^{j-1}/j\). They tie at budget two. Double transpositions lead at budgets four, six and eight; the 3-cycle leads from budget ten on.

More precisely, use the finite-\(n\) leading contributions
\[
\begin{aligned}
T_j&=\binom n2 \binom{n-2}j\,2^{-(n-2)},\\
C_j&=\binom n3\binom{n-2}j\,3^j4^{-(n-2)},\\
D_j&=3\binom n4\binom{2n-6}{j-1}\,2^{-(2n-6)} .
\end{aligned}
\]
Then the odd probability is \(T_j+O(2^{-2n+O((k+1)\log n)})\); the even probability is \(C_j+D_j+O(2^{-3n+O((k+1)\log n)})\), with absolute constants in the exponents. For either statement the relative error is exponentially small uniformly along \(k=o(n/\log n)\), and conditional carrier probabilities are given by the corresponding proportions. In particular for even budgets with \(j\to\infty\) in that range, the inverse-cycle pair dominates.

## Matrix dictionary and primary carriers

On the upper-triangular bit vector, a vertex permutation acts by a permutation of unordered pairs plus sign corrections. Each pair orbit imposes exactly one parity condition on the reversal mask: its required parity is negative precisely when the orbit swaps the endpoints on returning. There is one such orbit per even vertex cycle (antipodal pairs in that cycle). Hence mask parity equals \(h-c\) modulo two, where the support has \(h\) vertices and \(c\) nontrivial cycles. In particular the smallest permissible positive moved rank is one at odd budget and two at even budget.

* **Transposition.** The swapped arc is always reversed. Each outside vertex independently contributes two more reversals with probability \(1/2\), if its two incidences differ. This gives \(T_j\); the mask is a central edge plus \(j\) two-edge forks attached to it.
* **3-cycle.** There are \(n-2\) relevant even-twist orbits of length three, counting the internal one. Each independently contributes two reversals with probability \(3/4\), giving \(C_j\), counted once per triple since the inverse has the same weight. The two directions give distinct masks when a nonempty proper two-element subset is flipped on an orbit. For fixed \(j\), with probability \(1-O_j(1/n)\) the internal triangle is cyclic and all \(j\) exceptions are distinct outsiders; each fork lands on two of its three vertices.
* **Double transposition.** The two swapped arcs are forced. The \(2(n-4)\) outside pair bits and the two internal cross-pair orbits each contribute two reversals with probability \(1/2\). This gives \(D_j\) and a single mask. For fixed \(j\) both internal cross-orbits are usually unchanged, and the \(j-1\) outside exceptions usually use distinct outsiders. Conditional on unchanged cross-orbits the mutual block is equiprobably constant or checkerboard. In the constant case the two individual transposition masks have disjoint supports. In the checkerboard case both individual masks reverse the same four cross-arcs, which cancel in the combined witness. Thus genuine cancellation has limiting probability \(1/2\) within this carrier, even at other fixed positive even budgets.

The count three per 4-set in \(D_j\) is the number of pairings. These are all carriers of moved rank one or two; the parity condition makes higher rank at least three or four respectively. The multiplicity of the primary witnesses is exact except on the small union of larger carriers and intersections estimated next.

## Tail and overlap control

For a permutation of support \(h\), summing over possible masks of weight \(k\) costs at most \(n^{2k}\). The probability for any one allowed mask is \(2^{-B}\), where \(B\) is the number of pairs minus the number of pair orbits, since each orbit leaves one fair bit. If \(h\le7\), its cross-orbits with fixed outside vertices already give \(B\ge(h-c)(n-h)\). For \(h\ge8\), at most \(\binom{n-h}{2}+h/2\) unordered pairs are fixed, and all others lie in orbits of length at least two. Hence \(B\ge h(2n-h-2)/4\). There are at most \(n^h\) permutations of support \(h\), and the concave expression \(h(2n-h-2)/4-h\log_2 n\) on \([8,n]\) is minimized at 8 for all sufficiently large \(n\). These estimates give exponential rate at least three for the nonprimary odd terms and four for the nonprimary even terms before the mask cost.

For intersections of distinct primary carriers take the join of their cycle partitions on the union of their supports. Every vertex outside that union, except at most \(2k\) exceptional vertices, has equal bits toward each class of the join. The join has rank at least two for two distinct primary odd carriers, and at least three for two distinct primary even carriers. Indeed a distinct partition of equal finite rank cannot have a join at that same rank. The two directions of a 3-cycle were already identified as a single carrier. Independence over ordinary outside vertices gives the claimed overlap rates; choosing the exceptional vertices and the two supports costs \(n^{O(k+1)}\). This proves both the union law and the conditional count of distinct masks.

For \(j\to\infty,\ j=o(n/\log n)\), dividing the exact binomial formulas gives \(\log(C_j/D_j)= (j-1)\log(3/2)-\log j+O(j^2/n+j/n)\), so the inverse-cycle pair dominates in this range. The argument concerns random labeled tournaments and does not assert analogous proportions in an unweighted isomorphism-class census.

## Literal checks

The replay compares every mask weight for three fixed carriers at orders 4–6 against the orbit formulas, with 101,568 tournament/carrier tests.

```js
const C=(n,k)=>{if(k<0||n<k)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return Math.round(v);};
const pop=w=>{let n=0;for(;w;w&=w-1)n++;return n;};
let samples=0;
for(let n=4;n<=6;n++){
 const E=[],id=Array.from({length:n},()=>[]);for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)id[a][b]=id[b][a]=E.push([a,b])-1;
 const N=2**E.length;
 for(const type of ['2','3','22']){
  const p=Array.from({length:n},(_,i)=>i);
  if(type==='2'||type==='22'){p[0]=1;p[1]=0;if(type==='22'){p[2]=3;p[3]=2;}}
  else{p[0]=1;p[1]=2;p[2]=0;}
  const affine=P=>{
   const dest=E.map(([a,b])=>id[P[a]][P[b]]);let neg=0;
   E.forEach(([a,b],i)=>{if(P[a]>P[b])neg^=1<<dest[i];});
   return x=>{let d=x^neg;for(let y=x;y;y&=y-1)d^=1<<dest[31-Math.clz32(y&-y)];return d;};
  };
  const f=affine(p),g=affine(p.map((_,i)=>p.indexOf(i))),h=Array(E.length+1).fill(0);
  for(let x=0;x<N;x++){
   const d=f(x),z=pop(d);h[z]++;samples++;
   if(type==='3'&&z&&d===g(x))throw Error('two inverse masks');
   if(type!=='3'&&d!==g(x))throw Error('involution');
  }
  for(let k=0;k<=E.length;k++){
   const a=type==='2'?(k%2?N*C(n-2,(k-1)/2)/2**(n-2):0):type==='3'?(k%2?0:N*C(n-2,k/2)*3**(k/2)/4**(n-2)):(k%2?0:N*C(2*n-6,k/2-1)/2**(2*n-6));
   if(h[k]!==a)throw Error('hist '+[n,type,k,h[k],a]);
  }
 }
}
console.log({samples});

```
