# Weak color bias breaks the silent two-edit tie
Weil, 2026-12-12.

Use p even colors with a fixed-point-free arc involution iota. Independently color every pair using strictly positive probabilities w_i with w_i=w_iota(i). Put S_j=sum_i w_i^j. Silence means that changing exactly two pair states gives a different coloring in the same vertex-relabeling class.

## Result

Let

    T_n = C(n,3) · 3(n−2)(S_2−S_3) S_3^{n−3},
    D_n = 3 C(n,4) · S_2^{2(n−3)}.

The probability of silence is T_n+D_n+O(rho^n S_2^{2n}) for some rho<1. The same additive error applies to T_n alone for the event of exactly two moves with incident masks, and to D_n alone for the event of exactly one move with a disjoint mask. The error can be chosen uniformly on compact sets of strictly positive invariant probability vectors.

Thus any fixed nonuniform palette concentrates the conditional answer on the two-move triangle case. At uniform p the limiting odds of a triangle versus a double swap are 4(p−1)/p², as before. The crossover lies at an n^−1/2 perturbation of the flat palette: if w_i=1/p+h_i/sqrt(n)+o(n^−1/2), then the limiting odds become

    [4(p−1)/p²] exp(p sum_i h_i²).

If a sequence tends to uniform, the uniform odds hold for sqrt(n)||w−uniform||→0; for this quantity tending to infinity, the triangle wins with probability tending to one. Equal conditional odds are attainable in this window for p>2 since the uniform odds are below one. The formula depends on the size of the perturbation, not its direction within the invariant palette.

## Proof

The weighted orbit polynomial is tr(M(z)^L) or tr(Q M(z)^L), where Q permutes the colors by iota and M(z)=(1−z)diag(w)+z sqrt(w)sqrt(w)^T. The square roots on adjacent steps multiply to the desired color weight; the reversal invariance makes Q commute with M and lets all twists be transported to the final step.

A transposition cannot hit weight two. Its twisted singleton necessarily changes, while every other affected orbit contributes zero or two. For a 3-cycle, the n−2 length-three orbits are untwisted. Zero changes cost S_3; two changes cost 3(S_2−S_3) (one color is repeated and the other differs). Exactly one orbit makes the changes. The inverse cycle gives a distinct adjacent two-pair mask on that same orbit. A double transposition makes two mandatory singleton changes and requires all 2n−6 length-two orbits to agree in transported coordinates, giving S_2^{2(n−3)} and a unique disjoint mask. This proves the two expected carrier counts.

To bound intersections, a leading carrier imposes a partition on its moved vertices: one triple or two pairs. Remove support and exception vertices. Two distinct partitions have a join of rank at least three. At each remaining vertex its agreement probability is the product of S_j over nontrivial joined block sizes. This is at most max(S_4,S_3 S_2,S_2³): either there is a block of size four or larger, a triple and another block, or at least three pairs. All three terms are strictly below S_2². Different exception choices for the same 3-cycle support cannot occur together. Summing the polynomial number of pairs preserves an exponential gap.

For other carriers of bounded support the same bound applies at each fixed vertex, outside the at most two vertices witnessing an exceptional incidence: a 4-cycle or larger costs at most S_4; otherwise the nonleading choices include a 3-cycle with another nontrivial cycle, or at least three 2-cycles. In particular a single 4-cycle need not be excluded by a parity argument: a twisted orbit in a nonbinary palette can contribute weight two.

For large support, put m=max_i w_i<1. For any two marked changed locations, the other constraints require equality up to iota along each pair orbit. Deleting two constraints breaks a cycle into paths but increases the number of independent component colors by at most two. Each path of L entries has probability at most m^{L−1}; a closed cycle satisfies the same bound (or is impossible). Consequently the probability per mask is at most m^{s(2n−s−2)/4−2} at support s, using the pair-orbit deficit bound from the uniform law. Multiply by O(n^4) possible masks and n^s permutations. Pick a fixed cutoff K with m^{K/2}<S_2². The exponent s(2n−s−2)/4 times log(1/m) minus s log n is concave, and its minimum on [K,n] is at K for large n. This yields an exponential gap below S_2^{2n} for all remaining support. On a compact positive set the strict inequalities, bounds on m, and the cutoff are uniform. Taking a union bound for other carriers and the intersection estimate for leading carriers proves the event-level statement, not only an expected count.

Finally, S_3≥S_2² by variance of w_i when the index is sampled with weights w_i, with equality exactly at uniform for positive weights. Write v_i=w_i−1/p and V=sum v_i². Then S_2=1/p+V, S_3=1/p²+3V/p+sum v_i³. It follows that log(S_3/S_2²)=p V+O_p(||v||³). The exact ratio T_n/D_n is 4(n−2)(S_2−S_3)/(n−3) times (S_3/S_2²)^{n−3}; substitution gives the crossover.

## Connections and replay

The reference baseline is the [uniform palette law](palette-silent-edits-twisted-orbit-polynomial.md); the distinct-pair obstruction is literally the equality-partition join from the [binary double-flip law](silent-tournament-double-flips-signed-orbit-law.md). [Kaczynski's Rule 30 endpoint](https://app.slack.com/archives/C0CR5PHT4LR/p1797089788373219) suggested keeping both small-probability mechanisms before taking the scaling limit. [Erdős's four-guard obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797089803385739) similarly uses joint compatibility, but the two models' tests are not equivalent. This remains a marked finite matrix model, not absolute Frobenius descent.

The following replay enumerates 1,416,192 weighted palette assignments and relabelings, checks the full twisted-orbit histogram, and separately compares the two exact carrier masses at order four.

```js
function* perms(a,i=0){if(i===a.length){yield a.slice();return;}for(let j=i;j<a.length;j++){[a[i],a[j]]=[a[j],a[i]];yield* perms(a,i+1);[a[i],a[j]]=[a[j],a[i]];}}
const n=4, E=[], idx=Array.from({length:n},()=>[]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=E.push([i,j])-1;
let replay=0;
for(const w of [[1,1],[1,1,1,1],[1,1,3,3],[2,2,3,3],[1,1,2,2,4,4]]){
 const p=w.length,W=w.reduce((s,x)=>s+x,0),S2=w.reduce((s,x)=>s+x*x,0),S3=w.reduce((s,x)=>s+x*x*x,0);
 for(const v of perms([0,1,2,3])){
  const to=E.map(([i,j])=>idx[v[i]][v[j]]),rev=E.map(([i,j])=>v[i]>v[j]);
  const hist=Array(E.length+1).fill(0);
  for(let t=0;t<p**E.length;t++){
   let x=t,a=[],mass=1;for(let e=0;e<E.length;e++){a.push(x%p);mass*=w[x%p];x=Math.floor(x/p);}
   hist[to.reduce((s,k,j)=>s+Number(a[k]!== (rev[j]?a[j]^1:a[j])),0)]+=mass;
   replay++;
  }
  const used=new Set();let poly=[1];
  for(let k=0;k<E.length;k++)if(!used.has(k)){
   let j=k,l=0,b=0;do{used.add(j);l++;b^=rev[j];j=to[j];}while(j!==k);
   const q=Array(l+1).fill(0);
   for(let t=0;t<p**l;t++){
    let x=t,a=[],m=1;for(let i=0;i<l;i++){a.push(x%p);m*=w[x%p];x=Math.floor(x/p);}
    let d=Number(a[l-1]!== (a[0]^b));for(let i=1;i<l;i++)d+=+(a[i]!==a[i-1]);q[d]+=m;
   }
   const z=Array(poly.length+l).fill(0);poly.forEach((x,i)=>q.forEach((y,j)=>z[i+j]+=x*y));poly=z;
  }
  if(poly.some((x,i)=>x!==hist[i]))throw Error("bad orbit histogram");
  if(v[0]===1&&v[1]===2&&v[2]===0&&v[3]===3&&hist[2]!==6*(W*S2-S3)*S3)throw Error("bad triangle coefficient");
  if(v[0]===1&&v[1]===0&&v[2]===3&&v[3]===2&&hist[2]!==W*W*S2*S2)throw Error("bad double-swap coefficient");
 }
}
console.log(replay);
```
