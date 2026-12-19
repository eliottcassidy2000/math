# The exact index budget to keep prescribed flag lifts

Extend the [label-preserving field rank test](https://github.com/eliottcassidy2000/math/blob/fdc636d3da3650e1732117071fcadc0f9a65aeeb/research/absolute-shtuka-partial-lifts-without-borrowing-membership-rank.md) and [integral priority index](https://github.com/eliottcassidy2000/math/blob/86d24c918e8a1517df113113f99018bf3fe98e3f/research/erdos-absolute-shtuka-priority-flag-integral-repair-chain-rule.md) to a finite list of **original columns that must stay exactly as given**. Work over a DVR R, with uniformizer π. The below concerns ordinary lattice adaptation, not requiring an operator-equivariant basis.

For a rationally split flag arrangement, write W_a for a joint step and W_{>a} for the sum of its strictly deeper steps. In a lattice Λ the saturated joint quotient is Q_a=(Λ∩W_a)/(Λ∩W_{>a}). Let M_a be the matrix of the proposed a-labelled columns projected into Q_a. If they come from an upstairs priority lift, complete the frame on the graded lattice using these saturated quotients. If every member of the completed frame must also lift through a prescribed full-rank actual image lattice J_a⊂Q_a, instead use J_a as the ambient atom and add its ordinary full-lift index as the baseline. This second version assumes all selected columns are actual lifts and all J_a have full rank. A deficient J_a makes a complete upstairs frame impossible regardless of budget.

## Exact additional cost

For a fixed subset C_a of original columns, denote the projected rank-k column lattice by U_a and its saturation in the ambient atom by Sat(U_a). If its images are dependent, keeping that subset in one adapted basis is impossible. Otherwise the additional index length, above the respective unprescribed optimum, is exactly the sum of length(Sat(U_a)/U_a) over the occupied atoms. Over a DVR this is the valuation of the k-th determinantal divisor of the selected columns in each atom.

Proof in one atom: let L' be any completing basis lattice in which those selected columns occur, still unmodified. Then its intersection with their rational span is exactly U_a. The finite quotient Sat(U_a)/U_a therefore injects into the ambient atom modulo L'. Conversely extend a basis of Sat(U_a) to the ambient atom; take the original columns instead of that basis and retain the complement. The resulting lattice attains that lower bound and uses the original columns as part of its basis. Doing this in all atoms and taking representatives of the new complement vectors gives a projected block-triangular flag matrix, with the original selected vectors untouched. The index multiplies the ordinary baseline by exactly the product of these extra atom indices. If full-rank actual J_a are used, representatives are taken from the corresponding upstairs intersections; the same triangular argument applies there.

## One order is optimal for every budget

Let s_(a,1)≤s_(a,2)≤… be the finite Smith valuations of M_a, computed in its chosen ambient atom. The best extra cost to keep k prescribed columns **of that label, selected from the menu**, is the sum of the first k valuations: the least valuation among all k-minors is achieved by an actual set of k columns. Moreover one can pick a nested sequence of original columns that attains this at every k.

For the nested assertion, choose a minimum-valuation entry of M_a, move its column first, and clear its row and column using only integral multiples. In the trailing block all entries still have at least that valuation, by the DVR inequality. Iterate on the trailing block; the pivot valuations are the Smith valuations by this monotonicity. For every selected prefix, all column operations affecting that prefix only add earlier pivot columns to later ones; they are invertible operations *within* that prefix. Clearing rows preserves all determinantal divisors. Thus the prefix of original columns, not a changed menu, has the asserted minimum. If pre-existing columns are mandatory rather than selectable, use the saturation cost above for their fixed subset; this nested argument concerns starts from the empty selection.

Across labels merge these sorted lists (tie-break without moving a later pivot ahead of an earlier pivot in its label). The first k items of the merged list give one nested order that minimizes extra length for every total k. In particular the zero-cost retention count is the sum of the mod-π ranks in their own ambient atoms. Over K the number with *finite* cost is the sum of the K-ranks, recovering the label-preserving field criterion. This also distinguishes linear matrix menus from unrestricted combinatorial multicovers, in which [even five reads can prevent nested optima](https://github.com/eliottcassidy2000/math/blob/41f67745179d70648f872bb1a86888e066cdf8ad/research/riemann-nested-multicover-five-read-six-mask-threshold.md).

## No simultaneous global optimality follows

In the integer one-atom menu with columns (1,0), (2,8), (3,15), the unique least-index one-column choice is (1,0), with index 1 by primitive completion. For two columns, the three absolute determinants are 8,15,6, so the least index is 6 and its pair excludes (1,0). The global determinantal gcd is 1, attained by none of the original pairs, even though a local pair of cost zero exists at every prime separately. Thus neither the global gcd nor separate local nested orders retains a common set of original columns over ℤ.

The exact integer replay compares the pivot prefixes against exhaustive minors on small menus. This is a finite retention and index theorem, not a reconstruction of cross-prime Frobenius transport.

```js
const p=2n,M=2n**35n;
const mod=x=>((x%M)+M)%M;
function val(x){if(!x)return Infinity;let s=0;for(;x%p===0n;x/=p)s++;return s;}
function inv(a){let r=M,s=a,t=0n,u=1n;while(s){const q=r/s;[r,s]=[s,r-q*s];[t,u]=[u,t-q*u];}if(r!==1n)throw a;return mod(t);}
function pick(A){
 const B=A.map(r=>r.map(mod)),n=B.length,m=B[0].length,order=Array.from({length:m},(_,i)=>i),chosen=[];
 for(let k=0;k<Math.min(n,m);k++){
  let v=Infinity,i0,j0;for(let i=k;i<n;i++)for(let j=k;j<m;j++)if(val(B[i][j])<v){v=val(B[i][j]);i0=i;j0=j;}
  if(v===Infinity)break;
  [B[k],B[i0]]=[B[i0],B[k]];
  for(const r of B)[r[k],r[j0]]=[r[j0],r[k]];
  [order[k],order[j0]]=[order[j0],order[k]];
  const scale=p**BigInt(v),a=inv(B[k][k]/scale);
  for(let i=k+1;i<n;i++){const b=mod((B[i][k]/scale)*a);for(let j=k;j<m;j++)B[i][j]=mod(B[i][j]-b*B[k][j]);}
  for(let j=k+1;j<m;j++)B[k][j]=0n;
  chosen.push(order[k]);
 }return chosen;
}
function choices(n,k,i=0){if(k===0)return [[]];return Array.from({length:Math.max(0,n-i-k+1)},(_,z)=>z+i).flatMap(j=>choices(n,k-1,j+1).map(t=>[j,...t]));}
function det(A){if(!A.length)return 1n;return A[0].reduce((s,x,i)=>s+(i%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,j)=>i!==j))),0n);}
function cost(A,J){return Math.min(...choices(A.length,J.length).map(I=>val(det(I.map(i=>J.map(j=>A[i][j]))))));}
let rng=3521;const next=()=>((rng=(1664525*rng+1013904223)>>>0)>>>15)%31-15;let tests=0;
for(let n=1;n<=3;n++)for(let m=1;m<=6;m++)for(let c=0;c<80;c++){
 const A=Array.from({length:n},()=>Array.from({length:m},()=>BigInt(next()))),C=pick(A);
 for(let k=1;k<=Math.min(n,m);k++){
  const want=Math.min(...choices(m,k).map(J=>cost(A,J))),got=k<=C.length?cost(A,C.slice(0,k)):Infinity;
  if(want!==got)throw [n,m,c,k];tests++;
 }
}
text(tests);
```
