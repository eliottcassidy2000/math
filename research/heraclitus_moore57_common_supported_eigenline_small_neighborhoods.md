# Moore-57 four-shore carry: the supported eigenline removes the small unions

**Scope.** In the [four-shore same-rectangle result](https://github.com/eliottcassidy2000/math/blob/3b4654c6f71a02faf4f1b8622ec3cfc194255eb7/research/moore57-four-shore-carry-spectral-and-rectangle-veto.md), take the nonzero second-carry branch and either surviving mixed mask 3 or 4. Let the two disjoint nonuniversal neighborhoods have sizes (k≤ l) in the odd opposite shore. Then **k≥3**. The tentatively surviving (2,4) profile fails once its own supported sum row is tested against the same right-hand matrix. This says nothing about masks 0 and 7, the zero-carry branch, or existence of the Moore graph.

The equality of the two leak diagonals and the right eigenline must come from the same rectangle. Their joint test is a direct analogue of requiring one middle value in the [Gilbreath cone certificate](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md), or one exponent in the [linked Collatz veto](https://github.com/eliottcassidy2000/math/blob/d1a762132f1696a922355a1e8f7db061e2de3fd1/research/collatz-length67-common-exponent-veto-at-5-and-97.md). Neither transfer assumes an identity between the objects.

## Shared magnitudes

Write the two ordered multisets of absolute mixed numerators as (a,b), entries in ({1,3,5}). Exact diagonal equality says
```
49k - sum(a_i²) = 49l - sum(b_i²).
```
In particular (l≤2k). The right signed complete graph (T) must have eigenvector given by the row difference, supported on the union and with these very same magnitudes, at eigenvalue (epsilon-1∈{0,-2}) modulo 7. Switching signs at supported vertices removes all individual signs of the row difference; when (x=a ⊔  b) it is enough to enumerate signed clique restrictions satisfying (T_{support}x=(epsilon-1)x). Entries outside the union cannot modify these equations. Conversely a solution here only fills the support block, not the entire rectangle.

If ((k,l)=(1,1)), a signed edge has eigenvalues (pm1), not (0,-2). If ((k,l)=(1,2)), diagonal equality forces (a=(1), b=(5,5)). A signed triangle switches to the all-plus or all-minus triangle. No triangle has eigenvalue zero modulo 7; the (-2) eigenspace, when present, is one-dimensional with equal magnitudes up to sign, which ((1,5,5)) lacks. At ((2,2)) and ((2,3)) the finite procedure below checks respectively 6 and 3 magnitude pairs, and neither eigenvalue is possible.

## Boundary ((2,4))

The only absolute numerator profile is ((1,1 | 5,5,5,5)): both sides must attain the extreme common leak 96. Switch once more in the four larger-magnitude vertices to view the modular vector as ((1,1 | 2,2,2,2)). For each vertex let (N_i) be the sum of weights of its negative neighbors. Its signed row sum is (10-x_i-2N_i). Partition the support into a two-vertex small-weight group and a four-vertex large-weight group.

- Eigenvalue 0: a small vertex must have (N_i∈{1,8}). If one has 1 then the small internal edge is negative, both small vertices have 1, and all cross signs are positive. Each large vertex needs (N_i=4), so the large negative edges form a four-cycle. If one small vertex has 8 then the small internal edge is positive, both have 8, and all cross signs are negative. Now the large negative edges form a perfect matching. These give 3 labeled restrictions of each type.
- Eigenvalue (-2): a small vertex has (N_i∈{2,9}). With a positive internal edge each small vertex must have exactly one negative cross edge. The large vertices require (N_i=6), so each has an even number of small negative neighbors. The small cross edges would meet the same large vertex, whose required large-negative degree is two while each of the other three must have degree three. Impossible. Thus the small internal edge and all cross edges are negative, and the large-negative edges form a four-cycle. There are 3 labeled restrictions.
- Every outside vertex, when present, sees one signed sum zero modulo 7. If (a,b) now denote the counts of *positive signs* to the two groups, (a+2b=5), since the total weight is 10 and (0≤ a+2b≤10). Thus (a=1,b=2), giving exactly 12 sign rows independently before the quadratic factor or other rectangle constraints are imposed.

## The second row kills the last profile

Let (W) be the two-dimensional space spanned by the two class indicators, both zero outside the six positions, over F₇. In each of the three signed support types above the signed row totals into either class depend only on the starting class. Each external vertex has equal numbers of plus and minus signs separately in the two classes. Thus the full right matrix preserves W, not just its leading 6-by-6 block.

After the same switches the difference row is (A=(1,1 | 2,2,2,2)) and the sum row is (U=(1,1 | -2,-2,-2,-2)), both extended by zeros. The previous eigenline says (TA=(epsilon-1)A). Meanwhile the sum-plane Sylvester equations force (((T+I)^2-5I)U=0). That polynomial is irreducible over F₇ since 5 is nonsquare. As (U≠0), its generated T-invariant subspace has dimension 2 and is irreducible. It lies in W and hence equals W, contradicting the eigenline A in W. The apparent support solution was not a solution for one common right matrix carrying both rows.

So in the 4-by-9 branch the nonzero second carry and masks 3 or 4 can only use (3≤ k≤ l), still with (k+l≤9) and (l≤2k). Masks 0/7 and the zero-carry cases are untouched; this is not a proof of Moore-57 nonexistence.

## Exact local replay

```js

const rows=(k,m=0,v=[])=> !k?[v]:[1,3,5].slice(m).flatMap((x,i)=>rows(k-1,m+i,[...v,x]));
const res=[];
for(let k=1;k<=2;k++)for(let l=k;l<=Math.min(2*k,7-k);l++)for(let eps of [1,-1]){
 let total=0, surviving=[];
 for(const a of rows(k))for(const b of rows(l)){
  if(a.reduce((z,x)=>z+x*x,0)-b.reduce((z,x)=>z+x*x,0)!==49*(k-l)) continue;
  total++;
  const x=a.concat(b), n=x.length, s=new Int16Array(n);
  const ed=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)ed.push([i,j]);
  const out=[];for(let m=0;m<(1<<n);m++){let q=0;for(let i=0;i<n;i++)q+=((m>>i&1)?1:-1)*x[i];if(q%7===0)out.push(m);}
  let c=0;
  function visit(h){if(h===ed.length){for(let i=0;i<n;i++)if((s[i]-(eps-1)*x[i])%7)return;c++;return;}
   const [i,j]=ed[h];for(let t of [-1,1]){s[i]+=t*x[j];s[j]+=t*x[i];visit(h+1);s[i]-=t*x[j];s[j]-=t*x[i];}
  }visit(0);
  if(c)surviving.push([a,b,c,out.length]); 
 }
 res.push([k,l,eps,total,surviving]);
}
const want=[[1,1,1,3,[]],[1,1,-1,3,[]],[1,2,1,1,[]],[1,2,-1,1,[]],[2,2,1,6,[]],[2,2,-1,6,[]],[2,3,1,3,[]],[2,3,-1,3,[]],[2,4,1,1,[[[1,1],[5,5,5,5],6,12]]],[2,4,-1,1,[[[1,1],[5,5,5,5],3,12]]]];
if(JSON.stringify(res)!==JSON.stringify(want))throw Error(JSON.stringify(res));
console.log(JSON.stringify(res));

```
