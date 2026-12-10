# A two-valuation multiplication-mask union has an exact torsion ladder

A single exact residue mask is torsion-free, and [stacking separate masks](hardy_stacked_mask_integral_coordinate_cover_20261210.md) is also torsion-free. A binary **union** can behave differently even when the two targets have distinct valuations and hence cannot interfere in one individual matrix entry.

Let a,b be nonzero residues modulo p^e, with s=v_p(a)<t=v_p(b)<e. Put Δ=t−s, F=φ(p^(e−s)), G=φ(p^(e−t)). For the square binary matrix `[xy mod p^e is a or b]`, the nonzero Smith factors over the integers are exactly:
- (s+1)F copies of 1;
- for each i=s+1,…,t, G copies of p^(Δ floor(i/Δ)).

Include the exponent-zero members of the second list among the units, then sort. All remaining diagonal entries are zero. The factors depend only on the valuations, not the unit parts. This does not include the residue zero, or two equal valuations.

For example the union of 1 and 2 modulo 4 has Smith entries (1,1,2,0); the union of 1 and 3 modulo 9 has six 1s and two 3s. For either odd or even modulus the characteristic drop and the torsion scale come from the same count of paths, not from any individual multiplication row.

## Proof by eliminating the fine matching

Partition rows and columns by valuations. The a-mask joins exactly pairs of shells i+j=s; its nonzero blocks pair unit labels modulo p^(e−s). The b-mask joins shells i+j=t and pairs unit labels modulo p^(e−t). On each shell with valuation ≤s, delete duplicate rows/columns by integral subtraction after grouping by fine unit labels. On shells with valuation s+1 through t group by coarse labels instead; shells past t are entirely zero. Both row and column operations are unimodular: the identical rows/columns being removed are left as zero directions. These groupings are valid for both masks since the coarse unit label is the reduction of the fine unit label.

Order fine rows by i=0,…,s, and order fine columns so column shell s−i is at position i. The fine part of the a-mask is then a direct sum of F×F permutation matrices, normalized to identity by column permutations. This normalization descends on coarse labels, since inversion and multiplication by a unit commute with reduction. On the fine part the b-mask has only edges from row index i to fine column index i−Δ, strictly below the diagonal. Thus the internal block is unit triangular and contributes (s+1)F unit Smith factors. Its inverse is an integer finite geometric series.

For an exposed row shell i>s, the unique b-edge first points to the column shell t−i. If that column still lies inside the fine part, eliminating the fine matching carries the path to row index i−Δ. Repeat until the first index i₀<Δ, when t−i₀>s and the terminal column is exposed. The number of fine elimination pivots on this path is exactly h=floor(i/Δ). The G×G block between the exposed endpoint shells is, up to sign, p^(Δh) times a permutation of the coarse labels: the successive b-edges force one coarse label at each shell, and every intermediate fine shell has exactly F/G=p^Δ choices lifting that forced label. Fine matching permutations preserve those fibers. This is exactly the unique path term in the Schur complement, including the direct weak edge when h=0. The exposed indices i=s+1,…,t form a full residue system mod Δ, so their endpoints are all distinct and these effective blocks form another disjoint matching. No cancellation or other-prime torsion is possible. These diagonal factors, sorted by exponent, are the integral Smith form.

This connects the multiplication-table side to the earlier tiling seam lesson: the first measured scale introduces unit pivots, but closing a path through a thicker measurement leaves its fiber cardinality as a new invariant. Keeping readings stacked never performs this elimination across the two scales.

## Finite replay

The following independently performs local Smith elimination and checks 427 unequal-valuation pairs at p=2,3,5,7. The integral block argument above additionally excludes torsion at other primes.

```js
const val=(x,p)=>{let k=0;while(x&&x%p===0){x/=p;k++}return x?k:Infinity};
const mod=(x,m)=>(x%m+m)%m;
function inverse(a,m){let x=1,y=0,b=m;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}if(a!==1)throw Error("nonunit");return mod(x,m)}
function smithAtP(A,p,L){const m=p**L,n=A.length,out=[];for(let j=0;j<n;j++){
 let v=Infinity,r=-1,c=-1;
 for(let i=j;i<n;i++)for(let k=j;k<n;k++){const w=val(A[i][k],p);if(w<v){v=w;r=i;c=k}}
 if(!Number.isFinite(v))break;
 [A[j],A[r]]=[A[r],A[j]];for(let i=j;i<n;i++)[A[i][j],A[i][c]]=[A[i][c],A[i][j]];
 const scale=p**v,m0=m/scale,iv=inverse(A[j][j]/scale,m0);
 for(let i=j+1;i<n;i++){const t=mod((A[i][j]/scale)*iv,m0);if(t)for(let k=j+1;k<n;k++)A[i][k]=mod(A[i][k]-t*A[j][k],m)}
 out.push(v);
}return out;}
const expected=(p,e,s,t)=>{const d=t-s,F=(p-1)*p**(e-s-1),G=(p-1)*p**(e-t-1),z=Array((s+1)*F).fill(0);for(let i=s+1;i<=t;i++)z.push(...Array(G).fill(d*Math.floor(i/d)));return z;};
let cases=0;
for(const [p,e] of [[2,2],[2,3],[2,4],[2,5],[3,2],[3,3],[3,4],[5,2],[7,2]]){
 const n=p**e;
 for(let a=1;a<n;a++)for(let b=1;b<n;b++){
  const s=val(a,p),t=val(b,p);if(s>=t)continue;
  if(n>30 && (a/p**s>4 || b/p**t>4))continue;
  const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+([a,b].includes(i*j%n))));
  const x=smithAtP(A,p,e+1),y=expected(p,e,s,t);if(x.join()!==y.join())throw Error([p,e,a,b,x,y]);cases++;
 }
}
console.log(cases);
```
