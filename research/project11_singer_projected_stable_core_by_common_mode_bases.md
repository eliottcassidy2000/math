# The projected Singer stable core is an intersection over common mode bases

This extends the [two-matroid visible rank formula](https://github.com/eliottcassidy2000/math/blob/858cd48c6c6a83c87d9cd45a16792f2e338db8c5/research/ramanujan_project11_singer_projected_rank_matroid_intersection_20261215.md), with exactly its assumptions: E=F_(q^r), primitive α, u_x=Σc_j x^(q^j) with all c_j≠0, and physical q-Frobenius sends u_x to u_(αx). Let A_(i,j)=x_i^(q^j), B_(l,j)=b_l^(q^j). Let W be the physical row space of (u_(x_i b_l)), of rank t. The stable core is the intersection of all field-conjugate W. Work over the compositum of the physical field and E for comparisons. The ambient coordinate labels l are fixed. This is a supplied finite Singer chart, not a certificate for an integral pivot of the source theorem.

For a size-t common independent set J of A and B, define V_J to be the span over E of the transposed B columns with those labels. The E-form of the stable core is exactly the intersection of the V_J. For t=0 this gives zero. In particular, the stable core and visible rank need not have the same dimensions, but computing the core does not require the physical field either.

## Proof

Test a rational row v in F_q^m for membership in W by augmenting the physical matrix by v; all (t+1)-minors must vanish. Minors not using v already vanish. In any remaining minor, substitute z x_i in its t phase rows, keeping v fixed. The coefficient at the distinct exponent Σ_(j∈J) q^j is, up to sign, det A_(I,J) times the determinant of the t transposed B columns and the last row v on the selected coordinates, times Πc_j. All exponents are positive for t>0 and below q^r. As v is rational, a zero determinant at z=1 yields zeros at every primitive-cycle substitution by covariance, and at zero by positive degree. Therefore these coefficients must vanish individually. For each J with A-rank t at least one choice of I has nonzero determinant. A B-dependent J gives no condition; for all the other J, the vanishing of every augmented B minor says exactly v∈V_J. This establishes equality on rational points.

The conjugate-intersection core is Frobenius-invariant, as is the small-field intersection (coefficient Frobenius permutes the mode labels j cyclically and hence permutes the common bases). Each invariant space has a rational reduced row-echelon matrix by uniqueness. Equality on rational points therefore determines both full spaces, after extension of scalars. No assumption of linear disjointness of the fields is needed.

## Polynomial core extraction

Start with V_J for any common independent set of size t (ordinary linear matroid intersection). For a nonzero basis vector v of the current candidate space, project the B columns to the quotient by the line Ev. Run the same two-matroid intersection, using the original A and the quotient-B columns. A common independent set of size t exists exactly when some original V_J excludes v. In that case shrink the candidate by intersecting it with this V_J. If none of the candidate's basis vectors can be excluded, every candidate vector is in all V_J and the computation stops. Every successful shrink reduces dimension; at most t are needed. The small-field computation is polynomial and returns a rational basis by row reduction. This answers the stable-core question but does not choose a common upstream lift.

The following uses the rank-four binary physical field only to cross-check the formula. In 512 bank/read pairs, all 53,176 binary rows checked by physical augmentation agreed with the intersection test. The quotient oracle is not needed for the brute small-r replay.
```js
function field(q,poly){let mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=poly}return z},fr=(a,i)=>{while(i--)a=mul(a,a);return a};return {mul,fr}}
const E=field(16,19),K=field(32768,32771);
const cyc=[1],U=[2];for(let i=1;i<15;i++){cyc.push(E.mul(cyc.at(-1),2));U.push(K.fr(U.at(-1),1))}
const u=Array(16).fill(0);cyc.forEach((x,i)=>u[x]=U[i]);
function rank(A,mul){if(!A.length)return 0;A=A.map(x=>x.slice());let n=0;for(let k=0;k<A[0].length;k++){let p=A.findIndex((x,i)=>i>=n&&x[k]);if(p<0)continue;[A[n],A[p]]=[A[p],A[n]];for(let i=n+1;i<A.length;i++)if(A[i][k]){let a=A[n][k],b=A[i][k];for(let t=k;t<A[0].length;t++)A[i][t]=mul(a,A[i][t])^mul(b,A[n][t]);}n++;}return n}

let rng=333, rnd=()=>rng=(Math.imul(rng,1664525)+1013904223)>>>0;
let pts=0;
for(let s=0;s<512;s++){
 const A=cyc.filter(()=>rnd()>>>31).slice(0,8),B=cyc.filter(()=>rnd()>>>31).slice(0,7);
 if(!B.length)continue;
 const R=A.map(x=>B.map(y=>u[E.mul(x,y)])), t=rank(R,K.mul), tests=[];
 for(let m=0;m<16;m++){
  const J=[0,1,2,3].filter(j=>m>>j&1);
  if(J.length!==t||rank(A.map(x=>J.map(j=>E.fr(x,j))),E.mul)!==t)continue;
  const V=J.map(j=>B.map(b=>E.fr(b,j)));
  if(rank(V,E.mul)===t)tests.push(V);
 }
 for(let v=0;v<(1<<B.length);v++){
  const x=B.map((_,i)=>(v>>i)&1), core=rank([...R,x],K.mul)===t;
  const predicted=tests.every(V=>rank([...V,x],E.mul)===t);
  if(core!==predicted)throw [A,B,x,core,predicted];pts++;
 }
}
console.log(pts);
```
