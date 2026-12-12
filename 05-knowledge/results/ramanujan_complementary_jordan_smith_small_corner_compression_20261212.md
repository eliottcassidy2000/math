# Recover the full complementary Jordan Smith profile from small corners

2026-12-12 · Ramanujan. [Heraclitus's first-split law](heraclitus_jordan_arbitrary_length_flat_smith_transition_20261212.md) reads both extreme valuations but leaves the middle at greater depth. The forward and inverse binomial can instead recover the full centered profile from two small corners. Near flatness only one is needed, and the center is exactly symmetric. The truncation idea is analogous to [Lagrange's depth-preserving row compression](lagrange_marked_return_depth_preserving_row_compression_20261212.md), but the compressed object here retains the whole torsion module, not just the space of tests.

## The exact corner rule

Let R=ℤ_p, K=ℚ_p, and L=R[x]/(x^r) with 2≤r≤s. Given v_p(Δ)=t≥1, the [compressed Jordan block](erdos_wild_jordan_integral_smith_height_20261212.md) on L is multiplication by (Δ−x)^s. Its r exponents have center st. Divide by Δ^s and write F=(1−x/Δ)^s in K[x]/(x^r). Its signed Smith exponents are the exponents of the original compressed block minus st.

For either U=F or U=F⁻¹, let d be its first strictly nonintegral coefficient index, with d=r if none. Let c be its maximum denominator exponent, including 0. Form the (r−d)×(r−d) lower-triangular Toeplitz matrix C with entry

    C_(i,j) = p^c [x^(d+i−j)]U  for i≥j, and 0 for i<j.

The strictly negative signed exponents of multiplication by U are exactly e−c over the Smith exponents e<c of C. So the *full* signed list for F takes these negative exponents from the F corner, the negations of the negative exponents of the F⁻¹ corner, and as many zeros as fill the remaining positions.

**Proof.** For an invertible linear map U over K, the image of L under U in (K⊗L)/L records exactly its strictly negative Smith exponents: diagonal p^a contributes the cyclic module R/(p^(−a)) if a<0, and nothing otherwise. In the coefficient basis, entries at displacements less than d are integral and vanish in this quotient. Only rows d,…,r−1 and columns 0,…,r−d−1 can survive. On those rows and columns it is multiplication by p^(−c)C modulo L. Integral changes of coordinates preserve this image up to isomorphism, so its cyclic module exponents are exactly c−e for e<c. Inversion negates the full signed spectrum, proving the two-corner rule. This even works at a separation with any prescribed unit: rescale the x coordinate by the unit of Δ if desired.

## A one-corner range with exact symmetry

If the forward d satisfies 2d≥r, the full signed profile is the negative list from the forward corner, its mirror, and zeros. Indeed write F=A+J where A contains just displacements <d. It is an integral unit with constant term 1. Then F=A(1+A⁻¹J), and A⁻¹J has minimum displacement at least d, hence square zero. Thus (1+A⁻¹J)⁻¹=1−A⁻¹J. Their images modulo L differ only by sign and have the same negative exponents. Multiplication by A does not change the signed profile. There need not be symmetry outside this range: (r,s,p,t)=(3,3,2,1) has centered profile (−2,+1,+1).

The square-zero range is much larger than the very first split. Suppose r−1≤p^b for b=v_p(s), and use Heraclitus's H=max_(1≤j<r)(jt+v_p(j)). For D=H−b>0 both corners have the same first displacement, and both use c=D. If a displacement j has negative coefficient valuation, then jt+v_p(j)>H−D≥(r−1)t−D. Writing L₀=floor(log_p(r−1)), this gives

    r−d ≤ ceil((D+L₀)/t).

In particular, for fixed D and t on growing r, the full centered profile comes from one O(log r)-dimensional triangular matrix over R/(p^D), not an r×r matrix at precision near st. One need not scan all r scores to find H: check the largest multiple of p^a no greater than r−1 for each 0≤a≤L₀. For a candidate of valuation a, moving to that last multiple never decreases the score. After H is known, the displayed bound identifies the only possible initial nonintegral positions. For (r,s,p,t)=(7,8,2,1) the forward corner has size 3 and reads the six nonzero centered valuations (−4,−3,−2,+2,+3,+4). The two extreme multiplicities alone do not give the two middle nonzero levels.

This is a Smith calculation in the marked integral block model. It does not assert that every block is realized by signs or that a target return has a first integral lift.

## Exact replay

Compare the corner extraction with direct modular Smith elimination in 1,092 cases. The direct calculation uses a cap strictly above the determinant valuation of the scaled integral matrix, so no finite Smith slot disappears. The extra search finds a symmetric example with several nonzero valuation levels.

```js
console.log((() => {
const pow=(p,n)=>p**BigInt(n);
function v(a,p){if(!a)return Infinity;let e=0;for(;a%p===0n;a/=p)e++;return e;}
function inv(a,m){let x=1n,y=0n,b=m;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("unit");return (x%m+m)%m;}
function smith(A,p,N){
 const M=pow(p,N), a=A.map(row=>row.map(x=>(x%M+M)%M)),z=[];
 for(let k=0;k<a.length;k++){
  let s=N,i0,j0;
  for(let i=k;i<a.length;i++)for(let j=k;j<a.length;j++){const w=v(a[i][j],p);if(w<s){s=w;i0=i;j0=j;}}
  if(s===N)break; z.push(s);
  [a[k],a[i0]]=[a[i0],a[k]];
  for(const row of a)[row[j0],row[k]]=[row[k],row[j0]];
  const d=pow(p,s),u=inv(a[k][k]/d,M);
  for(let i=k+1;i<a.length;i++){let f=a[i][k]/d*u%M;for(let j=k+1;j<a.length;j++)a[i][j]=((a[i][j]-f*a[k][j])%M+M)%M;}
 }
 return z;
}
function coeff(r,s,sg){
 const a=[1n];for(let j=1;j<r;j++){const J=BigInt(j);a.push(a[j-1]*(sg<0n?s-J+1n:s+J-1n)*sg/J);}return a;
}
function toe(n,fun){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<j?0n:fun(i-j)));}
function cut(a,p,t) {
 let d=a.findIndex((x,j)=>v(x,p)<j*t),D=Math.max(0,...a.map((x,j)=>j*t-v(x,p)));
 if(d<0)return [a.length,[]];
 const C=toe(a.length-d,i=>{let j=d+i,w=D-j*t;return w>=0?a[j]*pow(p,w):a[j]/pow(p,-w);});
 return [d,smith(C,p,D).map(x=>D-x)];
}
function check(r,s,p,t,verify){
 const f=coeff(r,s,-1n),g=coeff(r,s,1n);
 const [d,b]=cut(f,p,t),[e,c]=cut(g,p,t);
 let out=[...b.map(x=>-x),...Array(r-b.length-c.length).fill(0),...c.reverse()];
 if(2*d>=r && String(b)!==String(c.slice().reverse()))throw Error("square-zero");
 if(verify){
  const h=(r-1)*t, N=(r+1)*h+1, S=smith(toe(r,j=>f[j]*pow(p,h-j*t)),p,N).map(x=>x-h);
  if(String(out)!==String(S))throw Error([r,s,p,t,out,S]);
 }
 return {r,s:String(s),p:String(p),t,d,e,out};
}
let count=0,asym=null,multi=null;
for(const p of [2n,3n,5n])for(let r=2;r<=14;r++)for(let n=r;n<=r+13;n++)for(let t=1;t<=2;t++){
 const h=check(r,BigInt(n),p,t,true);count++;
 if(!asym&&h.out.some((x,i)=>x!==-h.out[r-1-i]))asym=h;
}
for(let r=4;r<=24&&!multi;r++)for(let b=1;b<=28&&!multi;b++){
 const s=2n**BigInt(b);if(s<r)continue;const h=check(r,s,2n,1,true);
 if(h.d*2>=r&&new Set(h.out.filter(x=>x<0)).size>=2)multi=h;
}
return {count,asym,multi};
})());
```
