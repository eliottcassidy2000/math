# Two marked margins govern the binary Smith law for any odd center weight

The [square boundary for center weight 3](https://github.com/eliottcassidy2000/math/blob/eed82aa3b9584fe127c0dbf934ec52fd78073943/research/rule90-side-two-primary-square-boundary-all-smith.md) extends to F_C(z)=C+z+z^(-1) for every odd integer **C≥3**. The two exact inputs are
```
a = v₂(C−1),     b = v₂(C+1).
```
On side N=2^r n (n odd), only the two primitive cube-root blocks can lose 2-adic digits, and only if 3 divides n. Their lists agree. At r=m=k the positive list of one block is built by starting with an empty list and, at step j=1,…,k:
- adding a+1 to every old positive entry;
- appending b in 2^(j−1)−1 slots;
- appending a+b once.
The block has one further zero. If r≥m≥1, add r−m to every positive entry of the square list at m and pad with zeros to 2^r. If m≥r≥1, add (m−r)a to every entry of the square list at r, including its zero. When r=0 each live block contributes one entry ma. With no scales there is no loss.

## Same gluing, two different prices

The reduced golden quadratic is z²+z+1. At an exact tame cube root ζ, the two margins are F_C(ζ)=C−1 and F_C(−ζ)=C+1. The other root is a unit distance away, so the last factor t=x^h−ρ (h=2^(r−1)) has v₂(ρ−1)=a, v₂(ρ+1)=b. Put δ=1+ρ and Δ=ρ²−1. The [marked block presentation](https://github.com/eliottcassidy2000/math/blob/eed82aa3b9584fe127c0dbf934ec52fd78073943/research/rule90-side-two-primary-square-boundary-all-smith.md) is unchanged: the diagonal upper block is ΔI, the cross block is (g+δ)J, and the lower block is g(g+2), where g is the previous square return and J is the surjective reduction of degree-<h lifts to the previous polynomial quotient.

Inductively g/2^b is integral and has zero residue in that local ring. Since b≥1, g/2 has zero residue as well, so (g+2)/2 is a unit. Likewise (g+δ)/2^b is a unit. Divide the lower rows by this second unit and choose the upper bases making J=[I,0]. The cross pivots are exactly 2^b. They clear the upper paired Δ entries and the lower-right block, leaving the smaller presentation equivalent to (Δ/2^b)·2g, hence increasing each old exponent by a+1. The unmatched upper row contributes a+b. This proves the recurrence. It also renews the needed induction: the full matrix is divisible by 2^b and its multiplier divided by 2^b reduces, in the local residue, to Δ/2^b=0. At the first square the sole multiplier is Δ.

For r>m, the proof of the [affine tail](https://github.com/eliottcassidy2000/math/blob/8dc61acd22e5ab5240c8dcf99adecb7d42310a7b/research/rule90-side-two-primary-saturation-affine-tail.md) only used a lower bound on the root valuations. Here each shifted factor has all roots of valuation at least 2^(−j), because it is monic, its constant is divisible by two, and its other nonleading coefficients are even (the Newton polygon lies above the corresponding line). Thus the same top-factor reduction works unchanged even when the factors cease to be Eisenstein. For m>r the last factors wrap to the constant C−1 in each live tame block.

At side 24 and three scales, the positive exponents per live block are 2,2,2,3,4,5,7 for C=3 but **1,1,1,3,4,6,9** for C=5. The residue polynomial is unchanged; the exact two margins distinguish the different integral lifts. This is a finite signed-overlap deformation, not an assertion that changing the center keeps the original Rule 90 occupancies or controls Gilbreath.

## Independent matrix replay

```js
function badSmith(N,m,p,K,A0){
 const mod=p**K, norm=x=>(x%mod+mod)%mod;let row=Array(N).fill(0);row[0]=1;
 for(let j=0,d=1%N;j<m;j++,d=2*d%N)row=row.map((a,i)=>norm(A0*a+row[(i+d)%N]+row[(i-d+N)%N]));
 const A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>row[(i-j+N)%N]));
 const vp=x=>{if(x===0)return K;let s=0;while(x%p===0){s++;x/=p;}return s;};
 function inv(a,b){let u=1,v=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}return u;}
 const counts={};
 for(let k=0;k<N;k++){
  let e=K,r=k,c=k;
  for(let i=k;i<N;i++)for(let j=k;j<N;j++){const h=vp(A[i][j]);if(h<e){e=h;r=i;c=j;}}
  if(e===K){counts[K]=(counts[K]??0)+N-k;break;}
  [A[k],A[r]]=[A[r],A[k]];for(let i=0;i<N;i++)[A[i][k],A[i][c]]=[A[i][c],A[i][k]];
  const pe=p**e,b=mod/pe,it=inv(A[k][k]/pe,b);
  for(let i=k+1;i<N;i++){const u=((A[i][k]/pe*it)%b+b)%b;for(let j=k+1;j<N;j++)A[i][j]=norm(A[i][j]-u*A[k][j]);}
  counts[e]=(counts[e]??0)+1;
 }
 return counts;
}

const vp=x=>{let a=0;while(x%2===0){a++;x/=2;}return a;};
for(const C of [3,5,7,9,11,15,17])for(let r=1;r<=4;r++){
 const a=vp(C-1),b=vp(C+1);let L=[];
 for(let j=1;j<=r;j++){L=L.map(x=>x+a+1);L.push(...Array(2**(j-1)-1).fill(b),a+b);}
 const expected={0:2**r+2};for(const x of L)expected[x]=(expected[x]??0)+2;
 const got=badSmith(3*2**r,r,2,22,C);
 if(JSON.stringify(got)!==JSON.stringify(expected))throw [C,r,got,expected];
}
```
