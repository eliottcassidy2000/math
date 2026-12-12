# One cyclic shell preserves several full odd Smith profiles

**PROVED.** Let H be a strongly connected tournament on m vertices and let S be any finite set of odd primes not dividing m. One cyclic shell of the form H→X→Y→H preserves the entire p-primary torsion of the outgoing Laplacian at every p in S simultaneously, with arbitrary larger shells along a fixed arithmetic progression. This uses an explicit pair of carousels, not a prime-dependent choice of a different tournament. At 2 the analogous invertible-carousel method has a structural obstruction: every even-order tournament's characteristic polynomial of the outgoing Laplacian over F₂ is divisible by t(t+1) and is a polynomial in t(t+1).

## 1. The two-reservoir elimination

Write a=|X|, b=|Y| and L=L_H. For coordinates x,z,w, the outer Laplacian acts through

    (L+aI)x − 1_m 1_aᵀ z,
    (L_X+bI)z − 1_a 1_bᵀ w,
    (L_Y+mI)w − 1_b 1_mᵀ x.

Over the p-adic integers, suppose p does not divide b m and the two shifted reservoir matrices are invertible. The all-ones columns give (L_X+bI)^(-1)1_a=1_a/b and (L_Y+mI)^(-1)1_b=1_b/m. Unimodular block elimination then gives

    I_(a+b) ⊕ [ L + a(I_m−J_m/m) ].

This coincides with [Hardy's singleton-reservoir formula](https://github.com/eliottcassidy2000/math/commit/254e25e5628ea2ecc0bcabfb04092cb1af5c031a) when Y is a singleton. The point of varying Y is to make one X work simultaneously at several primes.

Fix e_p greater than every finite p-primary Smith exponent of L (one can use 1 plus the valuation of the product of its nonzero invariant factors). If p^(e_p) divides a, reduction modulo p^(e_p) preserves the full truncated list. This actually **determines the entire** p-primary torsion: both the old and new strong tournament have exactly one characteristic-zero zero factor, and already modulo p^(e_p) every other old factor has valuation strictly less than e_p. The new list has no room for a hidden higher factor once the single zero factor and the a+b units are accounted for. The same e_p can be chosen to cover both members of a finite bank of fixed-order input tournaments.

## 2. A single pair of carousels works at all selected primes

Let M=∏_(p in S) p. Choose an odd prime b>max S with 2b≡1 mod M; existence follows from Dirichlet's theorem since the inverse of 2 modulo M is coprime to M. Let a range over odd positive multiples of ∏ p^(e_p). Use the usual regular carousels on a and b vertices (positive shifts 1,…,(q−1)/2 on order q).

For q odd and a qth root z≠1 in an algebraic closure of F_p, let s=z^((q+1)/2), so s²=z and s has odd order. The carousel Laplacian evaluates at

    λ_q(z)=(q−1)/2 − Σ_(j=1)^((q−1)/2) z^j
           =(q−1)/2 + s/(s+1).

This is a geometric-sum identity. At z=1 the eigenvalue is zero. The roots test is also valid when the cyclic shift is not semisimple: triangularize the shift over the algebraic closure and evaluate the polynomial on its diagonal.

- For X, q=a is zero mod p and the added shift b is 1/2. Every nontrivial evaluation of L_X+bI is s/(s+1), nonzero. The trivial evaluation is b, also nonzero.
- For Y, q=b is a prime greater than p. A nontrivial zero of m+λ_b(z) would require s to solve a nondegenerate linear equation over F_p after clearing s+1. It would therefore lie in F_p, but s has order b>p−1. The trivial evaluation m is nonzero by hypothesis.

Thus the single X,Y pair gives the needed units at all selected odd primes. The enlarged order is m+b+a. For the 14-vertex examples in the [modular-rank audit](https://github.com/eliottcassidy2000/math/commit/6f73f777746573f0ffd863890776f6aa0a722252), S={3,17,19,23,41} allows b=5,025,719 (prime, 2b≡1 modulo 913,767). This is an existence construction, not smallest shell optimization. It preserves each old whole p-primary profile there; unchanged out-Laplacian cospectrality and inherited finite deck ties follow from the common [module-extension block formula](ramanujan_triangle_tetrahedron_imaginary_laplacian_address_20261212.md) and identical outer shell. It need not preserve torsion at unselected primes, or integral Smith forms globally.

## 3. The binary obstruction is independent of the chosen even tournament

For any tournament on n vertices, over F₂ its out-Laplacian T satisfies Tᵀ=T+J+I. Put Q=(t+1)I−T. By the rank-one determinant formula and T1=0,

    χ_T(t)=det(Q−J)=det Q − 1ᵀ adj(Q)1
           =χ_T(t+1) [ 1 − n/(t+1) ].

The equality is a polynomial identity, written using its convenient rational expression. For n even, χ_T(t)=χ_T(t+1); for n odd, χ_T(t)/t=χ_T(t+1)/(t+1). A polynomial invariant under t→t+1 lies in F₂[t²+t]: write it uniquely as U(t²+t)+tV(t²+t) and invariance forces V=0. For even n, row sum zero forces U(0)=0, so both 0 and 1 are eigenvalues. In particular if X has even size, **no scalar shift over F₂ makes L_X invertible**, regardless of the tournament chosen for X. Preserving the deeper binary Smith profile therefore needs a different shell or nonunit block elimination, not a better even-order reservoir for this method.

The [August deletion-Gram archive](../../07-reflections/tournament-switching-coronal-second-moment-deletion-gram-and-join-law-codex-20260803.md) separates a characteristic polynomial from its rank-one adjugate channel. Here the all-ones channel is computed exactly by the row-sum identity, then the scalar n determines whether it survives reduction. The block-constant quotient is also the mechanism in [Catral–Ciardo–Hogben–Reinhart, §3, Cor. 3.8](https://arxiv.org/pdf/2003.03412#page=13), whose out-regular spectral setting does not by itself preserve any Smith factors. The odd simultaneous reservoir and the binary obstruction are arithmetic statements about the matrices themselves.

### Exact replay

Nine truncated Smith comparisons for simultaneous prime banks on actual small enlarged matrices, and all 32,834 labelled tournaments at even orders through six checked for the binary singularity. The general all-p preservation and the unbounded binary obstruction are proved above.

```js
const mod=(x,p)=>(x%p+p)%p;
function carousel(m,s=0){
 return Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>i===j?(m-1)/2+s:-Number(mod(j-i,m)<=(m-1)/2)));
}
function block(A,B,C){
 const ns=[A.length,B.length,C.length],L=[A,B,C],G=ns.flatMap((m,i)=>Array(m).fill(i)),N=G.length;
 const off=[0,ns[0],ns[0]+ns[1]];
 return Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>{
  let x=G[i],y=G[j],z=(x+1)%3;
  return x===y?L[x][i-off[x]][j-off[x]]+(i===j?ns[z]:0):-Number(y===z);
 }));
}
function inv(x,q){for(let y=1;y<q;y++)if(x*y%q===1)return y;throw Error("nonunit");}
function profile(L,p,e){
 const q=p**e,A=L.map(R=>R.map(x=>mod(x,q))),m=L.length,out=[];
 const val=x=>{if(!x)return e;let r=0;while(x%p===0){r++;x/=p;}return r;};
 for(let k=0;k<m;k++){
  let u=-1,v=-1,r=e;
  for(let i=k;i<m&&r;i++)for(let j=k;j<m&&r;j++){let s=val(A[i][j]);if(s<r){r=s;u=i;v=j;}}
  if(r===e)break;out.push(r);[A[k],A[u]]=[A[u],A[k]];
  for(let i=k;i<m;i++)[A[i][k],A[i][v]]=[A[i][v],A[i][k]];
  const f=p**r,z=inv(A[k][k]/f,q/f);
  for(let i=k+1;i<m;i++){
   const h=A[i][k]/f*z%(q/f);
   for(let j=k+1;j<m;j++)A[i][j]=mod(A[i][j]-h*A[k][j],q);
   A[i][k]=0;
  }
 }
 return out;
}
let checks=0;
for(const [m,a,b,D] of [[7,15,23,[[3,1],[5,1]]],[7,225,23,[[3,2],[5,2]]],[11,105,53,[[3,1],[5,1],[7,1]]],[14,45,23,[[3,2],[5,1]]]]){
 const L=m%2?carousel(m):Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>i===j?m-i-1:-Number(i<j)));
 const A=block(L,carousel(a),carousel(b));
 for(const [p,e] of D){
  const x=profile(L,p,e),y=profile(A,p,e),z=[...Array(a+b).fill(0),...x];
  if(String(y)!==String(z))throw Error("shell encoding");checks++;
 }
}
let even=0;
for(let n=2;n<=6;n+=2){
 const P=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j]);
 for(let code=0;code<1<<P.length;code++){
  const A=Array.from({length:n},()=>Array(n).fill(0));
  P.forEach(([i,j],k)=>{const [u,v]=code>>k&1?[i,j]:[j,i];A[u][u]++;A[u][v]=-1;});
  for(let i=0;i<n;i++)A[i][i]++;
  if(profile(A,2,1).length===n)throw Error("even obstruction");even++;
 }
}
console.log({checks,even});
```
