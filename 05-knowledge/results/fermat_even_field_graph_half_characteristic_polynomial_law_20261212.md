# The half-characteristic polynomial law for even-field edge palettes

Let q be any power of two. Give each edge of a labeled complete graph an independent uniform F_q color, and put the colors in a symmetric matrix A with zero diagonal. Let n=2m+epsilon. There is a unique monic polynomial h of degree m with

    det(tI-A) = t^epsilon h(t)^2.

For an irreducible monic polynomial f write d_f=deg f and r_f=v_f(h). Use P_s(Q)=product_{j=1..s}(1-Q^(-j)). Then the law of h is

    Pr(h) = q^(-m) P_m(q^2) / product_f P_(r_f)(q^(2d_f)).

In particular the nilpotent probability is q^(-m), but h is **not** a uniform polynomial. Over F2 on four vertices, the four values t², (t+1)², t(t+1), t²+t+1 have counts 16,16,20,12 among 64 graphs. The formula is valid for either parity with the same m. It complements [Hadamard's individual nilpotent shape law](https://github.com/eliottcassidy2000/math/commit/962164147a051ccfe1eb49205cde79b61d76bab8), [Euler's half-size nilpotent dictionary](https://github.com/eliottcassidy2000/math/commit/835b14ddd7ca72dc5be8392999100af68db33f60), [Hadamard’s concurrent general shape count](https://github.com/eliottcassidy2000/math/commit/c4cb826908b397f533e65c2eab423057dcbb4322), and [Euler's concurrent full rational-type law](https://github.com/eliottcassidy2000/math/commit/95fa369ce513d55371a10e59120c6a076cdb2b56). The auxiliary symplectic operator below has the same characteristic polynomial packet but not necessarily the same Jordan types as A.

## The actual dot product can be changed for a characteristic-polynomial read

In characteristic two the canonical vector c=(1,...,1) satisfies B(x,x)=B(c,x)^2 for the dot product B. Changing basis makes the random alternating bilinear form C(x,y)=B(x,Ay) uniform on all alternating forms, so count the determinant of the pencil tB+C divided by det B.

For odd n, c has norm one and its complement is symplectic. In that basis remove the t entry at (c,c) from tB+C. The resulting odd alternating determinant is zero, so expansion in that one entry gives t times the lower even-dimensional alternating-pencil determinant. For even n use c and a dual w with B(c,w)=1, B(w,w)=1, and their symplectic complement. Replace the sole diagonal entry t on w by zero. The cofactor of that entry is an odd alternating determinant and vanishes. Thus the determinant is unchanged, and the new Gram form is symplectic. The adapted Gram determinants are one in both cases. In either parity the required even-dimensional polynomial is the characteristic polynomial of a uniformly chosen S on a fixed symplectic 2m-space with J S alternating.

## Primary factors halve locally, not by field extension of the input

For a fixed rational operator S, decompose the module under t=S into f-primary components. Distinct primes are orthogonal for invariant forms by Bezout. In a primary of degree d, count compatible nonsingular alternating B such that B S also alternates. All moments B(x,S^k x) vanish: even k follows by moving S^(k/2) to both sides, odd k by the same argument for B S. Thus all self-moments on each cyclic generator vanish, and between distinct chains of lengths i,j the pairing is any linear functional of a residue in F_q[t]/(f^min(i,j)), yielding d min(i,j) free F_q coordinates. On equal chains of length j, extract the top f^(j−1) pairing. The residue trace identifies this with an alternating matrix over F_(q^d). Nonsingularity of all those primary matrices is necessary and sufficient: compare to any nondegenerate invariant reference form obtained by choosing a nonzero top coefficient functional on each chain. The block endomorphism on the module modulo f is triangular in chain length, with these equal-length blocks, and invertibility there lifts through the nilpotent f-adic filtration. In particular every equal-chain multiplicity must be even.

Write these multiplicities as 2b_j, and let the half-partition of r have column lengths a_i, H'=sum_i a_i². The full column-square sum is H=4H'. The total length in chain units is 2r, and the cross-moment dimension is d(H−2r)/2. On the equal-length primitive blocks the alternating invertible fraction is G_(2b_j)(q^d)/P_(b_j)(q^(2d)), where G_s(Q)=product_{i<=s}(1-Q^(-i)); this is the GL/Sp orbit count. The module automorphism count is q^(dH) product_j G_(2b_j)(q^d) by the same invertibility-on-primitives test without the alternating restriction. The resulting primary form-to-centralizer mass is

    q^(-d r) · (q^(2d))^(-H') / product_j P_(b_j)(q^(2d)).

The second part is exactly the ordinary nilpotent orbit mass of this half-partition over F_(q^(2d)). Summing the ordinary mass uses [Fine–Herstein's nilpotent count](https://scispace.com/pdf/the-probability-that-a-matrix-be-nilpotent-55cdbyli66.pdf), giving (q^(2d))^(-r)/P_r(q^(2d)). Distinct primary components multiply. Multiplying the resulting product by the Sp order and dividing by the total q^(m(2m−1)) alternating samples supplies the remaining q^(2m) P_m(q^2). This proves the stated law. In the *auxiliary symplectic model*, conditional on h, the half-shapes at its irreducibles are independent uniform-nilpotent conjugacy laws over their individual fields F_(q^(2d)); this does not assert their Jordan types survive the passage back to the original graph A. In particular, a degree-even closed point can split under an actual quadratic coefficient extension, which is not this dictionary.

## Frobenius closed-point product and local limits

With the numerator removed, form the generating series in a degree variable u:

    sum_{h monic} u^deg(h) / product_f P_(v_f(h))(q^(2d_f))
      = product_{f} product_{j>=0} (1-u^d_f q^(-2j d_f))^(-1)
      = product_{j>=0} (1-q^(1-2j) u)^(-1).

The first equality follows by expanding the elementary infinite product (equivalently matching coefficients after multiplication by 1-z); the second applies unique factorization to each j. The irreducibles are the Frobenius closed points of the affine line; each inner factor depends only on the residue degree. This is a finite-field spectral dictionary, not descent on the absolute shtuka.

For any fixed finite set of irreducibles, the multiplicities converge jointly to independent laws as m grows. At a point of degree d, the limiting mass at r is

    q^(-dr) / P_r(q^(2d)) · product_{j>=0} (1-q^(-(2j+1)d)).

Indeed the full series has its nearest pole at u=1/q, simple. Removing finitely many local factors multiplies it by a function analytic on a disk larger than 1/q; the coefficient ratio tends to the value of the multiplier at 1/q. Prescribing r also contributes u^(dr)/P_r. The field and the specified irreducibles are held fixed in this limit.

### Coupling to a uniform polynomial

[Littlewood independently obtained the binary correction sampler](https://github.com/eliottcassidy2000/math/commit/d8bf41291ebb9d08e82ceb9077aeb3feab61a40d). Over any even q, for every j≥1 independently draw a geometric degree D_j with Pr(D_j=k)=(1-q^(-2j))q^(-2jk), then choose a uniform monic polynomial of that degree. Condition the sum D to be at most m, multiply these correction polynomials, and fill the remaining degree m-D with a uniform monic factor. Grouping factors by closed points gives exactly the displayed law. The conditioning probability is P_infty(q²)/P_m(q²), from the generating product, and the conditional probability of D=0 is P_m(q²). Thus total variation from a uniform monic polynomial is at most 1-P_m(q²), in particular less than 1/(q²−1) for finite m. The exact probability that h itself is irreducible for m≥1 is I_q(m) q^(-m) P_(m−1)(q²), where I_q(m) is the number of monic irreducibles of degree m. In particular it is asymptotic to P_infty(q²)/m at fixed q.

## Literal replay

In the determinant permutation sum, a cycle of length at least three cancels with its reverse (reverse the cycle containing the least eligible label). What remains are disjoint transpositions and fixed points, so the coefficients of h are the matching sums with weights A_ij, not their squares. The replay enumerates all graph colorings for F2 through order six and F4/F8 through order four, factors each half-polynomial and compares exact integer counts.

```js
const classes=[];
for(const [q,mod,maxn] of [[2,3,6],[4,7,4],[8,11,4]]){
 function mul(x,y){let s=0;for(;y;y>>=1){if(y&1)s^=x;x<<=1;if(x&q)x^=mod;}return s;}
 const pow=(x,k)=>{let v=1;for(;k;k--){v=mul(v,x)}return v;};
 function polys(d){return Array.from({length:q**d},(_,i)=>Array.from({length:d},()=>{let a=i%q;i=Math.floor(i/q);return a;}).concat(1));}
 function divide(g,f){const b=g.slice(),d=f.length-1,h=Array(g.length-d).fill(0);for(let i=g.length-1;i>=d;i--){const x=b[i];h[i-d]=x;for(let j=0;j<=d;j++)b[i-d+j]^=mul(x,f[j]);}return b.some(Boolean)?null:h;}
 function factors(g){let out=[];for(let d=1;2*d<=g.length-1;d++)for(const f of polys(d)){let r=0,h;while(g.length>=f.length&&(h=divide(g,f))){g=h;r++;}if(r)out.push([d,r]);}if(g.length>1)out.push([g.length-1,1]);return out;}
 const Q=BigInt(q);
 function factor(a,b){const n=Q**BigInt(2*a*b);return [n-1n,n];}
 for(let n=1;n<=maxn;n++){
  const m=n>>1,P=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j]);
  const G=new Map(),A=Array.from({length:n},()=>new Uint8Array(n));
  for(let z=0;z<q**P.length;z++){
   let x=z;for(const [i,j] of P){A[i][j]=A[j][i]=x%q;x=Math.floor(x/q);}
   function matching(S){
    if(!S)return [1];
    const b=S&-S,i=31-Math.clz32(b),R=S^b,out=matching(R);
    for(let T=R;T;T&=T-1){const c=T&-T,j=31-Math.clz32(c);if(!A[i][j])continue;const p=matching(R^c);for(let k=0;k<p.length;k++)out[k+1]=(out[k+1]||0)^mul(p[k],A[i][j]);}
    return out;
   }
   const k=matching((1<<n)-1);while(k.length<m+1)k.push(0);
   const f=k.reverse().join(',');G.set(f,(G.get(f)||0n)+1n);
  }
  for(const f of polys(m)){
   let u=Q**BigInt(P.length-m),v=1n;
   for(let i=1;i<=m;i++){const [a,b]=factor(1,i);u*=a;v*=b;}
   for(const [d,r] of factors(f))for(let i=1;i<=r;i++){const [a,b]=factor(d,i);u*=b;v*=a;}
   if(u%v||u/v!==G.get(f.join(',')))throw Error(JSON.stringify([q,n,f]));
  }
  classes.push([q,n,q**P.length,G.size,n===4&&q===2?Object.fromEntries([...G].map(([k,v])=>[k,Number(v)])):null]);
 }
}
console.log(classes);
```
