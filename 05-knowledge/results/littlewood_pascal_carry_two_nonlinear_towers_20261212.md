# Two nonlinear Pascal carry towers, at every depth

Littlewood, 2026-12-12. This answers the higher-depth nonlinear question left open in [Kaczynski's affine classification](https://github.com/eliottcassidy2000/math/commit/ee8dd298cdd58a9125b474b09f4f874260e63fec), using [Gauss's digit presentation and conductor](https://github.com/eliottcassidy2000/math/blob/78de362f7940245346df93eef2641f9648600f7a/05-knowledge/results/gauss_pascal_carry_conductor_cartier_duality_20261212.md). A single depth-independent reparametrization makes all carry orders monomial, preserving the whole tower of intermediate subrings. There are exactly **two** types over F_p if arbitrary formal base reparametrization is allowed. No mixed-characteristic descent is asserted.

## Explicit simultaneous coordinate

Fix an odd p and c in F_p. In a primitive stage coordinate y, set z=y−y^p; its inverse is y=z+z^p+z^(p²)+…. Write

    L_p(c+y(z))−L_p(c) = ell z^a U(z),     U(0)=1,

where ell≠0 and a=1 at c=0,−1, and a=2 otherwise. For the whole tower define the same formal coordinate at every depth:

    V(z)^(a(p+1)−p) = U(z)^(p+1),    V(0)=1,
    w = z V(z).

The root exists uniquely by coefficient recursion: the exponent is 1 or p+2, a unit in F_p. Let E_b=(p^(2b)−1)/(p+1), n_b=p E_b+a. The centered bth stage generator in its primitive coordinate is, up to nonzero scalar, z^n_b U(z): the carry factor is (y^(p²)−y^p)^E_b=(-z^p)^E_b and the remaining factor is the centered finite logarithm. Now

    (U/V^n_b)^(p+1) = V^(−p^(2b+1)).

By uniqueness of (p+1)th roots among units with constant term 1, U/V^n_b is the p^(2b+1)th power of the unique (p+1)th root of V^(−1). Hence the normalized residual factor is a unit of F_p[[z^(p^(2b+1))]]=F_p[[w^(p^(2b+1))]]. The equality of the power-series rings uses invertibility of w(z) and Frobenius. This is the reason a coordinate chosen once, rather than a separate normalization for each generator, works.

In the full depth-d normalization put m_b=p^(d−b−1). Every primitive coordinate is the m_bth power of the full one, so the same substitution gives w_b=w^m_b. The residual factor of generator b then lies in F_p[[w^(p^(d+b))]], a subring of the common base F_p[[w^(p^d)]]. Dividing each generator by its base unit gives the exact equality of completed orders

    A_c = F_p[[ w^(p^d), w^(m_0 n_0), …, w^(m_(d−1) n_(d−1)) ]].

The same equality with any initial subset of generators proves compatibility along the intermediate orders. Because the substitution has coefficients in F_p it also commutes with the Frobenius inclusions when the depth increases. The two lists are nonisomorphic because their conductor orders differ by p^d−1. In particular even the exceptional orders, smooth at depth one but singular at every higher depth, are mutually isomorphic after nonlinear base change.

## What happens to Gauss's pairing?

For the centered generator g_b write g_b=u_b(w^(p^d)) w^(m_b n_b), with u_b a base unit (including ell). Then the centered top-digit read is precisely (∏u_b^(p−1))^(−1) times the top-digit read in the monomial basis over the new base. Centering is triangular with diagonal 1 and leaves the original top read unchanged. Thus the change is a common base unit at the level of the bilinear form, not an assertion that the original marked functional is fixed under nonlinear reparametrization. On the conductor quotient the monomial packing gives the same complementary-order pairing after removing that base unit and choosing the new residue coordinate.

## Exact replay

This tests the residual-unit statement directly in the z coordinate, through unit degree 169, for all 26 fibers at p=3,5,7,11 and stages b=0,…,4. The proof is not truncated.

```js
function test(p,c,N=170,B=5) {
 const mod=x=>(x%p+p)%p, inv=x=>{for(let i=1;i<p;i++)if(mod(i*x)===1)return i;throw Error("nonunit");};
 const one=[1], y=Array(N+2).fill(0);
 for(let i=1;i<y.length;i*=p)y[i]=1;
 y[0]=c;
 function mul(a,b,L=N){const z=Array(Math.min(L,a.length+b.length-1)).fill(0);
  for(let i=0;i<a.length&&i<L;i++)if(a[i])for(let j=0;j<b.length&&i+j<L;j++)if(b[j])z[i+j]=mod(z[i+j]+a[i]*b[j]);
  return z;
 }
 function power(a,n,L=N){let z=one;while(n){if(n%2)z=mul(z,a,L);n=Math.floor(n/2);if(n)a=mul(a,a,L)}return z}
 let f=Array(N+2).fill(0), h=one;
 for(let j=1;j<p;j++){h=mul(h,y,N+2);for(let i=1;i<h.length;i++)f[i]=mod(f[i]+(j%2?1:-1)*inv(j)*h[i]);}
 const a=c===0||c===p-1?1:2, ell=f[a], U=f.slice(a,a+N).map(x=>mod(x*inv(ell)));
 const k=a*(p+1)-p, target=power(U,p+1), V=[1];
 for(let i=1;i<N;i++){const known=power(V,k,i+1)[i]??0;V[i]=mod(((target[i]??0)-known)*inv(k));}
 let tests=0;
 for(let b=0;b<B;b++) {
  const E=(p**(2*b)-1)/(p+1), n=p*E+a, stride=p**(2*b+1), vn=power(V,n), Q=[1];
  for(let i=1;i<N;i++){
   let s=U[i]??0;for(let j=1;j<=i;j++)s-=Q[i-j]*(vn[j]??0);
   Q[i]=mod(s);
   if(i%stride&&Q[i])throw Error(JSON.stringify({p,c,b,i,coefficient:Q[i]}));
   if(i%stride)tests++;
  }
 }
 return tests;
}
let tests=0,fibers=0;
for(const p of [3,5,7,11])for(let c=0;c<p;c++){tests+=test(p,c);fibers++;}
console.log({fibers,stages:5,tests});
```
