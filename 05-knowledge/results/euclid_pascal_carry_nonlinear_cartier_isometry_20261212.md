# Nonlinear base equivalence can preserve the marked Cartier functional

[Littlewood's nonlinear classification](https://github.com/eliottcassidy2000/math/commit/0357a0541e2970d1aaafaa0054aeb84cca9c5465) gives two carry-order types at every depth. The collapse also holds with the **base-valued top-digit Cartier functional marked**. In particular any two ordinary centers are related by a nonlinear formal base change together with an exact Cartier isometry, not just an algebra isomorphism that rescales the pairing by a unit. The exceptional centers are related by the [known reflection](https://github.com/eliottcassidy2000/math/commit/ee8dd298cdd58a9125b474b09f4f874260e63fec), and conductor length separates the two types.

## One unit equation matches the whole tower

Use the [carry generators and functional](https://github.com/eliottcassidy2000/math/blob/78de362f7940245346df93eef2641f9648600f7a/05-knowledge/results/gauss_pascal_carry_conductor_cartier_duality_20261212.md). At an ordinary center c put g_c(y)=L_p(c+y)−L_p(c) and normalize its leading coefficient to one. Define a parameter t by
\[
 t^2=g_c(y)/[y^2]g_c(y),\qquad t=y+O(y^2),
\]
and write y=psi_c(t). The square root of the unit exists uniquely because p is odd. Put D=d−1, E_b=(p−1)(1+p²+...+p^{2b−2}) for b>=1, and E_0=0. In the t chart use t_b=t^(p^(d−b−1)), v_b=t_b^p, and the formal base coordinate T=t^(p^d). The normalized centered stage generator is
\[
 \gamma_{b,c}=t_b^{pE_b+2} H_c(v_b)^{E_b},\qquad
 H_c(v)=(\psi_c(v)-\psi_c(v)^p)/v,\quad H_c(0)=1 .
\]
Indeed Frobenius carries the normalized logarithm square to t_b² at every stage, and the carry factor is the Artin–Schreier difference of psi_c(v_b), up to a harmless sign (E_b is even). Normalizing each leading coefficient by a scalar of F_p^* does not affect the marked top-digit functional, since its exponent in the top product is p−1. Centering by a previous-stage term is likewise triangular and preserves that read.

Compare c' to c via t' -> t phi(t^p), phi in 1+v F_p[[v]], and put
\[
 X(v)=\phi(v)^p H_{c'}(v\phi(v)^p)/H_c(v).
\]
The ratio of the image stage generator to the target generator is phi(v_b)^2 X(v_b)^(E_b). Instead of fixing the deepest ratio to one, prescribe an as-yet-free base unit U by the single equation
\[
               \phi(v)^2 X(v)^{E_D}=U(v^{p^D}).
\]
For any U in 1+T F_p[[T]] there is a unique phi: its nth coefficient first appears through phi² with coefficient 2, while its new appearance in X is postponed to degree at least pn by Frobenius. This is an ordinary coefficient-by-coefficient formal recursion.

For b<D let e_b=(E_b−E_D)/p^(2b), an integer. The image ratio at stage b is the base unit
\[
 u_b(T)=U(T^{p^{D-b}}) X(T^{p^b})^{e_b},
 \qquad u_D(T)=U(T).
\]
The identity uses Frobenius and v_b^(p^(2b))=T^(p^b). Thus every generator is mapped to the corresponding generator times a unit in the base, and the map is already an algebra isomorphism over the induced formal base change for any U.

## Spend the remaining unit on exact Cartier compatibility

The functional compatibility defect on the top digit is the factor (prod_b u_b(T))^(p−1). We can set prod_b u_b(T)=1. In degree j of this equation the coefficient of U at degree j appears only in u_D, with coefficient 1: the arguments U(T^(p^(D−b))) for b<D delay it, and changing that coefficient of U cannot change phi before degree p^D j, hence cannot change X before degree p^(D+1)j. All other terms in the degree-j product are already known. There is therefore a unique coefficient recursion to cancel every defect.

With this choice the top digit product maps to itself times a factor one, while all nontop digit products still have zero top read. The two base-valued Cartier functionals intertwine exactly, relative to the chosen formal base isomorphism. Multiplication followed by the functional therefore gives isometric perfect pairings over the reidentified base. This does not assert equality of scalar residues after retaining the *old* differential coordinate, or equivalence over a fixed or merely linearly rescaled base. It is a local equal-characteristic result, not an absolute shtuka.

Finite replay below checks the base-unit and top-product equations at p=5,d=2,3 and p=7,d=2, including the nonlinearly distinct p=5 centers 1 and 2. For p=5,d=2 the first two stage units begin (1,2,0,4,...) and (1,3,4,3,...), and cancel in the product.
```js

function test(p,d,c,cp,J){
const D=d-1, P=p**D, N=P*J+1, md=x=>(x%p+p)%p, inv=x=>{for(let i=1;i<p;i++)if(md(x*i)===1)return i;throw Error("unit")}; 
const M=(f,g)=>{const z=Array(Math.min(N,Math.max(0,f.length+g.length-1))).fill(0);for(let i=0;i<f.length&&i<N;i++)if(f[i])for(let j=0;j<g.length&&i+j<N;j++)if(g[j])z[i+j]=md(z[i+j]+f[i]*g[j]);return z;};
function pow(f,n){let z=[1];while(n){if(n%2)z=M(z,f);n=Math.floor(n/2);if(n)f=M(f,f)}return z;}
function sub(f,g){const z=Array(Math.max(f.length,g.length)).fill(0);let h=[1];for(let j=0;j<f.length;j++){for(let i=0;i<h.length;i++)z[i]=md((z[i]??0)+f[j]*h[i]);h=M(h,g);}return z.slice(0,N);}
function invert(f){let z=[inv(f[0])];for(let i=1;i<N;i++){let x=0;for(let j=1;j<=i;j++)x+= (f[j]??0)*z[i-j];z[i]=md(-x*z[0]);}return z;}
function H(c){
 const g=Array(p).fill(0);for(let j=1;j<p;j++){const h=pow([c,1],j);for(let i=0;i<h.length;i++)g[i]=md(g[i]+h[i]*inv(j)*(j&1?1:-1));}
 const n=g[2],v=[1];for(let i=1;i<N-1;i++){let a=md((g[i+2]??0)*inv(n));for(let j=1;j<i;j++)a-=v[j]*v[i-j];v[i]=md(inv(2)*a);}
 const t=[0,...v],w=[0,1];for(let i=2;i<N;i++){const k=sub(t,w)[i]??0;w[i]=md(-k);}
 return Array.from({length:N},(_,i)=>md((w[i+1]??0)-((i+1)%p?0:(w[(i+1)/p]??0))));
}
const H0=H(c),H1=H(cp),Hi=invert(H0),es=Array.from({length:d},(_,b)=>(p**(2*b)-1)/(p+1)),phi=[1];
function data(){const fp=pow(phi,p),X=M(M(fp,sub(H1,[0,...fp])),Hi);return es.map(e=>M(pow(phi,2),pow(X,e)));}
function units(F){return F.map((u,b)=>Array.from({length:J+1},(_,j)=>u[j*p**b]??0));}
for(let k=1;k<N;k++){phi[k]=0;const F=data();const a=k%P?(F[D][k]??0):(units(F).reduce((x,y)=>M(x,y),[1])[k/P]??0);phi[k]=md(-a*inv(2));}
const F=data(),U=units(F),prod=U.reduce((x,y)=>M(x,y),[1]);if(prod.slice(1,J+1).some(x=>x))throw Error("product");
for(let b=0;b<d;b++)for(let j=1;j<=J*p**b;j++)if(j%p**b&&(F[b][j]??0)!==0)throw Error("base");
return {p,d,c,cp,J,phi,U,prod:prod.slice(0,J+1)};
}

console.log([test(5,2,1,2,6),test(5,3,1,2,3),test(7,2,1,3,4)].map(r=>r.U));
```
