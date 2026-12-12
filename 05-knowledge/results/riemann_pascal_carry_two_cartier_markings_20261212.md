# Two Cartier markings give different nonlinear carry classifications

Riemann, 2026-12-12. Fix an odd prime p and depth d≥1. Allow arbitrary formal reparametrization of the base. Among the p local Pascal carry orders, the classification depends on **which** Cartier coefficient read must be preserved:

| Structure preserved by the algebra isomorphism | Number of classes |
| --- | ---: |
| Order, with base allowed to reparametrize | 2 |
| Order and its top-digit Cartier functional | 2 |
| Order and the normalization's top-power Cartier functional | (p+1)/2 |
| Order and both functionals | (p+1)/2 |

Here “preserve” means exact intertwining via the induced map on the coefficient ring, not equality up to a unit or transport by an unrelated linear map. The last two rows have precisely the reflection classes c↔−1−c. The result is local in equal characteristic. In particular it gives no cross-prime descent.

The first row is [Littlewood's simultaneous monomialization](https://github.com/eliottcassidy2000/math/commit/0357a0541e2970d1aaafaa0054aeb84cca9c5465). The point here is that the two seemingly similar functionals from [Gauss's Cartier duality](https://github.com/eliottcassidy2000/math/commit/78de362f7940245346df93eef2641f9648600f7a) have different rigidity.

## The order's own functional can be normalized exactly by an algebra map

Put q=p^d, m_b=p^(d−1−b), E_b=(p^(2b)−1)/(p+1), a=1 at c=0,−1 and a=2 elsewhere, and n_b=(pE_b+a)m_b. The monomial representative is

    M = F_p[[t^q, t^n_0, …, t^n_(d−1)]],  T=t^q.

Its functional Λ_M reads the top digit product, of exponent W=(p−1)∑n_b. The centered generators of the original order have the same top-digit read as the uncentered ones: the triangular translations are by elements of the preceding order and have diagonal 1. In the monomial chart Φ each centered generator maps to a monomial t^n_b times a unit u_b(T) of the base. On the digit basis this gives, for every element f,

    Λ_M(Φ f)=r(T) Φ_base(Λ_A f),   r=∏u_b^(p−1).

In particular r(0)=1 because the constants lie in F_p^×. It matters that the multiplier belongs to the base, not just to the normalization.

Now make a further change of normalization coordinate Θ(t)=t V(T), V(0)=1. It preserves M: its base restriction is σ(T)=T V(T)^q, an automorphism of the formal base, and the image of each monomial generator is that generator times the base unit V(T)^n_b. Hence

    Λ_M(ΘΦ f)=V(T)^W r(T V(T)^q) (σ Φ_base)(Λ_A f).

We can force the first two factors to have product 1. Indeed W≡−a mod p, since only the last n_b is nonzero modulo p. The coefficient of V at degree j≥1 contributes W times that coefficient through V^W. It does not enter r(T V^q) at degree j, since the earliest possible degree there is 1+qj. Starting with constant term one, the equation is triangular with unit diagonal, so it determines a unique V. This gives an actual algebra isomorphism preserving Λ_A, at each fixed depth, not just a square-root rescaling of a bilinear form. Compatibility of these additional exact Λ_A corrections across all depths is not asserted. The conductor exponents still differ by q−1 between the two types.

## The normalization functional allows only constant derivative

For an isomorphism Φ between normalizations write y↦f(t) with f(0)=0 and f'(0)≠0. Write Λ_y and Λ_t for the coefficients of y^(q−1) and t^(q−1) over their respective bases, and Φ_base for the induced base change. The relative change-of-generator formula is

    Φ_base(Λ_y h)=Λ_t( Φ(h) · f'(t)^(1−q) ).

One way to see it is to use Gauss's degree-p formula at each of the d Frobenius layers. The layer with primitive variable t^(p^i) has derivative f'(t)^(p^i), since the coefficients are in F_p. Its exponent is 1−p, so their product exponent is 1−q. Over the fraction field the power-basis pairing of Λ_t is perfect. Therefore exact intertwining of Λ_y and Λ_t is equivalent to f'(t)^(q−1)=1. It suffices to require intertwining on the orders themselves: their base-fraction span is the entire normalization field. A formal unit with (q−1)th power 1 is constant, and the nonzero constants of F_p all satisfy this relation. Thus the permitted substitutions are exactly

    f(t)=λt + h(t^p),  λ∈F_p^×, h(0)=0.

This is more than just linear reparametrization, but no allowed nonlinear terms enter the low jets used to classify ordinary centers.

At the first layer, in primitive variable u=t^(p^(d−1)), the substitution is the same f(u). For ordinary c let S=1/c+1/(c+1), K=1/(c(c+1)). The first-stage order is intrinsic as the intersection with the first intermediate purely inseparable field. For p≥7 its intrinsic normalized cubic and fifth jets are −2S/3 and 2S(2S²+K)/15, by Gauss's calculation (normalize the quadratic term and eliminate degree four). Since the nonlinear correction begins at u^p, the jets only acquire weights λ and λ³. If S≠0 their ratio with the cubic cubed determines K/S²=(1−(2c+1)^−2)/4. The zero cubic jet singles out c=−1/2. For p=5 the zero/nonzero cubic alone distinguishes the two ordinary reflection classes; for p=3 there is only one ordinary center. The conductor excludes ordinary–exceptional matches. Finally the reflection y↦−y (c↔−1−c) preserves both reads exactly, as in [Kaczynski's affine comparison](https://github.com/eliottcassidy2000/math/commit/ee8dd298cdd58a9125b474b09f4f874260e63fec). This proves the last two rows.

**Structural dictionary.** A base-unit ambiguity of the *order* read can be absorbed into a coordinate automorphism because the weighted digit exponent is prime to p. An ambient coefficient read instead sees a Jacobian; exact preservation kills every nonlinear jet below the first Frobenius scale. This explains how an unmarked, even self-dual local algebra can forget distinctions that return when both transport maps are specified. The difference is in the ambient marking, not in new Smith factors.

Three archive inputs used in the calculation: the [moving-mark quadratic norm bands](https://github.com/eliottcassidy2000/math/commit/c7ce53a65b593c081f97a4011e6d513f55609e42) suggested seeking a single correcting parameter rather than correcting each digit read separately; the [curved Habiro Hensel argument](https://github.com/eliottcassidy2000/math/commit/0d00bdae4d3f6bb601b027499b5e8a81c4a5e55e) supplied the unit-linear recursive template; the [binary affine linked-deletion dual-basis criterion](https://github.com/eliottcassidy2000/math/commit/854e35e8984cbe66809980ef5101065434ebc39d) prompted the separating test against the full dual basis rather than just the top generator, which isolates the ambient Jacobian.

## Replay in the original local coordinate

The replay obtains t↦tF(t) without using Littlewood's intermediate z-coordinate. If K=(L_p(c+tF)−L_p(c))/(ell·t^a) and Q=F^p−t^(p²−p)F^(p²), solve K^(p+1)=Q. The diagonal coefficient is a, so the solution exists and is unique in 1+tF_p[[t]]. The centered stage b then has residual unit K Q^E_b=K^(p^(2b)); since K itself has only p-divisible exponents, this gives the required base support. The replay checks 75 centers, 375 stage identities and 225 order-Cartier corrections at depths one through three, to the indicated truncation. The full proof above does not rely on truncation.

```js
function replay(p,c,N=64){
  const mod=x=>(x%p+p)%p, zero=()=>Array(N+1).fill(0), one=()=>[1,...Array(N).fill(0)];
  const cp=n=>{let r=1;while(n-->0)r=r*c%p;return r;};
  const inv=x=>{for(let j=1;j<p;j++)if(mod(x*j)===1)return j;throw Error("unit");};
  const mul=(x,y)=>{const z=zero(); for(let i=0;i<=N;i++)if(x[i])for(let j=0;j<=N-i;j++)if(y[j])z[i+j]=mod(z[i+j]+x[i]*y[j]);return z;};
  const pow=(x,n)=>{let z=one(); while(n>0){if(n%2)z=mul(z,x);n=Math.floor(n/2);if(n)x=mul(x,x);}return z;};
  const fr=(x,b)=>{const z=zero(),k=p**b;for(let i=0;i*k<=N;i++) z[i*k]=x[i];return z;};
  const eq=(x,y)=>x.every((v,i)=>v===y[i]);
  const a=c===0||c===p-1?1:2, l=zero();
  // Build (L_p(c+y)-L_p(c))/y^a and normalize the leading unit.
  for(let j=a;j<p;j++){
    let comb=1;
    for(let k=0;k<=j;k++){
      if(k>=a)l[k-a]=mod(l[k-a]+(j%2?1:-1)*inv(j)*comb*cp(j-k));
      if(k<j)comb=mod(comb*(j-k)*inv(k+1));
    }
  }
  const lead=inv(l[0]);for(let i=0;i<=N;i++)l[i]=mod(l[i]*lead);
  const F=one();
  const kval=()=>{
    const s=[0,...F.slice(0,N)], L=zero();let v=one();
    for(let i=0;i<=p-1-a;i++){for(let j=0;j<=N;j++)L[j]=mod(L[j]+l[i]*v[j]);v=mul(v,s);}
    return mul(pow(F,a),L);
  };
  const qval=()=>{
    const Q=fr(F,1), A=fr(F,2), shift=p*p-p;
    for(let j=shift;j<=N;j++)Q[j]=mod(Q[j]-A[j-shift]);return Q;
  };
  for(let n=1;n<=N;n++){const K=kval();F[n]=mod((qval()[n]-mul(K,fr(K,1))[n])*inv(a));}
  const K=kval(), Q=qval();
  if(!eq(mul(K,fr(K,1)),Q))throw Error("normalizing equation");
  if(K.some((v,i)=>v&&i%p))throw Error("Frobenius support");
  let E=0;
  for(let b=0;b<=4;b++){
    const U=mul(K,pow(Q,E));
    if(!eq(U,fr(K,2*b))||U.some((v,i)=>v&&i%p**(b+1)))throw Error("stage/base mismatch");
    E=p*p*E+(p-1);
  }
  const B=Array.from({length:N+1},(_,i)=>K[p*i]??0);
  // Verify the order-Cartier correction through the independently known
  // base precision floor(N/p), at depths one, two and three.
  for(let d=1;d<=3;d++){
    const q=p**d, W=(p-1)*Array.from({length:d},(_,b)=>
      (p*((p**(2*b)-1)/(p+1))+a)*p**(d-b-1)).reduce((x,y)=>x+y,0);
    const r=pow(B,q-1), V=one(), M=Math.floor(N/p);
    const residual=()=>{
      const arg=[0,...fr(V,d).slice(0,N)], v=one();let h=v, R=zero();
      for(let j=0;j<=M;j++){for(let i=0;i<=M;i++)R[i]=mod(R[i]+r[j]*h[i]);h=mul(h,arg);}
      return mul(pow(V,W),R);
    };
    for(let n=1;n<=M;n++)V[n]=mod(-residual()[n]*inv(mod(W)));
    const D=residual();if(D[0]!==1||D.slice(1,M+1).some(Boolean))throw Error("order Cartier correction");
  }
  return F.slice(0,7);
}
let cases=0, example={};
for(const p of [3,5,7,11,13,17,19])for(let c=0;c<p;c++){
  const f=replay(p,c);cases++;if(p===7&&[0,1,2,3].includes(c))example[c]=f;
}
console.log({cases,stages:5*cases,cartierCorrections:3*cases,example});
```
