# A terminal finite precision for arbitrary binary Frobenius clock seeds

[Hardy's all-precision classification](https://github.com/eliottcassidy2000/math/blob/054680365a35ddaaadf1acea3c041bad1b452d02/research/hardy_rule90_all_exact_binary_frobenius_clock_stencils_20261214.md) says the binary seed must be zero or a single dyadic rail in each odd spectral component. The [first two digit tests](https://github.com/eliottcassidy2000/abstract-structures/blob/3235724a496a7484938e7fb405fa421f038d39f5/cards/marked-ray-escape/rule90-general-binary-seed-first-two-lifts.md) are not always terminal. Here the binary question has a uniform **finite stopping precision**, independent of the odd part.

**Theorem.** Write n=2^a m, m odd, d=2^a. In R=Z₂[T]/(T^n−1), let σ(T)=T². A binary seed occurs as the reduction of an exact solution of σ(U)=U² if and only if it occurs as the reduction of a solution modulo **2^(2d−1)**. For any seed whose augmentation is nonzero in every occupied odd spectral component, the *nonzero-augmentation components* already pass or fail by precision 2^(2a+1); this improvement does not automatically cover a nonzero seed with augmentation zero in one component. In particular the general test is modulo 8 at width 18, modulo 128 at width 36, and modulo 32768 at width 8. The cutoffs are sufficient, not asserted sharp.

## Split the odd part, keep the ramified trace

Split T into an odd and a dyadic generator, as in Hardy. In every odd spectral factor the coefficient ring O is unramified over Z₂ with fraction field K; σ acts on coefficients by its arithmetic Frobenius φ and sends the dyadic generator Y to Y². Let U be any integral representative of a modular solution at precision 2^r, and u=U(1) in the factor. Iterating the congruence gives

    U^d ≡ φ^a(u) mod 2^r,
    φ(u) ≡ u² mod 2^r.

If u is even, its valuation must be at least r, since otherwise u² and φ(u) have distinct valuations and their difference has the smaller one. For a primitive 2^b-th root ζ, 1≤b≤a, iterating only b times already gives U(ζ)^(2^b)≡φ^b(u) mod 2^r: σ^b applies φ^b to coefficients and sends ζ to 1. Thus
`v₂(U(ζ))≥r/2^b`.

Here is the gain over bounding every Fourier summand at the largest conductor. The primitive 2^b extension of the unramified field has degree e_b=2^(b−1); (1+X)^e_b+1 is Eisenstein (the case b=1 is trivial). Its valuation group is (1/e_b)Z. At r=2d−1, the last inequality rounds up to the **integer** 2^(a−b+1), since the subtracted term 1/2^b is strictly less than one valuation step. The trace of every integer in K(ζ) is divisible by e_b: the powers 1,ζ,…,ζ^(e_b−1) are an integral O-basis, and the trace vanishes on the nonconstant powers in that list. For the basis assertion use powers of ζ−1, whose valuation fractions are distinct over K; a negative coefficient necessarily gives a negative valuation. The change to powers of ζ is integral and triangular.

Therefore each primitive-`2^b` block in the unnormalized inverse Fourier sum for coefficient j,
`Tr_(K(ζ)/K)(U(ζ) ζ^(−j))`,
has valuation at least `b−1+2^(a−b+1)≥a+1`. The y=1 term also has that divisibility. Dividing the Fourier sum by d loses a bits, leaving every coefficient even. So an even-augmentation branch that survives the terminal test represents **only the zero binary block**. This use of the trace, rather than the weakest evaluation alone, saves a factor linear in a over a crude precision bound.

## Nonzero augmentation and quantitative separation of the roots

For u odd, let t be the Teichmüller representative of its nonzero residue. Then u≡t mod 2^r: if u/t=1+e with e∈2O, the difference between φ(1+e) and (1+e)² has valuation v₂(e), unless e=0. Put W=U/t; then W^d≡1 and W(1)≡1 mod 2^r.

At each d-th root ζ, choose a d-th root ξ closest to W(ζ). For any other root η, maximal closeness and the ultrametric inequality give
`v₂(W(ζ)−η) ≤ v₂(ξ−η)`.
The sum of the right-hand side over η≠ξ is a, by the derivative of X^d−1 at ξ. Since the product W(ζ)^d−1 has valuation at least r, the chosen ξ agrees with W(ζ) to valuation at least r−a. If W(ζ) is exactly a root the same conclusion is immediate. For r≥2a+1 and a≥1 this closest root is unique because distinct dyadic roots differ at valuation at most one. The selections thus respect the Galois action, and the inverse Fourier vector V lies in K[C_d]. Fourier inversion loses at most a more bits: W−V is divisible by 2^(r−2a), so V lies in O[C_d] and has the same binary reduction as W. Also V^d=1 and V(1)=1 by construction. Hardy's torsion-monomial argument now makes V a single rail. The a=0 case is the unramified scalar Teichmüller lift and needs only one binary digit. Because 2d−1≥2a+1 for a≥1, both cases prove the claimed test. The congruence estimates also show, in the unit block, recovery of r−2a bits of the normalized exact lift; arbitrary finite lifts need not be unique at their last digits.

## Controls and the marked bridge

The [October ramified tournament-bank study](https://github.com/eliottcassidy2000/math/blob/5b210080cb0ae1d466639cc54b71a2c7faa6cbe4/05-knowledge/results/session111_scale_connections_20261030/README.md) found that a scalar CRT return can hide incompatible marked phases. Here the exact mechanism is different but the negative control is literal: at width 8 six nonexact binary seeds survive even modulo 64. At width 36 a seed need not live on one common dyadic rail: let e be the averaging idempotent of the odd subgroup generated by T^4, and J=T^9. The integral exact lift e+J(1−e) uses different rails on the two idempotent blocks. The independent replay below checks that expression modulo the terminal precision and higher. A finite cyclic Frobenius test is not descent across places, does not give absolute shtuka, and puts no bound on the integer Gilbreath wall.

~~~js
function tab(n){
 const N=1<<n;
 function lift(u,r){
  const m=1<<(r+1),c=new Int32Array(n),b=1<<r;
  for(let i=0;i<n;i++){c[(2*i)%n]-=u[i];for(let j=0;j<n;j++)c[(i+j)%n]+=u[i]*u[j];}
  if(c.some(x=>x%b))throw Error("not a lift");
  let out=[];
  for(let e=0;e<N;e++){
   const u2=u.slice(),d=c.slice();
   for(let i=0;i<n;i++)if((e>>i)&1){u2[i]+=b;d[(2*i)%n]-=b;}
   if(d.every(x=>x%m===0))out.push(u2);
  }return out;
 }
 let counts=[N,0,0],fibers=[N,0,0],all4=[];
 for(let a=0;a<N;a++){
  const u=Array.from({length:n},(_,i)=>(a>>i)&1),F=lift(u,1);
  fibers[1]+=F.length;if(F.length)counts[1]++;
  let seen=false;
  for(const v of F){const G=lift(v,2);fibers[2]+=G.length;if(G.length)seen=true;}
  if(seen)counts[2]++;
 }
 return {counts,fibers};
}
const R=Array.from({length:8},(_,i)=>tab(i+1));
function ex36(){
 const n=36,Q=4096,e=Array(n).fill(0);
 let inv=1;while((9*inv)%Q!==1)inv++;
 for(let i=0;i<9;i++)e[4*i]=inv;
 const u=e.map((v,i)=>(v-e[(i+27)%n]+(i===9?1:0)+Q)%Q);
 const f=Array(n).fill(0);for(let i=0;i<n;i++){
  f[(2*i)%n]-=u[i];
  for(let j=0;j<n;j++)f[(i+j)%n]+=u[i]*u[j];
 }
 if(f.some(v=>v%Q))throw Error("mixed branch");
 return u.map((z,i)=>z%2?i:-1).filter(i=>i>=0);
}
function live(n,r){const P=1<<n, J=n/2;
const exact=x=>x===0||!(x&(x-1));
function rec(u,k){if(k===r)return true;
 const b=1<<k,v=new Int32Array(n);
 for(let i=0;i<n;i++){v[2*i%n]-=u[i];for(let j=0;j<n;j++)v[(i+j)%n]+=u[i]*u[j];}
 for(let i=1;i<n;i+=2)if((v[i]/b)&1)return false;
 for(let y=0;y<1<<J;y++){let w=u.slice();for(let i=0;i<J;i++){let z=y>>i&1;w[i]+=b*z;w[i+J]+=b*(z^((v[2*i]/b)&1));}if(rec(w,k+1))return true;}
 return false;
}
let l=[];for(let x=0;x<P;x++)if(!exact(x)&&rec(Array.from({length:n},(_,i)=>x>>i&1),1))l.push(x);
return l;
}
const r=Array.from({length:8},(_,i)=>tab(i+1).counts);
if(JSON.stringify(r)!=="[[2,2,2],[4,3,3],[8,8,8],[16,8,5],[32,32,32],[64,21,21],[128,128,128],[256,48,16]]")throw Error("seed census");
if(ex36().join()!=="0,1,4,5,8,12,13,16,17,20,21,24,25,28,29,32,33")throw Error("mixed rail support");
if(live(8,6).length!==6)throw Error("false lifts at precision 64");
~~~
