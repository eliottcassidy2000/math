# All tetrahedral Frobenius classes as genus-13 fixed-point counts

**Proved over every finite field k=F_q of characteristic >3.** This extends the [split elliptic factorization](fermat_tetrahedral_ruling_elliptic_zeta_oriented_frobenius_20261212.md) and uses the [separate one-root and pairing descent](hardy_tetrahedral_ruling_descent_all_residue_classes_20261212.md) by Hardy. The new step is to twist the actual cover of ordered quartic roots by each admissible permutation, not just to count the ordinary roots. The resulting zeta functions detect class orientations that can have equal counts over the base field.

Write F_z(t)=t⁴+4z³t³+6z²t²+4zt+z⁴ and κ(z)=z(z⁴−1)/2. Let D be the smooth one-root curve, C=C₁, and C_d the smooth model w³=dκ(z). For a smooth geometrically connected curve Y over k, let L_Y(T) be its zeta numerator. Put E_c:y²=x³+c, E=E₁, B:y²=x³+3x²+9x, and let superscript [u] mean quadratic twist by the class of u (it does nothing if u is a square).

Over the open base U=P¹ minus the six axes, take the scheme of all 24 ordered root tuples. Over an algebraic closure it has two components, both copies of the connected A₄ cover X. The field Frobenius preserves the components when q≡1 mod 3 and swaps them otherwise: the geometric pairing cover is cubic, and its resolvent roots have ratios that are primitive cube roots of unity. The sign on the four roots is exactly the sign on the three pairings.

For each σ∈S₄ of the matching parity, compose Frobenius with the inverse relabeling σ⁻¹ on one geometric component, and descend the compactification. Call this genus-13 curve Y_σ. Its rational points over an ordinary z are the ordered frames in that component where Frobenius has the specified permutation. In the odd case the *untwisted* splitting field has constants F_{q²}; its zeta function over k is instead Z_{X/F_(q²)}(T²). The twist is what supplies an honest geometrically connected k-curve.

## Zeta table

Let b=5+χ(−1) be the number of rational axes. When q≡1 mod3, fix ζ of order three and a cubic nonresidue g with g^((q−1)/3)=ζ. For a 3-cycle whose induced action on marked pairing coordinate w is multiplication by ζʲ, put d=g⁻ʲ. In the table ω and i in arguments of polynomials are formal complex roots of unity. The paired products have rational coefficients.

| Frobenius class | Zeta numerator L_(Y_σ) | Points per ordinary z of this class | Points per rational axis |
|---|---|---:|---:|
| Identity | L_C(T)L_D(T)³ | 12 | 4 |
| Double transposition | L_C(T)L_D(T)L_D(−T)² | 4 | 0 |
| 3-cycle, orientation j=1 or 2 | L_(C_d)(T)L_D(T)L_D(ωT)L_D(ω²T) | 3 | 1 |
| Transposition | L_C(T)L_D(T)²L_D(−T) | 2 | 2 |
| 4-cycle | L_C(T)L_D(−T)L_D(iT)L_D(−iT) | 2 | 0 |

The quadratic and cubic twist inputs are explicit:
\[
J(D)\sim B^{[3]}\times (B^{[-3]})^2,\qquad
J(C_d)\sim E_{d^4}^{\,2}\times E_{d^2}\times E_{d^4}^{[-1]}.
\]
These formulas are over k, not merely geometric isogenies. For D, in the reciprocal coordinates (A₁,A₂,A₃,T₀)=(1/u₁,1/u₂,1/u₃,2sA₁A₂A₃), Galois acts by χ(−1) on A₂ and χ(3) on T₀ when transported from the ruling chart. In fact u₂ incorporates i, while s incorporates √3/i, so the product sA₁A₂A₃ has sign χ(3). The three distinct sign-character elliptic quotients therefore have signs χ(3),χ(−3),χ(−3). For C_d, the first two displayed maps in the split proof descend without i. The other two maps, after rescaling via 1∓i, are either both defined over k or conjugate over its quadratic extension. In the latter case they give the Weil restriction of the base change of E_{d⁴}; its rational Tate module splits into E_{d⁴} and its quadratic twist. This proves the claimed input in each case.

## Why the class twist multiplies the matrix factor

In H¹ of X, split off the V₄-invariants (the pairing curve). The rest is V⊗W, where V is the three-dimensional tetrahedral standard representation and dim W=6. In the even case take the identity as the reference descent. In the odd case take τ a transposition. This choice fixes a root slot and one pairing. Transporting the odd Frobenius by τ acts on geometric A₄ by the outer conjugation represented by the standard S₄ action. Equivalently, before composing with any chosen σ⁻¹, the operator on this summand is ρ(τ)⊗F_W in the odd case and 1⊗F_W in the even case, by Schur's lemma. The line fixed by the stabilizer of a root slot fixed by τ is acted on trivially by ρ(τ); this identifies F_W exactly with the Frobenius of D. Thus the twist by σ inserts the three eigenvalues of σ on V (or their inverses, the same multiset). They are the four-point permutation eigenvalues with one 1 removed. This argument applies to characteristic-zero ℓ-adic cohomology; no integral averaging at 2 or 3 is asserted.

On the cubic pairing sector, the identity and double transposition do nothing, and the odd choices induce conjugate transpositions of the three pairings. Fixing the pairing slot of the odd reference τ identifies its quotient with C over k. For a 3-cycle, at an ordinary parameter the marked quotient has Frob(w)=ζʲw. Multiplying w by a cube root of g⁻ʲ changes this to an ordinary rational coordinate on C_d, giving its stated descent.

An ordinary fiber is a free A₄-torsor on a chosen orientation, so the number of solutions of the prescribed permutation condition is the A₄-centralizer size when the class matches, zero otherwise. This works for the two odd classes too: each full S₄ class is a single orbit for conjugation by A₄ and has 6 elements. At a rational branch axis the four geometric points of the compactified oriented cover can be labeled by the isolated root slot of the inertia C₃. The unlabeled simple branch of the normalized one-root curve is rational; thus ordinary field Frobenius preserves its slot label before the twist, and the twisted contribution is the number of slots fixed by σ. Equivalently these boundary counts follow by subtracting the ordinary counts from the displayed trace table using the normalized C and D point counts. There are no contributions over nonrational base axes.

## A base-field tie that breaks over the quadratic extension

At p≡7 mod12 the two 3-cycle twists have equal first Frobenius trace: the C_d trace is a(E_{d⁴})+a(E_{d²}), unchanged on replacing d by d⁻¹. That does not imply equality of their zeta functions. At p=7, with g=2 and ζ=4, both oriented curves have **4** points over F₇ (all from the branch axes). Over F₄₉ the same two curves have **30 and 78** points, respectively. The exponent-two test squares the Frobenius permutation, so its orientation is 2j, not j. The single 1-root count on the base, or even the two separately marked one-field counts, cannot recover this tower.

This result is about twisted Frobenius fixed-point counts of a finite-field cover. It neither computes absolute shtukas nor reads the higher deck Smith layers; e.g. the top Smith rank can depend on mixed moments even when depth counts agree.

## Replay

Prime-field ordinary quartic/character counts: 195 primes through 1201 and 107,152 ordinary parameters. Independent quadratic-field direct enumeration tests class-twist point counts at p=5,7,11,13,17,19,23,31, including the reversed orientation at the second return.

```js
function check(bound){
let primes=0, ordinary=0; const census={}, examples={};
for(let p=5;p<=bound;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const m=x=>(x%p+p)%p, pow=(x,n)=>{let y=1;for(;n;n>>=1,x=m(x*x))if(n&1)y=m(y*x);return y;};
 const eps=p%4===1?1:-1, eta=p%3===1?1:-1, b=5+eps, u=p+1-b, cl=p%12;
 let g=1, vals=[1];
 if(eta===1){g=Array.from({length:p-1},(_,i)=>i+1).find(x=>pow(x,(p-1)/3)!==1); const zeta=pow(g,(p-1)/3); vals=[1,zeta,m(zeta*zeta)];}
 const M=[0,0,0], N=[0,0,0,0,0], sq=new Set(Array.from({length:p-1},(_,i)=>m((i+1)**2)));
 const a=(A,B,C)=>-Array.from({length:p},(_,x)=>m(m(x*x)*x+A*m(x*x)+B*x+C)).reduce((s,x)=>s+(x===0?0:sq.has(x)?1:-1),0);
 const A=a(3,9,0), E=a(0,0,1), AD=eta*eps*(1+2*eps)*A;
 for(let z=0;z<p;z++){
  const z2=m(z*z),z3=m(z*z2),z4=m(z2*z2),k=m(z*(z4-1)*((p+1)/2));if(!k)continue;
  if(eta===1)M[vals.indexOf(pow(k,(p-1)/3))]++;
  let r=0;for(let t=0;t<p;t++)r+=m((((t+4*z3)*t+6*z2)*t+4*z)*t+z4)===0;
  N[r]++;ordinary++;
 }
 if(N.reduce((a,b)=>a+b)!==u||N.reduce((a,x,i)=>a+x*i,2*b)!==p+1-AD)throw Error(JSON.stringify({p,N,A}));
 if(eta===1){
  for(let j=0;j<3;j++){const d=pow(g,(3-j)%3);
   if(3*M[j]!==u-(2+eps)*a(0,0,pow(d,4))-a(0,0,pow(d,2)))throw Error(JSON.stringify({p,j,M}));}
  if(N[2]+N[3]||N[1]!==M[1]+M[2]||4*b+12*N[4]!==p+1-(3+eps)*E-3*AD)throw Error(JSON.stringify({p,M,N,E,AD}));
  if(eps===-1&&M[1]!==M[2])throw Error("unequal orientations at "+p);
 }else if(N[1]+N[3]+N[4])throw Error("impossible odd-cycle class at "+p);
 census[cl]=(census[cl]||0)+1;if(!examples[cl]&&p>100)examples[cl]={p,N,M,E,A,AD};
 primes++;
}
return {primes,ordinary,census,examples};
}
function checkQuadratic(){
const log=[];
for(const p of [5,7,11,13,17,19,23,31]){
 const M0=x=>(x%p+p)%p, sq=new Set(Array.from({length:p},(_,x)=>M0(x*x))), delta=Array.from({length:p},(_,x)=>x).find(x=>!sq.has(x));
 const q=p*p, add=(x,y)=>M0(x%p+y%p)+p*M0(Math.floor(x/p)+Math.floor(y/p));
 const mul=(x,y)=>{const a=x%p,b=Math.floor(x/p),c=y%p,d=Math.floor(y/p);return M0(a*c+delta*b*d)+p*M0(a*d+b*c);};
 const pow=(x,n)=>{let r=1;for(;n;n>>=1,x=mul(x,x))if(n&1)r=mul(r,x);return r;};
 const a=(A,B,C)=>-Array.from({length:p},(_,x)=>M0(x*x*x+A*x*x+B*x+C)).reduce((s,x)=>s+(x===0?0:sq.has(x)?1:-1),0);
 const even=p%3===1,e=a(0,0,1),b=a(3,9,0),tD=3*(b*b-2*p);
 const g=even?Array.from({length:p-1},(_,i)=>i+1).find(x=>pow(x,(p-1)/3)!==1):null, zeta=g?pow(g,(p-1)/3):null;
 const N=[0,0,0,0,0], K=[0,0,0];
 for(let z=0;z<q;z++){
  const z2=pow(z,2),z3=mul(z,z2),z4=pow(z,4), kap=mul((p+1)/2,mul(z,add(z4,p-1)));if(!kap)continue;
  if(even){const j=[1,zeta,mul(zeta,zeta)].indexOf(pow(kap,(q-1)/3));if(j<0)throw Error("cube mark");K[j]++;}
  let r=0;
  for(let t=0;t<q;t++)r+=add(mul(add(mul(add(mul(add(t,mul(4,z3)),t),mul(6%p,z2)),t),mul(4,z)),t),z4)===0;
  N[r]++;
 }
 function check(tag,viaFibers,tC,tV){const viaTrace=q+1-tC-tV*tD;
  if(viaFibers!==viaTrace)throw Error(JSON.stringify({p,tag,viaFibers,viaTrace,N,K}));
  return viaTrace;
 }
 const id=24+12*N[4],dbl=4*N[0],tC=4*(e*e-2*p);
 const out=even?[check("id",id,tC,3),check("double",id,tC,3)]:[check("transposition",id,tC,3),check("fourcycle",dbl,tC,-1)];
 if(even)for(const j of [1,2]){const d=pow(g,3-j),a4=a(0,0,pow(d,4)),a2=a(0,0,pow(d,2));
  out.push(check("oriented"+j,6+3*K[2*j%3],3*a4*a4+a2*a2-8*p,0));
 }
 log.push({p,N,K,out});
}
return log;
}
console.log(check(1201));
console.log(checkQuadratic());
```
