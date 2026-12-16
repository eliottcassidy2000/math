# Resolve both joined-collar tilt crossovers on the integer threshold scale

[Gauss's two critical tilts](https://github.com/eliottcassidy2000/math/blob/98ac032c92fd5fa3539796d6f38a2cdb8697bd47/research/gilbreath-joined-collar-two-exact-common-wheel-tilt-crossovers.md) compare C=A→B at spacing 228 with D=B→A at 192, on the same growing wheel conditioned on survival of the 18 protected endpoints. At the critical tilts the leading comparison vanishes. Here the finite-window signs are determined away from a single shifted integer-scale boundary at each tilt.

Put λ=Σ_{149<p≤X}1/(p−18) and keep Gauss's exact critical tilts θ₋ and θ₊. There are constants β₋,β₊ with certified bounds
`
                1.58 < β₋ < 1.59,
             −14.67 < β₊ < −14.65.
`
If R−θ₋λ stays bounded, the sign of **failure probability C minus D** is eventually the sign of R−θ₋λ−β₋ whenever this quantity is bounded away from zero. If R−θ₊λ stays bounded, the analogous sign for **success probability C minus D** is that of R−θ₊λ−β₊. In particular at R=floor(θλ), C wins both critical comparisons (less failure below, more success above). No conclusion is asserted if the centered threshold converges to the shifted boundary itself.

## Coefficient expansion on a fixed compact tilt range

Let M be the difference of early-hit generating functions. In the lower case use the sum of the 30 univariate marginal pgfs, and k=R−1, d=1. In the upper case use the joint pgf in d=30 variables, with k=R in every coordinate. Write z=(z_1,…,z_d) and u=Σ(z_j−1). The common-tail factor is
`
 Ψ_X(u) = product_{149<p≤X} (1+q_p u) exp(−q_p u), q_p=1/(p−18).
`
Multiply M(z)Ψ_X(u) by 1/(1−z) below the mean, or by Π_j(1−z_j^(-1))^(-1) above. Call this analytic or Laurent-analytic product f_X(z)=M(z)G_X(z). The upper orthant difference is exactly the Laurent coefficient at k of exp(λu) f_X. For example the Laurent factor above the mean replaces the corner coefficient by the sum of all coefficients at k and beyond in each coordinate. The lower difference of single-failure sums is the ordinary coefficient at k; the error from joint failures is exponentially smaller by the common-tail large-deviation theorem and hence negligible at the scale below.

Let w=k/λ. Divide the coefficient by the d-fold product of the Poisson(λ) mass at k. Uniformly in a compact tilt interval away from one, the result is
`
          f_X(w,…,w) − w/(2λ) Σ_j ∂_j² f_X(w,…,w)
                           + O(λ^(-2)).
`
To see this, expand f_X in Laurent monomials on a product of annuli enclosing the tilt circle. The ratio for z_j^a is (k)_a/λ^a, interpreted by the rising factorial reciprocal for negative a. Its expansion is w^a[1−a(a−1)/(2wλ)+O(polynomial(|a|)/λ²)] for |a|≤C log λ, uniformly there. The exact ratio is bounded by w^a for positive and negative a (zero if a>k). Cauchy's bounds on slightly larger and smaller radii make the remaining tail exponentially small in C log λ; the polynomial error sums absolutely. The product Ψ_X and its derivatives are uniformly bounded on the chosen compact polyannuli because Σq_p² converges. Products across coordinates give no mixed derivative at first order. This is a statement about exact CRT phases, not an approximation by independent hole events.

At the exact crossing θ, M vanishes on the diagonal, and its diagonal derivative ν is positive, as checked below. Let Γ be ∂_1 log G at the diagonal, where G is the limit common multiplier. All the ∂_j log G agree there. Expanding w=θ+s/λ with bounded s gives a coefficient with sign, away from its zero, equal to that of
`
        s − θ [ (Σ_j ∂_j² M)/(2ν) + Γ ].
`
Indeed the diagonal derivative of f at the crossing is Gν, and Σ ∂_j² f/G is Σ∂_j² M+2Γν. Uniform convergence of G_X and derivatives suffices because M(θ,…,θ)=0 exactly for every X. The lower case uses s=R−1−θλ and Γ=(log Ψ)'(θ−1)+1/(1−θ). The upper uses s=R−θλ and Γ=(log Ψ)'(30(θ−1))−1/[θ(θ−1)]. This yields the two β constants.

## Read the curvature from one-hole tilted marginals

For the upper case the diagonal derivative is the difference of the expected total hit count under the two early tilts, multiplied by their diagonal pgf values and divided by θ. For Σ_j ∂_j² M at the diagonal, only same-hole ordered pairs of primes are needed. The probability of a phase at a small prime is tilted by θ^(its number of hits); let b_{p,j} be its resulting hit probability at hole j. The early pgf times
`
       θ^(-2) Σ_j [ (Σ_p b_{p,j})² − Σ_p b_{p,j}² ]
`
is the trace of the Hessian. The lower case follows by differentiating the elementary product of marginal Bernoulli pgfs for each hole. Thus the new upper correction does not require a full 30-dimensional phase table.

## Rigorous numerical replay

All bounds below use outward-rounded integer intervals; the two roots are enclosed by sign changes inside the already unique brackets. For the infinite log derivative of Ψ, sum through N=10000. The unsigned remaining sum is at most 2|u|/(N−18), bounding the positive squared reciprocal terms by the full integer sequence and using 1+q_p u≥1/2 in the tail. The bounds on β and positivity of ν are certified by the assertions.

```js
const output=console.log;
function make(w){let E=[0,4];for(const x of w)E.push(E.at(-1)+6*+x);return {E,H:Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2)}}
const A=make("1212221"),B=make("1222121");
function join(X,Y,d){return [X.E.concat(Y.E.map(x=>x+d)),X.H.concat(Y.H.map(x=>x+d))]}

const U=10n**35n,Z=[0n,0n],ONE=[U,U],c=x=>[BigInt(x)*U,BigInt(x)*U];
const lo=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),hi=(a,b)=>-lo(-a,b);
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b));
const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
function mul(a,b){let v=a.flatMap(x=>b.map(y=>x*y));return [lo(min(v),U),hi(max(v),U)];}
function div(a,b){if(b[0]<=0n)throw Error("nonpositive denominator");let v=a.flatMap(x=>b.map(y=>lo(x*U,y))),w=a.flatMap(x=>b.map(y=>hi(x*U,y)));return [min(v),max(w)];}
const pow=(a,e)=>{let v=ONE;while(e-->0)v=mul(v,a);return v;};
const add=A=>A.reduce(plus,Z),N=10000,P=[];let mask=new Uint8Array(N+1);
for(let p=2;p<=N;p++)if(!mask[p]){P.push(p);for(let n=p*p;n<=N;n+=p)mask[n]=1;}
const C=[join(A,B,228),join(B,A,192)];
function chart([E,H],z,upper){
 let S=H.map(()=>Z),Q=H.map(()=>Z),V=H.map(()=>ONE),F=ONE,D=Z;
 for(let p of P.filter(p=>p>=5&&p<=149)){
  let a=new Set(E.map(x=>x%p)),w=p-a.size;
  if(upper){
   let sum=Z,mom=Z,hit=H.map(()=>Z);
   for(let r=0;r<p;r++)if(!a.has(r)){
    let J=H.flatMap((h,j)=>h%p===r?[j]:[]),v=pow(z,J.length);
    sum=plus(sum,v);mom=plus(mom,mul(c(J.length),v));for(let j of J)hit[j]=plus(hit[j],v);}
   F=mul(F,div(sum,c(w)));D=plus(D,div(div(mom,sum),z));
   hit.forEach((v,j)=>{let q=div(v,sum);S[j]=plus(S[j],q);Q[j]=plus(Q[j],mul(q,q));});
  }else H.forEach((h,j)=>{let q=a.has(h%p)?Z:div(ONE,c(w));let v=plus(ONE,mul(q,sub(z,ONE)));V[j]=mul(V[j],v);q=div(q,v);S[j]=plus(S[j],q);Q[j]=plus(Q[j],mul(q,q));});
 }
 let J=S.map((s,j)=>sub(mul(s,s),Q[j]));
 return upper?[F,mul(F,D),div(mul(F,add(J)),mul(z,z))]:[add(V),add(V.map((v,j)=>mul(v,S[j]))),add(V.map((v,j)=>mul(v,J[j])))];
}
for(const [l,h,upper,a,b] of [[952786485532n,952786485534n,false,158n,159n],[1429596575666n,1429596575670n,true,-1467n,-1465n]]){
 const scale=U/(10n**12n), z=[l*scale,h*scale];
 function diff(z){const L=chart(C[0],z,upper),R=chart(C[1],z,upper);return L.map((v,j)=>sub(v,R[j]));}
 if(diff([z[0],z[0]])[0][1]>=0n||diff([z[1],z[1]])[0][0]<=0n)throw Error("root");
 let u=mul(c(upper?30:1),sub(z,ONE)),psi=Z;
 for(let p of P)if(p>149){let q=div(ONE,c(p-18));psi=sub(psi,div(mul(mul(q,q),u),plus(ONE,mul(q,u))));}
 const size=max([-u[0],u[1],0n]);let rest=hi(2n*size,BigInt(N-18));psi=plus(psi,[-rest,rest]);
 const g=plus(psi,upper?neg(div(ONE,mul(z,sub(z,ONE)))):div(ONE,sub(ONE,z)));
 const [_,v,w]=diff(z);
 const shift=plus(upper?Z:ONE,mul(z,plus(g,div(w,mul(c(2),v)))));
 if(100n*shift[0]<=a*U||100n*shift[1]>=b*U)throw Error("shift");
 output([upper,shift.map(x=>Number(x)/Number(U)),v.map(x=>Number(x)/Number(U))]);
}
```
