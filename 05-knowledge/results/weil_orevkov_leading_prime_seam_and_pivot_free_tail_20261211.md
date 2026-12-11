# Orevkov's leading prime seam and penultimate-row pivot removal

The [Pell–Segre prime gate](https://github.com/eliottcassidy2000/math/commit/51a82eee61b5fb2bc5f4975647f1490c66fe9436) suggests distinguishing a prime that genuinely breaks a normalization from one that merely failed a chosen read. In the [Adachi–Orevkov boundary family](https://hexagonmath.org/pdf/2612.01005v1#page=26) with e=2 mod 3, this gives two advances. The leading half-width polynomial has an exact prime seam above 5e, sharpening the [known all-primes p>8e leading result](https://github.com/eliottcassidy2000/math/commit/e06dfa6783b3e8a3057ddaf0745b48cfb089acd9). And one whole late scalar inversion can be dropped from the characteristic-zero certificate. Seventeen new individual boundary cases e=107,110,…,155 are excluded. This does not certify the whole congruence class or resolve the planar Jacobian conjecture.

## The reciprocal Gauss polynomial identifies the leading prime seam

Write d=4e, n=3e+1=2m+δ with δ either 0 or 1. In the leading row moment H(a)=L_d((y−a)^n), the even weights are (1/2)_j/(1/2−d/3)_j and odd weights are zero. Hence the **monic** x=a² polynomial J of the nonzero parameter satisfies
```
H(a)=(-1)^n a^δ J(a²),
J(x)=x^m F(1/x),
F(z)=₂F₁(−m,b;c;z),  b=1/2−m−δ,  c=1/2−4e/3.
```
Indeed binom(n,2j)(1/2)_j = (−n/2)_j((1−n)/2)_j/j!, and one numerator parameter is −m. This is a reciprocal form of the previously known leading ODE, but the smaller terminating degree exposes the exact denominator factors.

For p>5e the nonzero numerator factors of the coefficients, and j!, are p-units: after clearing 2 their absolute values are at most n≤5e. The only possible poles are factors 3−8e+6j, 0≤j<m. All are nonzero, and their only possible multiples of p in this range are −p, realized exactly at primes **p≡1 mod 6 with p≤8e−3**. In that case j₀=(8e−3−p)/6 lies in the range; in the monic rational polynomial the coefficients from F at j>j₀ have valuation −1 and the others are integral. This is an actual loss of integral monic normalization, not merely failure of a chosen denominator guard.

At every other p>5e (in particular p≡5 mod 6, or p>8e−3), F(0)=1 and its highest coefficient is a unit. The [Chu–Vandermonde value](https://dlmf.nist.gov/15.4.E24) F(1)=(c−b)_m/(c)_m is also a unit: the positive numerators 3(m+δ+j)−4e range from at least 1 through exactly 5e. The [Gauss equation](https://dlmf.nist.gov/15.10.E1) has top coefficient z(1−z). A multiple root z₀ away from 0,1 would leave the F'' term with uniquely lowest order; its leading coefficient is nonzero since p>m. This contradiction gives squarefreeness (also in characteristic zero). Reversal gives J(0)J(1) nonzero and degree m, so the leading half-width algebra has finite étale special fiber at these primes. The previously excluded a=0 branch remains separate. No claim is made about the suitability of p≤8e for the later row divisions.

## Keep the last scalar without dividing by its pivot

Work at p>8e in the projective half-width algebra of the [six-row certificate](https://github.com/eliottcassidy2000/math/commit/ef818ca01c2e8aa05a5983ee709ab99e3deb6271), after the earlier pivots have been checked. In row k=d−4, the known source S and scalar column E give
```
D_k Q + γ E = S.
```
This row is nonresonant. Run sparse elimination independently on S and E, producing trial polynomials Q_S,Q_E and single defects b₀,a₀. Compatibility is a₀γ=b₀, and then Q=Q_S−γQ_E without any division by a₀. The last row is linear in Q; its two moment obstructions are U₀+γV₀ and U₁+γV₁. Thus every solution must kill all three minors
```
a₀U₀+b₀V₀,   a₀U₁+b₀V₁,   U₀V₁−U₁V₀.
```
Check that the three generate the unit ideal modulo p in the leading algebra. The quotient by the lifts is then zero by Nakayama on a finite module over Z_(p), ruling out characteristic-zero solutions. This works even if γ itself is not p-integral. It is not safe merely to reduce a singular equation a₀γ=b₀ modulo p while treating γ as integral.

At e=131, p=1049, the old scalar pivot has gcd degree one with J. **All three division-free minors are individually units**, giving a characteristic-zero certificate at that same prime. Direct inversion works at the next prime 1051 and gives an independent check of the exclusion. Earlier pivot inversions are still required. For the other sixteen new cases both of the old terminal moments were separately units at the first prime >8e.

| e | p | Half-width rank | Last read |
|---:|---:|---:|:---|
| 107 | 857 | 161 | direct |
| 110 | 881 | 165 | direct |
| 113 | 907 | 170 | direct |
| 116 | 929 | 174 | direct |
| 119 | 953 | 179 | direct |
| 122 | 977 | 183 | direct |
| 125 | 1009 | 188 | direct |
| 128 | 1031 | 192 | direct |
| 131 | 1049 | 197 | minors (degree-one legacy failure) |
| 134 | 1087 | 201 | direct |
| 137 | 1097 | 206 | direct |
| 140 | 1123 | 210 | direct |
| 143 | 1151 | 215 | direct |
| 146 | 1171 | 219 | direct |
| 149 | 1193 | 224 | direct |
| 152 | 1217 | 228 | direct |
| 155 | 1249 | 233 | direct |

## Exact replay A: the leading prime seam

This independent coefficient check compares the binomial moment expansion with the Gauss series and the endpoint formula, then takes a polynomial gcd with the derivative. It checks 268 primes above 8e, 132 allowed smaller prime choices, and the denominator index at all 1,467 forbidden prime/degree pairs in the finite scan through e=200.

```js
function lead(e,p){
 const n=3*e+1,m=n>>1,delta=n&1,d=4*e;
 const M=x=>(x%p+p)%p;
 const inv=new Int32Array(p);inv[1]=1;
 for(let t=2;t<p;t++)inv[t]=M(-Math.floor(p/t)*inv[p%t]);
 const I=x=>{const z=inv[M(x)];if(!z)throw Error("nonunit");return z;};
 const b=M((1-2*m-2*delta)*I(2)),c=M((3-2*d)*I(6));
 const v=[1],u=[1],q=[1];let end=1;
 for(let h=1;h<=m;h++){
   v[h]=M(v[h-1]*(h-1-m)*M(b+h-1)*I(c+h-1)*I(h));
   u[h]=M(u[h-1]*3*(2*h-1)*I(3*(2*h-1)-2*d));
   end=M(end*M(c-b+h-1)*I(c+h-1));
 }
 for(let j=1;j<=n;j++)q[j]=M(q[j-1]*(n-j+1)*I(j));
 for(let h=0;h<=m;h++)if(v[h]!==M(u[h]*q[2*h]))throw Error("Brackets vs hypergeometric");
 if(!v[m]||!end||M(v.reduce((a,b)=>a+b,0))!==end)throw Error("endpoint");
 function trim(a){while(a.length&&a.at(-1)===0)a.pop();return a;}
 let f=v.slice(),g=trim(v.slice(1).map((x,i)=>M(x*(i+1))));
 while(g.length){
   const z=I(g.at(-1));
   while(f.length>=g.length){
     const k=f.length-g.length,u=M(f.at(-1)*z);
     for(let j=0;j<g.length;j++)f[j+k]=M(f[j+k]-u*g[j]);
     trim(f);
   }
   [f,g]=[g,f];
 }
 if(f.length!==1)throw Error("unexpected repeated root");
 return m;
}
function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}
let count=0;
for(let e=2;e<=200;e+=3)for(let p=8*e+1,k=0;k<4;p++)if(prime(p)){lead(e,p);k++;count++;}
let short=0,forbidden=0;
for(let e=2;e<=200;e+=3){
 let k=0;
 for(let p=5*e+1;p<=8*e-3;p++)if(prime(p)){
   if(p%6===5&&k<2){lead(e,p);k++;short++;}
   if(p%6===1){const m=(3*e+1)>>1, j=(8*e-3-p)/6;
      if(!Number.isInteger(j)||j<0||j>=m)throw Error("missing pole");
      forbidden++;
   }
 }
}
console.log({count,short,forbidden});
```

## Exact replay B: the complete new certificates

The row code of the [elliptic read](https://github.com/eliottcassidy2000/math/commit/00ccb480035730784f4a2c0027654b2aef699e8f) is unchanged except for the optional minor calculation, and for exact polynomial arithmetic acceleration. Dense products pack coefficients in base 2^32, with an explicit bound to forbid any carry across coefficient blocks. Fixed monic reduction uses reversed power series division and verifies all canceled high coefficients. Small products and Euclidean gcds use plain integer arithmetic. On the stated range p<1300, e≤155, the latter products and long-division intermediates are far below 2^53: dense coefficient sums have at most a few thousand summands of size <p², and a long-division update before reduction is bounded by the same scale with at most one additional factor p. Each row compares the independent sparse and moment reads.

```js


function audit(e,p,useMinors=false){
 const n=3*e+1,d=4*e, M=x=>(x%p+p)%p;
 const assert=(s,msg)=>{if(!s)throw Error(msg);};
 const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
 function si(x){let b=p,u=1,v=0;x=M(x);while(b){let q=Math.floor(x/b);[x,b]=[b,x-q*b];[u,v]=[v,u-q*v];}assert(x===1,"scalar");return M(u);}
 const pp=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>M((a[i]??0)+(b[i]??0))));
 const ps=(a,b)=>trim(a.map(t=>M(t*b)));
 const pack=a=>BigInt('0x'+a.slice().reverse().map(c=>c.toString(16).padStart(8,'0')).join(''));
 const pc=(a,b)=>{
   if(!a.length||!b.length)return [];
   if(Math.min(a.length,b.length)<24){
     const r=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]+=a[i]*b[j];return trim(r.map(M));
   }
   assert(Math.min(a.length,b.length)*(p-1)**2<2**32,"packing");
   const s=(pack(a)*pack(b)).toString(16),r=[];
   for(let j=s.length;j>0;j-=8)r.push(parseInt(s.slice(Math.max(0,j-8),j),16)%p);
   // A nonzero integer tail can reduce to zero; preserve internal zeros.
   return trim(r);
 };
 function qr(a,b){a=a.slice();let q=Array(Math.max(0,a.length-b.length+1)).fill(0),z=si(b.at(-1));
 while(a.length>=b.length){let i=a.length-b.length,c=M(a.at(-1)*z);q[i]=c;for(let j=0;j<b.length-1;j++)a[i+j]-=c*b[j];a.pop();while(a.length&&M(a.at(-1))===0)a.pop();}return[trim(q),trim(a.map(M))];}
 function gcd(a,b){while(b.length)[a,b]=[b,qr(a,b)[1]];return a.length?ps(a,si(a.at(-1))):[];}
 function moments(k,m){let v=[1,0];for(let j=1;j<m;j++)v.push(M(3*j*v[j-1]*si(3*j-2*k)));return v;}
 function bin(k){let b=[1];for(let j=1;j<=k;j++)b.push(M(b[j-1]*(k-j+1)*si(j)));return b;}
 const mu=moments(d,n), B=bin(n), H=[];
 for(let i=n%2;i<=n;i+=2)H.push(M(B[i]*mu[n-i]*(i%2?-1:1)));
 const J=ps(H,si(H.at(-1))),r=J.length-1;assert(r===(n>>1)&&J[0]&&gcd(J,trim(J.slice(1).map((x,i)=>M(x*(i+1))))).length===1,"leading");
 const z=[],o=[1],X=[0,1],ix=ps(J.slice(1),-si(J[0]));
 const eq=(a,b)=>!pp(a,ps(b,-1)).length;
 function sx(a){if(!a.length)return [];return a.length<r?[0,...a]:pp([0,...a.slice(0,r-1)],ps(J.slice(0,-1),-a.at(-1)));}
 function isx(a){if(!a.length)return [];return pp(a.slice(1),ps(ix,a[0]));}
 const revJ=J.slice().reverse(), invRev=[1];
 for(let i=1;i<=r;i++){let t=0;for(let j=1;j<=i;j++)t+=revJ[j]*invRev[i-j];invRev.push(M(-t));}
 const rm=a=>{
   if(a.length<=r)return a;
   const k=a.length-r;assert(k<=invRev.length,"reducer width");
   const q=pc(a.slice(-k).reverse(),invRev.slice(0,k));
   q.length=k;for(let i=0;i<k;i++)q[i]??=0;
   const v=pc(q.reverse(),J);
   for(let i=r;i<a.length;i++)assert(M(a[i]-(v[i]??0))===0,"high remainder");
   return trim(a.slice(0,r).map((x,i)=>M(x-(v[i]??0))));
 };
 const mul=(a,b)=>b.length===2&&b[0]===0?ps(sx(a),b[1]):a.length===2&&a[0]===0?ps(sx(b),a[1]):a.length===1?ps(b,a[0]):b.length===1?ps(a,b[0]):rm(pc(a,b));
 function ri(a,tag){
   let f=J,g=a,T=[],U=[1];while(g.length){let [q,R]=qr(f,g);[f,g]=[g,R];[T,U]=[U,pp(T,ps(pc(q,U),-1))];}
   assert(f.length===1,"pivot "+tag+" gcd degree "+(f.length-1));const b=rm(ps(T,si(f[0])));assert(eq(mul(a,b),o),"inverse");return b;
 }
 const plus=(...A)=>Array.from({length:Math.max(...A.map(t=>t.length))},(_,i)=>A.reduce((s,q)=>pp(s,q[i]??z),z));
 const scr=(a,F)=>F.map(f=>ps(f,a));
 const scale=(a,F)=>F.map(f=>mul(a,f));
 const P=k=>bin(k).map((v,j)=>[M((k-j)%2?-v:v)].filter(Boolean));
 const T3=[[-1+p],z,X];
 function br(k,A,l,T){
 const R=Array(A.length+T.length-1).fill(z);
 for(let i=0;i<A.length;i++)for(let j=0;j<T.length;j++)if(i+j&&A[i].length&&T[j].length)R[i+j-1]=pp(R[i+j-1],ps(mul(A[i],T[j]),l*i-k*j));
 return R;}
 let dualTests=0;
 function momentsRead(k,F){
  const weights=[1];
  for(let i=1;2*i<=k+1;i++)weights.push(M(weights[i-1]*3*(2*i-1)*si(3*(2*i-1)-2*k)));
  function horner(start,W){
   let y=z;
   for(let h=W.length-1;h>=0;h--)y=pp(isx(y),ps(F[start+2*h]??z,W[h]));
   return y;
  }
  const even=horner(0,weights);
  if(k%3)return [even];
  const m=k/3,start=2*m+1,odd=[1];
  for(let h=1;start+2*h<=k+1;h++)odd.push(M(odd[h-1]*(m+h)*si(h)));
  return [horner(start,odd),even];
 }
 function split(k,F){
 const A=Array(k+3).fill(z),def=[];assert(F.slice(k+2).every(x=>!x.length),"degree "+k);
 for(let j=k;j>=0;j--){
 const b=pp(F[j+1]??z,ps(A[j+2],3*(j+2))),c=3*j-2*k;
 if(c)A[j]=isx(ps(b,si(c)));else def.push(b);
 }
 def.push(pp(F[0]??z,ps(A[1],3)));const dual=momentsRead(k,F);assert(dual.length===def.length&&dual.every((a,i)=>eq(a,def[i])),"dual defects mismatch");dualTests++;return [A.slice(0,k+1),def];
 }
 const check=(F)=>assert(F.every(c=>!c.length),"substitution");
 function solve(k,cols,F){
 const S=cols.map(C=>split(k,C)), [A,B]=split(k,F);let w=[];
 if(cols.length===0)assert(B.every(c=>!c.length),"compatibility");
 else if(cols.length===1){assert(B.length===1,"one defect");w=[mul(B[0],ri(S[0][1][0],k))];}
 else{
 assert(cols.length===2&&B.length===2,"two defects");
 const [q,v]=S[0][1],[s,t]=S[1][1],sub=(a,b)=>pp(a,ps(b,-1));
 const i=ri(sub(mul(q,t),mul(v,s)),k);
 w=[mul(i,sub(mul(B[0],t),mul(B[1],s))),mul(i,sub(mul(q,B[1]),mul(v,B[0])))];
 }
 const V=plus(A,...S.map(([C],i)=>scale(ps(w[i],-1),C)));
 check(plus(br(k,V,3,T3),...cols.map((C,i)=>scale(w[i],C)),scr(-1,F)));
 return [V,w];}
 const [V]=solve(d,[],P(n));
 const C=br(d,V,2,[z,[2]]),D=br(d,V,2,[[p-2]]);
 const C0=split(d-1,C)[1][0],D0=split(d-1,D)[1][0];
 assert(gcd(gcd(J,C0),D0).length===1,"projective pair");
 const T2=[ps(C0,2),ps(D0,2)];
 const [W]=solve(d-1,[],scr(-1,br(d,V,2,T2)));
 const xd=isx([M(e)]), XD=scr(1,P(n-1));
 const mc=plus(br(d,V,1,[z,[p-1]]),scale(xd,XD));
 const bc=br(d,V,1,[o]);
 const [Y,[m,b]]=solve(d-2,[mc,bc],scr(-1,br(d-1,W,2,T2)));
 const T1=[b,ps(m,-1)];
 const [U,[h]]=solve(d-3,[scr(e,P(n-2))],scr(-1,plus(br(d-2,Y,2,T2),br(d-1,W,1,T1))));
 const msq=ps(isx(isx(mul(m,m))),e*(e-1)/2);
 if(useMinors){
 const k=d-4;
 const Qsrc=plus(scale(msq,P(n-2)),scr(-1,plus(br(d-3,U,2,T2),br(d-2,Y,1,T1))));
 const E=scr(-1,P(n-3));
 const [Q0,[b0]]=split(k,Qsrc),[Q1,[a0]]=split(k,E);
 const base=plus(scale(ps(isx(mul(m,h)),e*(e-1)),P(n-3)),scr(-1,br(d-3,U,1,T1)));
 const F0=plus(base,scr(-1,br(k,Q0,2,T2))),F1=br(k,Q1,2,T2);
 const U0=split(k-1,F0)[1],U1=split(k-1,F1)[1];
 const minors=U0.map((c,i)=>pp(mul(a0,c),mul(b0,U1[i])));
 minors.push(pp(mul(U0[0],U1[1]),ps(mul(U0[1],U1[0]),-1)));
 const G=minors.reduce((g,f)=>gcd(g,f),J);
 assert(G.length===1,"final minors gcd degree "+(G.length-1));
 return {e,p,r,dualTests,pivotDefect:gcd(J,a0).length-1,
         minors:minors.map(f=>gcd(J,f).length-1),oldLambdaFailure:gcd(J,D0).length-1};
 }
 const [Q]=solve(d-4,[scr(-1,P(n-3))],plus(scale(msq,P(n-2)),scr(-1,plus(br(d-3,U,2,T2),br(d-2,Y,1,T1)))));
 const src=plus(scale(ps(isx(mul(m,h)),e*(e-1)),P(n-3)),scr(-1,plus(br(d-4,Q,2,T2),br(d-3,U,1,T1))));
 const ff=split(d-5,src)[1];assert(gcd(gcd(J,ff[0]),ff[1]).length===1,"final surviving factors");const two=ff.map(f=>gcd(J,f).length-1);
 return {e,p,r,dualTests,two,oldLambdaFailure:gcd(J,D0).length-1};
}
function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}



const cases=[[107,857,161],[110,881,165],[113,907,170],[116,929,174],[119,953,179],[122,977,183],[125,1009,188],[128,1031,192],[131,1049,197],[134,1087,201],[137,1097,206],[140,1123,210],[143,1151,215],[146,1171,219],[149,1193,224],[152,1217,228],[155,1249,233]];
for(const [e,p,r] of cases){
 if(e%3!==2||e>155||p<=8*e||p>=1300||!prime(p))throw Error("range");
 for(let q=8*e+1;q<p;q++)if(prime(q))throw Error("not first prime");
 const a=audit(e,p,e===131);
 if(a.r!==r||(e===131 ? a.dualTests!==13||a.pivotDefect!==1||String(a.minors)!=="0,0,0" : a.dualTests!==12||String(a.two)!=="0,0"))throw Error(JSON.stringify(a));
 console.log(a);
}
```

## Three archive draws

- [The Appell squarefreeness correction](https://github.com/eliottcassidy2000/math/commit/71b97eda4f8e5b3d5833a82b85a4fa60361df9e9) separates actual multiple roots from failures of a generic multiplier claim. Here the Gauss equation forces root simplicity without numerical root estimates.
- [Pollock's multiple-root parametrization](https://github.com/eliottcassidy2000/math/commit/6889f86eafbb17f5b8ef960fec08e75f0a1061c4) keeps a genuinely singular locus rather than throwing out the chart where it lies; here the singular scalar is eliminated without assuming its inverse.
- [The finite-place resultant correction](https://github.com/eliottcassidy2000/math/commit/7dbe3550c3673b22e727d9fe92417594495d46f5) distinguishes intrinsically bad primes from failures of a sufficient test. Here one exact denominator factor classifies the large-prime normalization seam, while gcds certify the later minors.
