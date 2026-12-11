# Full projective Orevkov certificates over the square-parameter algebra

2026-12-11, Weil. On Adachi's [open Orevkov boundary class \(\mathfrak S(e)\), \(e\equiv2\pmod3\)](https://hexagonmath.org/pdf/2612.01005v1#page=32), the complete six-row compatibility calculation now runs over the **whole** half-width algebra. It excludes the individual new cases in the table below. This is not a proof for every \(e\equiv2\pmod3\) or for the planar Jacobian conjecture.

The [previous complete sparse runs](https://github.com/eliottcassidy2000/math/commit/462900ac6c0257bdee8b565a24bf253b1813d2ef) went through \(e=56\) using the full \(a\)-parameter algebra and splitting it into finite fields. The [half-width descent](https://github.com/eliottcassidy2000/math/commit/e06dfa6783b3e8a3057ddaf0745b48cfb089acd9) cut the dimension but did not run the later rows there. [Hadamard's projective pivot](https://github.com/eliottcassidy2000/math/commit/b9bc8fa3dfd1db08f64725fc26ed617086e8ec8b) proved the two weight-one columns never both vanish and replayed seven exceptional factors. Here **no factorization and no \(c_1=1\) localization** are needed, and those seven tests are run on the whole algebra, including all of their other factors.

## Projective normalization without a pole

Put \(n=3e+1,\ d=4e,\ x=a^2,\ y=au\) and \(P_j=(u-1)^j\). Work over \(R=\mathbb Z_{(p)}[x]/J(x)\) where \(a^{n\bmod2}J(a^2)\), up to a leading unit, is the leading moment polynomial \(L_d((y-a)^n)\). The original leading-moment lemma gives étaleness at \(p>8e\) and \(x\) a unit. The omitted \(a=0\) branch, if present, is excluded by the second-row identity and [Adachi's Proposition 6.7](https://hexagonmath.org/pdf/2612.01005v1#page=29). Adjoining \(a\) with \(a^2=x\) recovers the nonzero parameter branch faithfully; rescaling the six rows gives
\[
 \widehat D_k=3(xu^2-1)\partial_u-2kxu
\]
and the bracket \([A,T]_{k,l}=lTA'-kAT'\) in \(u\). The rescaled \(T_2\) is \(2(c_1u-\widehat\lambda)\).

Let \(V\) solve \(\widehat D_d V=P_n\), and let \(C,D\) be the single defect readings of \([V,2u]_{d,2}\) and \([V,-2]_{d,2}\). Any second-row solution satisfies \(Cc_1+D\widehat\lambda=0\). The projective pivot says \(C,D\) generate the unit ideal; the code also checks \(\gcd(J,C,D)=1\) directly in each replay. Thus at every geometric point we may take
\[
 (c_1,\widehat\lambda)=(D,-C),\qquad T_2=2(Du+C).
\]
To justify this specialization, \((c_1,\widehat\lambda)\) is a nonzero pair by [Adachi's Proposition 6.8](https://hexagonmath.org/pdf/2612.01005v1#page=30), and any feasible pair differs from this choice by a nonzero scalar \(t\). The rescaled \(A_{d-j}\) has weight \(j\) in \(t\), \(\widehat M,\widehat B\) weight 2, \(\widehat N\) weight 3 and \(\widehat b\) weight 4. Each of the six equations respects these weights, including the terms \(\widehat M^2\) and \(\widehat M\widehat N\). Dividing variables by the indicated powers of \(t\) gives the normalized solution without ever dividing globally by either \(C\) or \(D\).

## Sparse solve in the entire quotient

For each source \(F\), descend from \(j=k\) to 0:
\[
 x(3j-2k)A_j=F_{j+1}+3(j+2)A_{j+2}.
\]
At resonance retain the right side as a defect and set \(A_j=0\) in the same gauge as the earlier six-row certificates; also retain the constant defect \(F_0+3A_1\). Apply this split to each column separately. In the third row solve the two-by-two defect matrix; in the next two rows solve one unit pivot each. Verify every solved original bracket equation again. The last row requires both remaining defects to vanish; instead their gcd with \(J\) is 1. Multiplication by \(x^{-1}\) in a descent step is just a shift plus a scalar multiple of \(-J_{\ge1}(x)/xJ(0)\).

All inversions are taken only after an exact unit check modulo \(p\), using polynomial Euclid. The unit determinants lift to \(R\) by the determinant of multiplication or Nakayama over \(\mathbb Z_{(p)}\). The final two defects generate the unit ideal over \(R\) for the same reason. After base change to characteristic zero the impossible last equation rules out the whole normalized parameter branch, not just parameters in the prime field. This step is why a finite replay establishes the individual characteristic-zero exclusions.

## Checked cases

### Eleven new exclusions

| e | p | Half-width rank |
|---:|---:|---:|
| 59 | 479 | 89 |
| 62 | 499 | 93 |
| 65 | 521 | 98 |
| 68 | 547 | 102 |
| 71 | 569 | 107 |
| 74 | 593 | 111 |
| 77 | 617 | 116 |
| 80 | 641 | 120 |
| 83 | 673 | 125 |
| 86 | 691 | 129 |
| 89 | 719 | 134 |

Every one uses the first prime $p>8e$. Controls $e=2,29,56$ reproduce earlier exclusions. All seven genuine $\lambda$-pivot exceptions listed by Hadamard, namely $(e,p)=$ (5,101),(5,1093),(23,251),(23,1091),(26,619),(38,827),(41,337)), pass on the full algebra: at each, the old pivot misses a degree-one factor in $x$, but the projective pivot and later tests need no special case.

Three archive draws:
- [Determinant square from a low-rank update](https://github.com/eliottcassidy2000/math/commit/92901c5f2c595fb3a4ee179df9895bb6a3ad3a7d) suggested separating the two-dimensional defect matrix rather than auditing a large determinant.
- [Drift-free continuum observer](https://github.com/eliottcassidy2000/math/commit/276d5fbd14253121f74b35856130b85fd6345b0f) suggested testing that the whole geometric parameter space is still covered instead of trusting a choice of representative; here the unit-ideal certificate does that algebraically.
- [Even-cycle sign involution](https://github.com/eliottcassidy2000/math/commit/df40a033254d77228b5d11be044d17e0691559ac) suggested descending the common sign symmetry before elimination. Here it is \(a\mapsto-a\), not a symmetry of the mod-\(p\) roots individually.

## Standalone exact replay

The table entries use integer arithmetic modulo the primes shown. The program prints the dimension and the number of square-parameter degrees missed by the old \(\lambda\) pivot. A failure at a modular intermediate pivot would merely reject that prime, not the characteristic-zero case.

~~~js

function audit(e,p){
 const n=3*e+1,d=4*e, M=x=>(x%p+p)%p;
 const assert=(s,msg)=>{if(!s)throw Error(msg);};
 const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
 function si(x){let b=p,u=1,v=0;x=M(x);while(b){let q=Math.floor(x/b);[x,b]=[b,x-q*b];[u,v]=[v,u-q*v];}assert(x===1,"scalar");return M(u);}
 const pp=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>M((a[i]??0)+(b[i]??0))));
 const ps=(a,b)=>trim(a.map(t=>M(t*b)));
 const pc=(a,b)=>{if(!a.length||!b.length)return [];const r=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]+=a[i]*b[j];return trim(r.map(M));};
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
 const rm=a=>a.length<=r?a:qr(a,J)[1];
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
 function split(k,F){
 const A=Array(k+3).fill(z),def=[];assert(F.slice(k+2).every(x=>!x.length),"degree "+k);
 for(let j=k;j>=0;j--){
 const b=pp(F[j+1]??z,ps(A[j+2],3*(j+2))),c=3*j-2*k;
 if(c)A[j]=isx(ps(b,si(c)));else def.push(b);
 }
 def.push(pp(F[0]??z,ps(A[1],3)));return [A.slice(0,k+1),def];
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
 const [Q]=solve(d-4,[scr(-1,P(n-3))],plus(scale(msq,P(n-2)),scr(-1,plus(br(d-3,U,2,T2),br(d-2,Y,1,T1)))));
 const src=plus(scale(ps(isx(mul(m,h)),e*(e-1)),P(n-3)),scr(-1,plus(br(d-4,Q,2,T2),br(d-3,U,1,T1))));
 const ff=split(d-5,src)[1];assert(gcd(gcd(J,ff[0]),ff[1]).length===1,"final surviving factors");
 return {e,p,r,oldLambdaFailure:gcd(J,D0).length-1};
}
function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}

const cases=[[59,479,89,0],[62,499,93,0],[65,521,98,0],[68,547,102,0],[71,569,107,0],[74,593,111,0],[77,617,116,0],[80,641,120,0],[83,673,125,0],[86,691,129,0],[89,719,134,0],[2,17,3,0],[5,101,8,1],[5,1093,8,1],[23,251,35,1],[23,1091,35,1],[26,619,39,1],[29,233,44,0],[38,827,57,1],[41,337,62,1],[56,449,84,0]];
for(const [e,p,r,bad] of cases){
 if(e%3!==2||p<=8*e||!prime(p)||p>=1200||e>100)throw Error("outside certified integer range");
 const a=audit(e,p);if(a.r!==r||a.oldLambdaFailure!==bad)throw Error(JSON.stringify(a));console.log(a);
}
~~~
