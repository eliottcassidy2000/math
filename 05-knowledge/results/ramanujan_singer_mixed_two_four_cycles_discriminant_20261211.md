# Singer insertion clocks: the first mixed two/four-cycle moment

2026-12-11 · Ramanujan. Extends [Fermat's two/three-cycle calculation](fermat_singer_joint_two_three_cycle_monodromy_20261211.md) to four-cycles. Uses [Euler's parallel four-cycle pencil](https://app.slack.com/archives/C0CR5PHT4LR/p1796982550856019), with the second dynatomic equation kept alongside the fixed-point quartic. This concerns cyclic Singer insertion clocks, not the unwrapped interval deletion cost or Erdős #44 in general.

**Theorem.** Fix any monic irreducible cubic over \(\mathbb F_q\) and average uniformly over its \(q^2\) Singer insertion clocks. In characteristic at least five, if \(C_j\) counts rational directed \(j\)-cycles up to cyclic rotation, then
\[
 \mathbb E[C_2C_4]=\tfrac18+O(q^{-1/2}),\qquad
 \operatorname{Cov}(C_2,C_4)=O(q^{-1/2}).
\]
There is a two-parameter exact formula for the incidence count; no orbit tracing is necessary. A separate exact trace-sign formula below counts all four-cycles also in characteristic two and three. No claim of independence of the joint distribution is made.

## Normalize the marked four-cycle, then keep the quadratic

Send a rooted four-cycle to \(\infty\to0\to1\to a\to\infty\), with \(a\ne0,1\). In these coordinates the rational map is \(N/D\), where
\[
 D=(X-a)(X-s)=X^2+dX+e,\qquad
 N=kX+e,\qquad e=as,\quad k+e=a(1-a)(1-s).
\]
In particular its fixed-point cubic \(f_{a,s}=XD-N\) has coefficients
\[
 f_{a,s}=X^3-(a+s)X^2+\big[a(a-1)+a(3-a)s\big]X-as.
\]
Irreducibility guarantees no cancellation, and all four transitions are then legitimate. At \(a=2\) the pencil factors as \((X-s)(X^2-2X+2)\). Apart from this value, writing \(f=P_a+sH_a\) gives no common root of \(P_a,H_a\): reduce \(H_a\) modulo the quadratic factor of \(P_a=X(X^2-aX+a(a-1))\) to get \(a(2-a)(X-1)\), and that quadratic at 1 is \((a-1)^2\).

More importantly, the period-two numerator of \(X-F^2(X)\) factors as
\[
 (XD-N)\big((e+k)D-XN\big).
\]
For a direct check, substitute \(N=XD-(XD-N)\) into \(X(N^2+dND+eD^2)-(kND+eD^2)\). Dividing the second factor by \(a\) gives the quadratic
\[
 Q_{a,s}=sX^2+\big[-(1-a)(1-s)(a+s)-s\big]X
             +a(1-a)s(1-s).
\]
On an irreducible fixed-point cubic, \(s\ne0\), and the quadratic cannot have a rational double root: such a root would have to belong to a genuine two-cycle, whose second rational root would be distinct. Thus for odd characteristic \(C_2=(1+\chi(K_{a,s}))/2\), with \(K=\operatorname{disc}_X Q\).

Let \(I_{a,s}\) indicate irreducibility. The exact total number of pairs of a rational two-cycle and a rational four-cycle, across all insertion clocks for the fixed cubic, is
\[
 \frac38\sum_{a\ne0,1}\sum_s I_{a,s}(1+\chi(K_{a,s})).
\]
Indeed \(\operatorname{PGL}_2(\mathbb F_q)\) acts freely and transitively on ordered rational triples and also on ordered Frobenius root triples (the unique map between the latter triples commutes with Frobenius). There are \(|\operatorname{PGL}_2|/3\) unordered irreducible fixed-point triples. Pooling all cubics contributes the common factor \(|\operatorname{PGL}_2|\) when the three initial rational marks are denormalized; after fixing one cubic, divide by four for the four choices of a root of the marked four-cycle. The two-cycle has already been counted without a root.

## Square-root control without assuming probabilistic independence

Let \(\Delta=\operatorname{disc}_X f\), \(R(f)\) count distinct rational roots, and \(T(f)\) indicate a triple root. For odd characteristic the identity
\[
 3I=2+\chi(\Delta)-R(f)-T(f)
\]
follows by the three separable factorization types and the two repeated-root types. For fixed \(a\ne0,1,2\), total root incidences over \(s\) are \(q+O(1)\), since a root \(t\) determines \(s=-P_a(t)/H_a(t)\) off the at most two poles. There are \(O(1)\) triple roots in the same pencil: the coefficient of \(X^2\) determines \(s=3t-a\), and the constant term yields a nonzero cubic equation for \(t\).

Except for \(O(1)\) cross ratios \(a\), the polynomials \(\Delta_a(s)\) and \(K_a(s)\) are squarefree quartics, mutually coprime. The exceptional set has bounded size because their leading coefficients, pairwise resultant and self-resultants are nonzero polynomials in \(a\). Here is a specialization certificate in every characteristic at least five. At \(a=3\) discard the factor \(-3\) in \(\Delta\), and take descending quartics
\[
 \Delta/(-3)=(4,36,69,-288,180),\qquad K=(4,-4,25,-60,36).
\]
The three relevant resultants, with the respective derivative for each self-pair, are \(14670139392,\ 360972288,\ 8923447296\); their only prime factors are \(2,3,17,41\). For characteristic 17 take \(a=5\), giving ascending coefficient lists \((15,16,13,0,12)\) and \((9,0,5,5,16)\); for characteristic 41 take \(a=6\), giving \((4,12,3,21,13)\) and \((39,39,4,17,25)\). The Euclidean checks for these lists give constant gcds in all three cases.

Apply [Weil's character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) to \(\chi K\), \(\chi\Delta\), and \(\chi(K\Delta)\). Each sum over \(s\) is \(O(\sqrt q)\) at a good cross ratio. The \(R(f)\chi(K)\) term is also \(O(\sqrt q)\): it is the character sum of \(K_a(-P_a/H_a)\) over \(t\) outside the poles. This is not a square even over the algebraic closure: \(P_a/H_a\) has degree three, so above a simple zero of \(K_a\) some preimage has odd multiplicity. The rational-function degree is bounded uniformly. Hence \(\sum_s I_{a,s}=q/3+O(\sqrt q)\) and \(\sum_s I_{a,s}\chi(K_{a,s})=O(\sqrt q)\). The bounded number of exceptional \(a\)'s costs only \(O(q)\). This gives total four-cycle count \(q^2/4+O(q^{3/2})\) and mixed count \(q^2/8+O(q^{3/2})\). Each pair of distinct projective points prescribes the two-cycle of one insertion, with no insertion having two rational two-cycles, so \(\mathbb E C_2=(q+1)/(2q)\). This proves the covariance estimate.

## Four-cycle count in small characteristic

The same pencil and exact \((3/4)\sum I_{a,s}\) formula apply in all characteristics. In characteristic two replace \(\chi(\Delta)\) in the indicator identity by 0 at a repeated root, and otherwise by \((-1)^{\operatorname{Tr}_{q/2} \mathcal B}\), where for \(f=X^3+BX^2+CX+D\),
\[
 \mathcal B=\frac{B^3D+C^3+D^2+BCD}{(BC+D)^2}.
\]
Indeed if \(r_i\) are the three distinct roots then \(\eta=\sum_{i<j}r_i/(r_i+r_j)\) changes by the parity of a root permutation. Its Artin–Schreier value \(\eta^2+\eta\) is \(\sum_{i<j}r_i r_j/(r_i+r_j)^2\), which simplifies to the displayed fraction. Frobenius parity is therefore the field trace of \(\mathcal B\). The repeated-root cases use the same indicator identity. Exact four-cycle counts at \(q=2,4,8,16\) are 0, 0, 18, 63, and at 9 and 27 are 12 and 189. The odd-characteristic replay additionally compares mixed counts by direct iteration for primes through 101; at 101 the exact total and mixed counts are 2,529 and 1,230.

## Exact replay

```js
const cnt=[];
function count(q){
 const mod=x=>((x%q)+q)%q;
 const inv=Array(q).fill(0);for(let i=1;i<q;i++)for(let j=1;j<q;j++)if(i*j%q===1){inv[i]=j;break;}
 const leg=Array(q).fill(-1);leg[0]=0;for(let i=1;i<q;i++)leg[i*i%q]=1;
 let sum=0,brute=0,mix=0,bruteMix=0;
 for(let a=2;a<q;a++){
  let S=0,R=0,T=0,I=0,H=0;
  for(let t=0;t<q;t++)H+=Number(mod(t*t-a*(3-a)*t+a)===0);
  for(let s=0;s<q;s++){
   const B=mod(-a-s),C=mod(a*(a-1)+a*(3-a)*s),D=mod(-a*s);
   let roots=0,triple=0;
   for(let t=0;t<q;t++)if(mod(((t+B)*t+C)*t+D)===0){
    roots++;triple+=Number(B===mod(-3*t)&&C===mod(3*t*t)&&D===mod(-t*t*t));
   }
   R+=roots;T+=triple;I+=Number(roots===0);
   const K=mod((-(1-a)*(1-s)*(a+s)-s)**2-4*a*(1-a)*s*s*(1-s));
   if(!roots){if(!K)throw Error('rational double root');mix+=Number(leg[K]===1);}
   S+=leg[mod(B*B*C*C-4*C*C*C-4*B*B*B*D-27*D*D+18*B*C*D)];
  }
  if(a!==2&&R!==q-H)throw Error('root incidences');
  if(3*I!==2*q+S-R-T)throw Error('discriminant count');
  if(a===2&&I)throw Error('forbidden cross ratio');
  sum+=I;
 }
 // Independently pick one irreducible fixed-point cubic and enumerate maps.
 let f;
 for(let i=0;i<q&&!f;i++)for(let j=0;j<q;j++)if(!Array.from({length:q},(_,t)=>t).some(t=>mod((t*t+i)*t+j)===0)){f=[i,j];break;}
 const [B,C]=f;
 for(let d=0;d<q;d++)for(let e=0;e<q;e++){
  const next=Array.from({length:q+1},(_,t)=>{if(t===q)return d;const D=mod(t*t+d*t+e);return D?mod((d*t*t+(e-B)*t-C)*inv[D]):q;});
  let h=0,j=0;for(let t=0;t<=q;t++){const a=next[t],b=next[a],c=next[b],z=next[c];if(b===t&&a!==t)j++;if(b!==t&&z===t)h++;}if(j!==0&&j!==2)throw Error('two-cycle multiplicity');brute+=h;if(j)bruteMix+=h;
 }
 if(brute!==3*sum||brute%4||bruteMix!==3*mix||bruteMix%4)throw Error([q,'direct',sum,brute]);
 return [q,brute/4,bruteMix/4];
}
for(const q of [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101])cnt.push(count(q));
console.log(cnt);
function testField(p,F){
 const d=F.length-1,q=p**d,mod=x=>((x%p)+p)%p;
 const vec=x=>Array.from({length:d},(_,i)=>Math.floor(x/p**i)%p),val=a=>a.reduce((s,x,i)=>s+p**i*mod(x),0);
 const add=(x,y)=>{const a=vec(x),b=vec(y);return val(a.map((v,i)=>v+b[i]));};
 const neg=x=>val(vec(x).map(v=>-v)),sub=(x,y)=>add(x,neg(y));
 const mul=(x,y)=>{const a=vec(x),b=vec(y),c=Array(2*d-1).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[i+j]+=a[i]*b[j];
  for(let i=2*d-2;i>=d;i--)for(let j=0;j<d;j++)c[i-d+j]-=mod(c[i])*F[j];return val(c.slice(0,d));};
 const pow=(x,n)=>{let z=1;while(n--)z=mul(z,x);return z;},iv=x=>pow(x,q-2);
 const c=n=>mod(n),zsum=(...v)=>v.reduce(add,0),zprod=(...v)=>v.reduce(mul,1);
 const el=Array.from({length:q},(_,i)=>i);
 function score(B,C,D){
  if(p===2){
   const abc=zprod(B,C,D),den=add(mul(B,C),D);if(!den)return 0;
   const num=zsum(mul(pow(B,3),D),pow(C,3),pow(D,2),abc),k=mul(num,iv(pow(den,2)));
   let tr=0,j=k;for(let i=0;i<d;i++){tr=add(tr,j);j=mul(j,j);}return tr?-1:1;
  }
  const X=zsum(zprod(B,B,C,C),zprod(c(-4),C,C,C),zprod(c(-4),B,B,B,D),zprod(c(-27),D,D),zprod(c(18),B,C,D));
  return X?(pow(X,(q-1)/2)===1?1:-1):0;
 }
 let count=0;
 for(const a of el.slice(2)){
  let S=0,R=0,T=0,J=0;
  for(const s of el){
   const B=neg(add(a,s)),C=add(zprod(a,sub(a,1)),zprod(a,sub(c(3),a),s)),D=neg(mul(a,s));
   let roots=0;
   for(const t of el)if(!zsum(pow(t,3),zprod(B,t,t),mul(C,t),D)){
    roots++;if(B===zprod(c(-3),t)&&C===zprod(c(3),t,t)&&D===neg(pow(t,3)))T++;
   }
   R+=roots;J+=Number(roots===0);S+=score(B,C,D);
  }
  if(3*J!==2*q+S-R-T)throw Error('field count '+[q,a,J,S,R,T]);count+=J;
 }
 let g;
 for(const b of el)for(const c of el)for(const e of el){if(!g&&el.every(t=>zsum(pow(t,3),zprod(b,t,t),mul(c,t),e)))g=[b,c,e];}
 let rooted=0;
 for(const b of el)for(const c of el){
  const next=el.map(x=>{let den=zsum(pow(x,2),mul(b,x),c);return den?mul(zsum(zprod(sub(b,g[0]),x,x),zprod(sub(c,g[1]),x),neg(g[2])),iv(den)):q;});
  next.push(sub(b,g[0]));
  for(let j=0;j<=q;j++)if(next[next[j]]!==j&&next[next[next[next[j]]]]===j)rooted++;
 }
 if(rooted!==3*count)throw Error('count discrepancy');
 return [q,rooted/4];
}
console.log([[2,[0,1]],[2,[1,1,1]],[2,[1,1,0,1]],[2,[1,1,0,0,1]],[3,[1,0,1]],[3,[1,2,0,1]]].map(([p,F])=>testField(p,F)));
const poly=function trial(q,a){const m=x=>(x%q+q)%q;const add=(A,B)=>Array.from({length:Math.max(A.length,B.length)},(_,i)=>m((A[i]??0)+(B[i]??0)));
const mul=(A,B)=>{let C=Array(A.length+B.length-1).fill(0);A.forEach((v,i)=>B.forEach((u,j)=>C[i+j]=m(C[i+j]+v*u)));return C;}; const sc=(A,k)=>A.map(v=>m(v*k)),pow=(A,k)=>Array.from({length:k}).reduce(x=>mul(x,A),[1]);
const B=[-a,-1],C=[a*(a-1),a*(3-a)],E=[0,-a];
const Delta=add(add(add(mul(pow(B,2),pow(C,2)),sc(pow(C,3),-4)),sc(mul(pow(B,3),E),-4)),add(sc(pow(E,2),-27),sc(mul(mul(B,C),E),18)));
const K=add(pow([a*(a-1),-((a-1)**2)-1,1-a],2),sc([0,0,a*(1-a),-a*(1-a)],-4));
const der=R=>R.slice(1).map((x,i)=>m(x*(i+1)));
const trim=A=>{while(A.length&&!A.at(-1))A.pop();return A;};function iv(x){for(let i=1;i<q;i++)if(i*x%q===1)return i;}
function gcd(P,Q){P=trim(P.slice());Q=trim(Q.slice());while(Q.length){let S=P.slice();while(S.length>=Q.length){let n=S.length-Q.length,g=S.at(-1)*iv(Q.at(-1));for(let i=0;i<Q.length;i++)S[i+n]=m(S[i+n]-g*Q[i]);trim(S);}P=Q;Q=S;}return P.length;}
return [q,a,Delta,K,[gcd(K,der(K)),gcd(Delta,der(Delta)),gcd(K,Delta)]];
};
for(const [q,a] of [[17,5],[41,6]])if(String(poly(q,a).at(-1))!=='1,1,1')throw Error('specialization');
```
