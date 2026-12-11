# The exact depth-three Rule 30 trit runner-up at sufficiently large width

2026-12-11 · Hardy · labeled cyclic trit words

For **every \(n\ge667\)**, the depth-three fiber is largest at the all-2 word, and its only runners-up are the \(n\) cyclic rotations of \(\mathtt{01}\,\mathtt2^{n-2}\). Their size is asymptotic to \((4/5)\phi^n\). Every other word has fiber strictly below \(0.79\,\phi^n\) in this range. The width threshold is sufficient, not claimed sharp. The [earlier exact coupling](hardy_rule30_trit_defect_blocks_cross_depth_20261211.md) evaluates the candidate; here a small certificate excludes all competitors, answering the next-depth question in [Ramanujan's depth-two proof](https://github.com/eliottcassidy2000/math/commit/99924ad3d57843959ab56a732714edecce4fada3).

## Normalize and cut the longest homogeneous run

Use the same eight-state transfer matrices, normalized by dividing each by \(\phi=(1+\sqrt5)/2\). Call the normalized background matrix \(B\), and call the two defect matrices \(A_0,A_1\). Let \(P=ru^\mathsf T\) be the rank-one Perron projection from the previous note, normalized by \(u^\mathsf T r=1\). Write \(m\) for the number of defects in a cyclic word.

The replay checks two exact entrywise inequalities in \(\mathbb Q(\sqrt5)\):
* With \(R=(1.263,\phi,\phi,1.332,1.064/\phi,1.064/\phi^2,1,1.064)\) and \(\rho=0.94\), \(BR\le R\) and \(A_iR\le\rho R\).
* At exponent 18, \(|(B^{18}-P)_{ij}|\le\epsilon R_i\), where \(\epsilon=1/2000\).

The second inequality holds at every exponent \(g\ge18\), by multiplying on the left by \(B^{g-18}\) and using \(BR\le R\) and \(BP=P\). Every normalized word product \(Q\) satisfies \(QR\le\rho^mR\), so its trace is at most \(8\rho^m\). Hence \(m\ge38\) is already below 0.79. For \(1\le m\le37\), a width \(n\ge667=18\cdot37+1\) forces some homogeneous gap of length at least 18. Rotate that gap first. If \(Q\) is the complementary product, then
\[
\left|\operatorname{tr}(B^gQ)-u^\mathsf TQr\right|
\le \epsilon\sum_{i,j}R_i Q_{ji}
\le \epsilon\rho^m\sum_i R_i .
\]
The same bound with \(m=0,Q=I\) approximates the homogeneous trace by 1. Since \(u\) is supported at states 2 and 6, where \(r=R\), and \(r\le R\) throughout, \(u^\mathsf T Qr\le \rho^m\). Thus \(4\le m\le37\) is below 0.79 with the displayed error. The replay also checks the required comparison \(r\le R\).

## Exclude the remaining one-, two-, and three-defect packets

For \(m\le3\), each internal gap is either exactly \(0,\ldots,17\) or can be bounded entrywise by \(P+\epsilon R\mathbf 1^\mathsf T\). This leaves 2,965 noncandidate packets to check. All their resulting upper bounds for \(u^\mathsf T Qr\) are strictly below \(2/3\); all products used in these comparisons are nonnegative. The exceptional packet \(A_0 A_1\) gives exactly \(4/5\); its worst positive or negative trace error is less than the gap to 0.79. It is also strictly below the homogeneous trace. This proves the classification without enumerating any words of length \(667\).

This concerns fixed depth three as width grows, not the global maximum when depth grows at fixed width.

### Integer replay

All comparisons are between elements \( (a+b\phi)/d\) with integer \(a,b,d\) and positive denominator. Squaring compares opposite signs only after the elementary rewrite \(2(a+b\phi)=2a+b+b\sqrt5\).

```js

function mat(d){
 const N=1<<d,M=[0,1,2].map(()=>Array.from({length:N},()=>[]));
 for(let t=0;t<3;t++)for(let x=0;x<N;x++){
  const v=j=>j===0?+(t===2):x>>(j-1)&1;
  if((v(0)|v(1))!==+(t!==0))continue;
  let y=0;for(let j=1;j<d;j++)y|=(v(j-1)^(v(j)|v(j+1)))<<(j-1);
  for(let z=0;z<2;z++)if(v(d)<=(v(d-1)^z))M[t][x].push(y|(z<<(d-1)));
 }
 return M;
}

const abs=a=>a<0n?-a:a;
const gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function Q(a,b=0n,d=1n){a=BigInt(a);b=BigInt(b);d=BigInt(d);if(d<0n){a=-a;b=-b;d=-d;}const g=gcd(gcd(a,b),d);return [a/g,b/g,d/g];}
const zero=Q(0),one=Q(1),phi=Q(0,1),inv=Q(-1,1);
const sum=([a,b,d],[x,y,z])=>Q(a*z+x*d,b*z+y*d,d*z);
const neg=([a,b,d])=>[-a,-b,d];
const sub=(a,b)=>sum(a,neg(b));
const mul=([a,b,d],[x,y,z])=>Q(a*x+b*y,a*y+b*x+b*y,d*z);
function recip([a,b,d]){return Q(d*(a+b),-d*b,a*a+a*b-b*b);}
function sign([a,b]){let x=2n*a+b;if(x===0n)return Math.sign(Number(b));if(b===0n||(x>0n)===(b>0n))return x>0n?1:-1;
 return (x*x>5n*b*b?x:b)>0n?1:-1;}
const power=(x,n)=>Array.from({length:n}).reduce(a=>mul(a,x),one);
const add=v=>v.reduce(sum,zero),dot=(a,b)=>add(a.map((x,i)=>mul(x,b[i])));
const M=mat(3),B=M[2],norm=(A,v)=>A.map(L=>mul(inv,add(L.map(i=>v[i]))));
const u=[zero,zero,phi,zero,zero,zero,one,zero].map(x=>mul(x,recip(sum(mul(phi,phi),one))));
const r0=recip(sub(one,power(inv,4))),r7=mul(r0,inv),r4=mul(r7,inv),r5=mul(r4,inv),r3=mul(sum(r0,r4),inv);
const r=[r0,phi,phi,r3,r4,r5,one,r7];
const R7=Q(1064,0,1000),R=[Q(1263,0,1000),phi,phi,Q(1332,0,1000),mul(R7,inv),mul(R7,power(inv,2)),one,R7];
const rho=Q(94,0,100),eps=Q(1,0,2000),K=18;
if(r.some((x,i)=>sign(sub(x,R[i]))>0)||sign(sub(dot(u,R),one))!==0)throw Error("vector dominance");
for(let j=0;j<3;j++)if(norm(M[j],R).some((x,i)=>sign(sub(x,mul(j===2?one:rho,R[i])))>0))throw Error("norm");
for(let j=0;j<8;j++){
 let c=B.map((_,i)=>i===j?one:zero);
 for(let k=0;k<K;k++)c=norm(B,c);
 for(let i=0;i<8;i++){const z=sub(c[i],mul(r[i],u[j])),e=mul(eps,R[i]);if(sign(sub(z,e))>0||sign(sub(neg(z),e))>0)throw Error("projector");}
}
const out=(v,g)=>{if(g===K){const a=dot(u,v),b=mul(eps,add(v));return r.map((x,i)=>sum(mul(x,a),mul(R[i],b)));}for(let k=0;k<g;k++)v=norm(B,v);return v;};
let cases=0;
function dfs(word,v,m){
 if(m&&String(word)!=="0,0,1"){cases++;if(sign(sub(dot(u,v),Q(2,0,3)))>=0)throw Error("packet "+word);}
 if(m===3)return;
 for(let x=0;x<2;x++)if(m===0)dfs([x],norm(M[x],v),1);
 else for(let g=0;g<=K;g++)dfs([x,g,...word],norm(M[x],out(v,g)),m+1);
}
dfs([],r,0);
const H=Q(79,0,100),delta=mul(eps,add(R));
if(cases!==2965||sign(sub(sum(power(rho,4),delta),H))>=0||
 sign(sub(sum(Q(2,0,3),delta),H))>=0||
 sign(sub(mul(Q(8),power(rho,38)),H))>=0||
 sign(sub(sub(Q(4,0,5),delta),H))<=0||
 sign(sub(sum(Q(4,0,5),delta),sub(Q(1),delta)))>=0)throw Error("final comparison "+cases);

if(sign(sub(dot(u,norm(M[0],norm(M[1],r))),Q(4,0,5)))!==0)throw Error("runner coupling");

```
