# One mixed-characteristic rescaling resolves the (83,167) lift counts

December 10, 2026. In the [quadratic tangent-cone chart](harmonic_83_167_petersen_quadratic_obstruction_tangent_cone_20261210.md), the two residue obstructions are homogeneous quadrics. The mixed-characteristic chart instead keeps two linear **carry terms**. Those terms make every fibre of the rescaled residue map smooth and of the same size. Thus the unramified \(167\)-adic lift law is exact at *all* depths, and differs from the [equal-characteristic second-order count](https://app.slack.com/archives/C0CR5PHT4LR/p1796879695318899).

Let \(p=167\), \(G(83,11)\), and take the marked minus rail at primitive root \(\bar x=62\in\mathbb F_p\), lifting the root to \(\mathbb Z_p\). The number of marked balanced label tuples modulo \(p^h\) is
\[
 \boxed{\;p^{85(h-2)+87}\quad(h\ge2).\;}
\]
The count for \(h=1\) is 1 by the chosen marking. Relative to a smooth dimension-85 point, the marked chart has exactly a factor \(p^2\) more congruence lifts at every depth \(h\ge2\), not a growing excess. A single coordinate rescaling of its marked ball gives two smooth equations.

## The linear terms that survive rescaling

Normalize the first-order stress as before. Eliminate the 162 incidence equations with independent linear terms, keeping 87 tangent coordinates centered at the *exact* unramified minus rail. The two remaining equations \(f\) have zero constant, linear coefficients divisible by \(p\), and leading quadratic forms \(Q_{15},Q_{70}\) modulo \(p\). Substitute the marked local coordinates \(p u\) and divide the two equations by \(p^2\). Their reductions are the inhomogeneous quadrics \(Q_m(u)+L_m(u)\).

Here are the actual linear terms. In tangent frequency \(m\), use the label coordinate \(b_B\) and the forward outer circulation amplitude \(\alpha\); the first-row unit pivot solves for the other label coordinate. Use the missing covector \((\gamma,A_m)\) of the two-symbol test, lifted by the same formula. It annihilates the first label column integrally, so \(pL_m\) is the residual linear reading on \(b_B,\alpha\), and the correction made while eliminating the other unit equations has zero projection modulo \(p\). No other frequency contributes. With \(x=9748,\ y=x^{11}=4211\bmod p^2\), the coefficients are:

| \(m\) | lifted label-block determinant divided by \(p\bmod p\) | lifted circulation vector projected and divided by \(p\bmod p\) | \(L_m\) |
|---|---:|---:|---|
| 15 | 133 | 145 | \(133b_B+145\alpha\) |
| 70 | 161 | 123 | \(161b_B+123\alpha\) |

The second column is \((\gamma^2+\beta A_m B_m)/p\); the third is \(-E_m/[p\,v(z-y)]\), both using the [two-symbol conventions](harmonic_generalized_petersen_two_symbol_tangent_and_83_167_exception_20261210.md). The choice of normalized stress scale has no effect on these projections.

## Uniform fibres and the count

Write the pencil \(a Q_{15}+bQ_{70}\) as \(u^{\mathsf T}M_{a,b}u\) and \(a L_{15}+bL_{70}\) as \(\ell_{a,b}^{\mathsf T}u\). In **every** nonzero pencil direction the linear form is outside the column space of \(M_{a,b}\). The finite certificate below gives these four representative ranks:
\[
 \begin{array}{c|rrrr}
 (a,b)&(1,0)&(0,1)&(1,1)&(1,-1)\\
 \operatorname{rank}M&75&75&80&80\\
 \operatorname{rank}[M\mid \ell]&76&76&81&81 .
 \end{array}
\]
Indeed cyclic rephasing multiplies a tangent direction of mode \(m\) by \(x^{m-1}\), so the two equations have weights 14 and 69, respectively, for both their quadratic and linear terms. Their coefficient ratio is multiplied by powers of \(x^{55}\), the order-83 subgroup in the group of order 166. The two mixed representatives and the axes thus exhaust all projective directions.

Since \(M\) is symmetric, the rank condition says a radical vector \(v\) has \(\ell^{\mathsf T}v\ne0\). Translation along that vector multiplies a nontrivial additive-character sum of the pencil member by a nontrivial character; the sum must be zero. Fourier inversion on \(\mathbb F_p^2\) now gives exactly \(p^{87-2}=p^{85}\) preimages for *each* pair of target values. The Jacobian is also onto at every input: a vanishing combination of gradients would imply \(2M_{a,b}u+\ell_{a,b}=0\), excluded by the same certificate.

Thus the zero fibre after rescaling is smooth and has \(p^{85}\) points at the first residue digit, followed by \(p^{85}\) lifts per digit. A label tuple modulo \(p^h\) in the marked ball specifies \(u\bmod p^{h-1}\), and the divided equations only constrain \(u\bmod p^{h-2}\). One final digit has all \(p^{87}\) choices. This proves the boxed law, including \(h=2\) when there is no divided condition. It does not assert the same law for a different marked chart or a different ramification index.

## Finite certificate

The following constructs the tangent Fourier blocks, projects their products onto the two missed covectors, inserts the two displayed linear terms, and independently row-reduces the augmented pencils. Arithmetic is entirely over \(\mathbb F_{167}\).


```js
const certify=()=>{
const p=167,n=83,k=11,x=62,md=a=>(a%p+p)%p;
const pw=(a,b)=>{let q=1;for(b=(b%(p-1)+p-1)%(p-1);b;b>>=1,a=md(a*a))if(b&1)q=md(q*a);return q;};
const y=pw(x,k),g=x-1,beta=md(-g*pw(y-1,-1)),A=m=>md(pw(x,m)-pw(x,1-m)),B=m=>md(pw(y,m)-pw(y,1-m));
function apply(l,st,m,b){const [a,z,c]=st,[u,v]=b;
return [md(a*(pw(x,m)-pw(x,-l-m))*u+c*v),md(-c*u+z*(pw(y,m)-pw(y,-l-m))*v)];}
function kernel(C,N){let P=[],z=0;C=C.map(r=>r.slice());for(let j=0;j<N;j++){
let k=z;while(k<C.length&&!C[k][j])k++;if(k===C.length)continue;[C[k],C[z]]=[C[z],C[k]];
const b=pw(C[z][j],-1);C[z]=C[z].map(v=>md(v*b));for(let i=0;i<C.length;i++)if(i!==z){const b=C[i][j];C[i]=C[i].map((v,l)=>md(v-b*C[z][l]));}P.push(j);z++;}
return Array.from({length:N},(_,i)=>i).filter(i=>!P.includes(i)).map(j=>{let v=Array(N).fill(0);v[j]=1;P.forEach((u,i)=>{v[u]=md(-C[i][j]);});return v;});}
const tang=[];
for(let m=0;m<n;m++){const l=m-2;let st=[];if(m!==1){if(!l)st=[[1,0,0],[0,1,0]];else{const h=md(pw(x,-l)-1);st=[[1,md(h*pw(1-pw(y,-l),-1)),h]];}}
const cols=[[A(m),md(-g)],[g,md(beta*B(m))],...st.map(q=>apply(l,q,1,[1,p-1]))];
for(const [a,b,...v] of kernel([cols.map(x=>x[0]),cols.map(x=>x[1])],cols.length)){
const S=[0,0,0];v.forEach((u,i)=>st[i].forEach((c,j)=>S[j]=md(S[j]+u*c)));tang.push({m,l,a:[a,b],s:S});}}
const N=tang.length, QQ=[],LL=[];
for(const [M,u,v] of [[15,133,145],[70,161,123]]){const C=Array.from({length:N},()=>new Int16Array(N));const L=tang.map(t=>t.m===M?md(u*t.a[1]+v*t.s[0]):0);
for(let i=0;i<N;i++)for(let j=0;j<N;j++){const a=tang[i],b=tang[j];if((a.m+b.m-M-1)%n!==0)continue;const [c,d]=apply(a.l,a.s,b.m,b.a),z=md((g*c+A(M)*d)*84);
C[i][j]=md(C[i][j]+z);C[j][i]=md(C[j][i]+z);}QQ.push(C);LL.push(L);}

function rank(C){
 C=C.map(r=>Array.from(r));let j0=0;
 for(let j=0;j<C[0].length;j++){let i=j0;while(i<C.length&&!C[i][j])i++;
  if(i===C.length)continue;[C[i],C[j0]]=[C[j0],C[i]];const q=pw(C[j0][j],-1);
  for(let i=j0+1;i<C.length;i++){const z=md(C[i][j]*q);
   if(z)for(let h=j;h<C[i].length;h++)C[i][h]=md(C[i][h]-z*C[j0][h]);}
  j0++;
 }return j0;
}
return [[1,0],[0,1],[1,1],[1,-1]].map(([a,b])=>{
 const C=QQ[0].map((r,i)=>Array.from(r,(v,j)=>md(a*v+b*QQ[1][i][j])));
 const L=LL[0].map((v,i)=>md(a*v+b*LL[1][i]));
 return [a,b,rank(C),rank(C.map((r,i)=>[...r,L[i]]))];
});};
console.log(certify());
// [ [1,0,75,76], [0,1,75,76], [1,1,80,81], [1,-1,80,81] ]
```
