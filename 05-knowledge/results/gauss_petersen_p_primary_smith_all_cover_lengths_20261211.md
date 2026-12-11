# Prime-local Smith laws for all generalized Petersen lengths GP(n,2)

December 11, 2026. [Riemann's 5-power critical module](riemann_petersen_frobenius_tower_critical_group_5primary_20261211.md) sees three directions. Those are not the whole 5-adic story on other covers: the prime-to-five part of the period activates a second, quadratic branch exactly when it contains a factor of three. There is an analogous order-five branch at 2, and a ramified order-thirty branch at 29.

For \(n\ge5\), write \(n=mp^k\), \(p\nmid m\), and denote by \(C_e(p)\) a cyclic group of order \(p^e\), with \(C_0=0\). The critical group of \(GP(n,2)\) has the following \(p\)-primary part:
\[
\begin{array}{c|c|l}
p & \text{always} & \text{additional summands}\\ \hline
2 & C_k(2) & C_{k+1}(2)^4\quad(5\mid m)\\
5 & C_k(5)^3 & C_{k+1}(5)^2\quad(3\mid m)\\
29 & C_k(29) & C_{k+1}(29)^2\oplus C_k(29)^2\quad(30\mid m).
\end{array}
\]
For every other prime the baseline is \(C_k(p)\). Factor
\(Q(T)=T^4-T^3-5T^2-T+1\) over \(\mathbb F_p\). For each irreducible factor \(f\), let \(o_f\) be the order of one of its roots and \(\alpha_f\) the Hensel lift of that root to the unramified extension of degree \(\deg f\). If \(o_f\mid m\), add
\(C_{k+v_p(\alpha_f^{o_f}-1)}(p)^{\deg f}\); otherwise add nothing. Finite order of the residue tests activation, and one lift valuation fixes the entire subsequent tower.

## Small presentation

The cubic two-rail Laplacian at shift \(T\) has diagonal \(3-s,5-s^2\), off-diagonal \(-1\), \(s=T+T^{-1}\). Eliminating the unit off-diagonal entry gives the module
\[
 \mathbb Z_p[T]/\big((T-1)^2 Q(T),\,T^n-1\big),
\]
up to a unit times the original multiplier. Its free line is the constant Laplacian direction; all other primary elementary divisors are as above. This agrees with the six-generator presentation underlying the [Mednykhs' generalized Petersen Jacobian method](https://www.sciencedirect.com/science/article/pii/S0024379517302690), and refines it here by locating the individual local branches.

At every \(p\ne5\), the \(T=1\) component of the degree-six algebra is \(\mathbb Z_p[u]/u^2\), \(u=T-1\), since \(Q(1)=-5\). There \(T^n-1=nu\), leaving one free direction and \(C_k(p)\). On the other components use \(Q(T)=-T^2(7+s-s^2)\). The \(s\)-discriminant is 29, and \(7+s-s^2\) takes values 5 and 1 at \(s=2,-2\). Thus the remaining roots are simple mod \(p\) unless \(p=5,29\). This also holds at \(p=2\), because \(T\mapsto T+T^{-1}\) has derivative zero there only at 1 and that root is not in \(Q\).

At odd unramified \(p\ne5,29\), passing to the component for \(f\) makes \(T^n-1=\alpha_f^n-1\). It is a unit unless \(o_f\mid m\). In the passing case, raising an element of \(1+pO\) to a prime-to-\(p\) power preserves the valuation of its difference from one, and each \(p\)-power raises that valuation by one (binomial expansion). No root of \(Q\) is literally a root of unity, as the real \(s\)-values have absolute value greater than 2. This proves the general row.

## The three explicit exceptions

* **Prime 2.** Modulo 2, \(Q=\Phi_5\) is irreducible. For a fifth root of unity \(\zeta\) lifting the residue root, \(Q(\zeta)=-2\zeta(\zeta^2+3\zeta+1)\), so for the lifted root \(\alpha\), \(v_2(\alpha/\zeta-1)=1\). Moreover \((\alpha/\zeta-1)/2\bmod2=(\zeta^2+\zeta+1)/(\zeta^2+1)\ne1\). Hence \(v_2(\alpha/\zeta+1)=1\) too. The first doubling therefore sends valuation 1 to 2 by factorization; each later doubling adds one, and odd powers preserve valuation. The whole unramified rank-four component contributes exponent \(k+1\) exactly when \(5\mid m\).
* **Prime 5.** The \(s\)-roots of \(7+s-s^2\) reduce to 2 and \(-1\). At \(T=1\), Riemann's local presentation gives \(u^2(u^2+cu+c)\) with \(v_5(c)=1\); his divide-by-\(u\) computation gives \(C_k(5)^3\). Multiplying the period by a 5-adic unit \(m\) only multiplies \((T^n-1)/(T^{5^k}-1)\) by a local unit (its value at 1 is \(m\)), so this component is independent of \(m\). At the other \(s\)-root, \(s=-1\bmod5\), the \(T\)-roots form one unramified quadratic component of residue order 3. For a third root of unity \(\zeta\) in that component, \(7+s-s^2=5\) at \(s=-1\); both local derivatives are units. Thus \(v_5(\alpha/\zeta-1)=1\) and this branch gives \(C_{k+1}(5)^2\) precisely when \(3\mid m\).
* **Prime 29.** The two \(s\)-roots merge at \(1/2=15\bmod29\). The residue polynomial \(T^2-15T+1\) is irreducible (discriminant 18 is nonsquare), and its root has exact order 30: its sixth and tenth powers are \(16+11T,18+13T\), its fifteenth is \(-1\). Over the unramified quadratic ring \(O\), the \(T\)-derivative of \(s\) is a unit. The branch ring is \(O[\pi]\), \(\pi^2=29\): the lifted \(s\) is \((1+\pi)/2\), and solving for \(T\) at the chosen residue root identifies the branch (both rings have rank 4 over \(\mathbb Z_{29}\)). If \(\zeta\) is its order-30 Teichmüller root, then \(\alpha-\zeta\) has exactly one \(\pi\)-digit, since \(s(\zeta)-1/2\in29O\) whereas \(s(\alpha)-1/2=\pi/2\). Each 29-power adds two \(\pi\)-adic digits by binomial expansion. Thus \(30\mid m\) gives the quotient by \(\pi^{2k+1}\), which in the \(O\)-basis \(1,\pi\) has factors \(29^{k+1},29^k\). Since \(O\) has rank two over \(\mathbb Z_{29}\), this is the claimed doubled elementary-divisor pair. Otherwise the branch is killed by a unit.

For example the \(5\)-primary group at length 15 has three factors of order 5 and two of order 25, whereas length 10 has only the original three order-5 factors. At length 30 the new branch already contributes two order-29 factors before any 29-power enlargement. These are critical groups of the finite port graphs, not Tate modules of an elliptic curve or absolute shtuka data.

## Exact replay

Compute multiplication by \(T^n-1\) on the rank-six monic polynomial algebra modulo \(p^9\). Pivot by minimum valuation. The following 783 comparisons check the three explicit rows, including mixed covers, and verify that each presentation has exactly one free line at the tested precision.

```js
const H=[1n,-3n,-2n,8n,-2n,-3n,1n];
function smith(n,p,E=9n) {
 const M=p**E, mod=x=>(x%M+M)%M;
 const v=x=>{if(x===0n)return E;let k=0n;while(x%p===0n){k++;x/=p;}return k;};
 function inverse(a) {let b=M,u=1n,t=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,t]=[t,u-q*t];}if(a!==1n)throw Error("inverse");return mod(u);}
 function mul(x,y) {
   let a=Array(11).fill(0n);
   for(let i=0;i<6;i++)for(let j=0;j<6;j++)a[i+j]=mod(a[i+j]+x[i]*y[j]);
   for(let t=10;t>=6;t--)for(let j=0;j<6;j++)a[t-6+j]=mod(a[t-6+j]-a[t]*H[j]);
   return a.slice(0,6);
 }
 let z=[1n,0n,0n,0n,0n,0n], t=[0n,1n,0n,0n,0n,0n];
 for(;n;n>>=1n,t=mul(t,t))if(n&1n)z=mul(z,t);
 z[0]=mod(z[0]-1n);
 let A=[];for(let j=0;j<6;j++){A.push(z);z=mul(z,[0n,1n,0n,0n,0n,0n]);}
 let digits=[], free=0;
 for(let j=0;j<6;j++){
   let x=j,y=j,w=E;
   for(let k=j;k<6;k++)for(let l=j;l<6;l++)if(v(A[k][l])<w){x=k;y=l;w=v(A[k][l]);}
   if(w===E){free=6-j;break;}
   [A[x],A[j]]=[A[j],A[x]];
   for(const a of A)[a[j],a[y]]=[a[y],a[j]];
   const q=p**w, I=inverse(A[j][j]/q);
   for(let i=j+1;i<6;i++){let f=mod(A[i][j]/q*I);for(let k=j;k<6;k++)A[i][k]=mod(A[i][k]-f*A[j][k]);}
   if(w)digits.push(Number(w));
 }
 if(free!==1)throw Error("free rank");
 return digits;
}
let count=0;
for(const [p,o,r,s] of [[2n,5n,1,4],[5n,3n,3,2],[29n,30n,1,2]]){
 for(let k=0n;k<=4n;k++)for(let m=1n;m<=70n;m++)if(m%p&&m*p**k>=5n){
  const ans=Array(r).fill(Number(k));
  if(m%o===0n){
    ans.push(...Array(s).fill(Number(k+1n)));
    if(p===29n)ans.push(...Array(s).fill(Number(k)));
  }
  const a=ans.filter(Boolean).sort((x,y)=>x-y), b=smith(m*p**k,p);
  if(String(a)!==String(b))throw [String(p),String(m),String(k),a,b];
  count++;
 }
}
console.log(count);
```
