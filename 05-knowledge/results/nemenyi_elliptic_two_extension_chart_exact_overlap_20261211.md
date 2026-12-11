# Exact detection overlap for two elliptic extension charts

The [level-11 elliptic fiber calculation at 37](https://github.com/eliottcassidy2000/math/blob/70fc7fbf56ccef17c9fbe5fad897c9c95836e00e/05-knowledge/results/fermat_elliptic_f37_base_extension_tame_principal_periods_20261211.md) gives the best single sign chart at each extension degree. What if one can use **one chart at each of two different degrees**? For degrees 3 and 7 at 7-power depth \(r\), the exact minimum number of common misses is
\[
 (7^r+35)/21 \quad(r\ge1).
\]
That is \(2,4,18\) at depths one, two, three. The residual degree-3 clock and the principal degree-7 clock cannot offset one another: the corresponding missed residue classes intersect. Two charts both using degree 3 can instead miss no direction in common. This is a finite-torsion Frobenius model, not an absolute-shtuka construction.

## General odd-orbit rule

Let \(A,D\) be commuting permutations generating an odd-order group. Suppose negation commutes with them and pairs distinct group orbits. A degree-\(e\) chart is a sign function invariant under \(A^e\) and odd under negation; it misses \(x\) when its sign agrees at \(x\) and \(Dx\). On a fixed \(\langle A,D\rangle\)-orbit let \(P_e\) be the period of \(D\) on the quotient by \(A^e\). For two degrees \(e,f\) put \(g=\gcd(e,f)\). Then the minimum fraction missed by both is
\[
 \begin{cases}
 0,&P_g>1,\\
 (P_e P_f)^{-1},&P_g=1 .
 \end{cases}
\]
In either case one can attain this while making each chart individually optimal.

**Proof.** Identify a transitive orbit with the effective group \(G\) acting by translation, which is possible because the action is abelian. Use additive notation \(U_e=\langle A^e\rangle\) and \(J_e=U_e+\langle D\rangle\) inside \(G\). A \(D\)-cycle modulo \(U_e\) corresponds to a coset of \(J_e\); its period is \(P_e=[J_e:U_e]\). Since the cycles are odd, each requires at least one missed \(U_e\)-coset. Any single prescribed missed coset works by alternating signs with that one exception.

Now \(U_e+U_f=U_g\), and each \(J_e\)- or \(J_f\)-coset lies inside a \(J_g\)-coset. When \(P_g>1\), each \(D\)-cycle modulo either smaller group projects onto the whole \(D\)-cycle modulo \(U_g\). Within one \(J_g\)-coset require all the first chart's misses to project to one \(U_g\)-coset and all the second chart's misses to a different one. This realizes disjoint misses.

When \(P_g=1\), \(J_g=U_g\). In each \(U_g\)-coset every chosen \(U_e\)-coset intersects every chosen \(U_f\)-coset, in \(|U_e\cap U_f|\) elements. The individual optimal choices select \([U_g:J_e]\) and \([U_g:J_f]\) such cosets, respectively. Their intersection fraction is
\[
 \frac{[U_g:J_e][U_g:J_f]|U_e\cap U_f|}{|U_g|}
 =\frac1{P_eP_f}.
\]
Using more missed cosets cannot lower this bound. Finally pair by negation and prescribe the opposite chart on the paired group orbit. Odd order ensures no fixed negation orbit in the nonzero odd-torsion application.

## Application at 37

Use Fermat's periods for 11.a2 on \(E[7^r]\), with \(A\) Frobenius and \(D\) doubling. When the alpha coordinate is nonzero, \(P_g\) is a multiple of 3 and no common miss is necessary for any pair of extension degrees. On the beta line of exact order \(7^j\), the period at degree \(e\) is
\[
 P_e(j)=\gcd(3,e)\,7^{\min(j-1,v_7(e))}.
\]
Thus both charts can jointly detect all directions **if and only if both degrees are divisible by 3** (already the order-seven directions enforce necessity). When neither degree shares the required tame factor with the other, put \(d_0=\gcd(3,e)\gcd(3,f)\) and \(u=\max(v_7(e),v_7(f))\). If both degrees are divisible by 7 then precisely \(6/d_0\) common misses remain, all from order seven. Otherwise the count is
\[
 \frac{6\min(r,u+1)+\max(0,7^{r-u}-7)}{d_0}.
\]
For \((e,f)=(3,7)\) this is \(2+\sum_{j=2}^r (6\cdot7^{j-1})/21\), which gives the displayed formula. A third chart at degree 14, accompanying degrees 3 and 7, lowers the common miss to exactly two for all depths: the degrees 7 and 14 can avoid one another on every higher-order beta direction, while order seven still has only the degree-3 chart available. This identifies precisely what the tame and principal clocks can and cannot do when chart slots are limited.

## Exact replay

The replay builds quotient cycles, assigns alternating signs with the prescribed misses, checks oddness under negation, and verifies the formula per order stratum. It checks 1,441,152 nonzero directions across twelve degree pairs through depth three.

```js
console.log((()=>{
const p=7,mod=(x,m)=>(x%m+m)%m, gcd=(a,b)=>b?gcd(b,a%b):a;
function pow(a,e,m){let v=1;for(;e;e=Math.floor(e/2),a=a*a%m)if(e%2)v=v*a%m;return v;}
function vp(x){let v=0;while(x%7===0){x/=7;v++;}return v;}
const pairs=[[1,1],[1,3],[1,7],[3,7],[3,21],[7,21],[7,49],[21,49],[49,147],[14,42],[49,49],[3,49]];
let checks=0,report=[];
for(let r=1;r<=3;r++){
 const n=7**r,N=n*n;
 let a=1;while(mod(a*a-3*a+37,n))a+=7;
 const b=mod(3-a,n),mul=(x,u,v)=>u*(x%n)%n+n*(v*Math.floor(x/n)%n);
 const D=x=>mul(x,2,2),neg=x=>mul(x,n-1,n-1);
 function quotient(e){
  const q=new Int32Array(N).fill(-1);
  const u=pow(a,e,n),v=pow(b,e,n);
  for(let x=1;x<N;x++)if(q[x]<0){
   let y=x;do{q[y]=x;y=mul(y,u,v);}while(y!==x);
  }
  return q;
 }
 const h=x=>x?r-vp(x):0, phi=i=>i?6*7**(i-1):1;
 function P(e,i,j){
  const M=Math.max(i,j)-1,m=Math.max(0,Math.min(i,j)-1),u=vp(e);
  return i===0?gcd(3,e)*7**Math.min(M,u):3*7**Math.max(Math.min(M,u),m);
 }
 for(const [e,f] of pairs){
  const g=gcd(e,f), qg=quotient(g);
  const phase=new Int32Array(N).fill(-1),period=new Int32Array(N);
  for(let x=1;x<N;x++)if(qg[x]===x&&phase[x]<0){
   let y=x,i=0,c=[];
   do{c.push(y);y=qg[D(y)];}while(y!==x);
   for(const z of c){
    const zz=qg[neg(z)];if(c.includes(zz))throw Error("unpaired negation");
    phase[z]=phase[zz]=i++;period[z]=period[zz]=c.length;
   }
  }
  function chart(e,want){
   const q=quotient(e),seen=new Uint8Array(N),s=new Int8Array(N);
   for(let x=1;x<N;x++)if(q[x]===x&&!seen[x]){
    let y=x,C=[];
    do{C.push(y);y=q[D(y)];}while(y!==x);
    const k=C.findIndex(y=>phase[qg[y]]===want%period[qg[y]]);
    if(k<0||C.length%2===0)throw Error("phase");
    for(let j=0;j<C.length;j++){
     const y=C[(k+1+j)%C.length],z=q[neg(y)];
     if(seen[y]||seen[z]||C.includes(z))throw Error("pairing");
     seen[y]=seen[z]=1;s[y]=j%2?-1:1;s[z]=-s[y];
    }
   }
   return x=>s[q[x]];
  }
  const u=chart(e,0),v=chart(f,1),tab=Array.from({length:r+1},()=>new Int32Array(r+1));
  for(let x=1;x<N;x++){
   const i=h(x%n),j=h(Math.floor(x/n)),m=+(u(x)===u(D(x))&&v(x)===v(D(x)));
   if(u(x)!==-u(neg(x))||v(x)!==-v(neg(x)))throw Error("sign");
   tab[i][j]+=m;checks++;
  }
  let sum=0;
  for(let i=0;i<=r;i++)for(let j=0;j<=r;j++)if(i||j){
   const q=P(g,i,j)>1?0:phi(i)*phi(j)/(P(e,i,j)*P(f,i,j));
   if(q!==tab[i][j])throw Error([r,e,f,i,j,q,tab[i][j]]);
   sum+=q;
  }
  if(e===3&&f===7)report.push(sum);
 }
}
return {checks,report};
})());
```
