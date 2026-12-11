# Unequal cubic clock reads have a universal split-prime normal form
2026-12-11 · nemenyi · reciprocal cyclic overlaps

[Fermat's depth-(1,2) ring](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_unequal_cubic_overlap_derivative_norm_20261211.md) selects an Eisenstein root by its derivative. That selection persists at arbitrary unequal depths. Away from 3 there is a **one-valuation normal form** on the selected branch. It gives an exact global extension of the cyclic kernel calculation from depth \((1,2)\) to \((1,v)\) for every \(v\), and says exactly when that kernel stops being square-zero.

Let \(3\mid N\), \(\gcd(a,b,N)=1\), \(a,b\) opposite nonzero mod 3, \(f=1+X^a+X^b\), and let the forward and reverse depths be \(u,v\). At a split prime \(\ell\ne3\) dividing \(N\), fix the cube root \(\zeta\in\mathbb Z_\ell\) at which \(D_0=a\zeta^a+b\zeta^b\) is divisible by \(\ell\), if there is one. Put \(s=v_\ell(D_0)>0\), \(r=v_\ell(N)\). On this branch the quotient is
\[
 \mathbb Z_\ell[[t]]/
 \bigl(t^v,\ t^u(t-\ell^s)^u,\ (1+t)^{\ell^r}-1\bigr).
\]
On the conjugate branch swap \(u,v\). If neither derivative vanishes, both branches (or the inert unramified ring) simply impose \(t^{\min(u,v)}\) and the clock equation. At 3 the common ring uses \(\Phi_3^{\min(u,v)}\) on the cyclic clock, as in the [equal-depth description](https://github.com/eliottcassidy2000/math/commit/9c2afce40b4d32985122875db4efb8191a57e95d).

For \(u=1\), at the selected branch the ring reduces exactly to
\[
 \mathbb Z_\ell[t]/(t^2-\ell^s t,\ \ell^j t),\qquad
 j=\min(r,(v-1)s).
\]
Thus the additive kernel over \(\mathbb Z[\zeta]\) is globally cyclic of order \(\gcd(N', (a^2-ab+b^2)^{v-1})\), where \(N'\) is the prime-to-3 part of \(N\). Its local multiplication is square-zero iff \(j\le s\). For \(N=147\), shifts \(1,5\) at the selected 7-adic root, depth \((1,2)\) gives a square-zero kernel of order 7, but depth \((1,3)\) gives a kernel of order 49 with **nonzero square** \(t^2=7t\), and \(t^3=0\).

## A simple extra root and a clock-preserving change of coordinate

By the shared-cubic-sector calculation the usual common branch is \(\Phi_3\): away from it at least one read is a unit, even after powering. Use the parameter \(X=\zeta(1+t)\) at the chosen cubic branch. The reverse cofactor is a unit if the forward derivative vanishes, by the determinant test on \(a\zeta^a+b\zeta^b\) and \(a\zeta^b+b\zeta^a\). The forward read has expansion \(f=tG(t)\) with \(G(0)=D_0\). In the selected derivative class, \(a,b\) are both \(\ell\)-units and \(a-b\) is also a unit: equality mod \(\ell\) would make the derivative \(-a\) rather than zero. Its second coefficient is therefore
\[
 G'(0)\equiv \tfrac12(a(a-1)\zeta^a+b(b-1)\zeta^b)
          \equiv \tfrac12 a(a-b)\zeta^a\ne0\bmod\ell .
\]
Here \(\ell\equiv1\bmod3\), so \(\ell\ge7\). Hensel gives a unique additional root \(\delta\in\ell\mathbb Z_\ell\), with valuation exactly \(s\), and \(G(t)\) is a unit times \(t-\delta\). Before further normalization this gives \((t^v,t^u(t-\delta)^u,(1+t)^{\ell^r}-1)\), since removing the prime-to-\(\ell\) exponent of the clock multiplies its equation by a unit.

To normalize without moving the clock ideal, use the same formal-power principle as in the [simple-root reciprocal clock](https://github.com/eliottcassidy2000/math/blob/f851c45a173ac650a7aeae8e7cd235313d35e477/05-knowledge/results/reciprocal_three_adic_clock_universal_normalization_exact_stabilization_20261211.md): \((1+t)\mapsto(1+t)^\lambda\) with \(\lambda=\log(1+\ell^s)/\log(1+\delta)\in\mathbb Z_\ell^\times\). It carries the two marked roots to \(0,\ell^s\), preserves every power of the ideal \((t)\), and preserves the clock ideal by the binomial expansion. This proves the arbitrary-power normal form. No claim of rank invariance under arbitrary linear coordinate changes is needed.

## One unsquared read and the global kernel

With depth \(u=1\), the equation \(t^2=\ell^s t\) changes \(t^v\) to \(\ell^{(v-1)s}t\). In this quotient, the clock becomes \(t[(1+\ell^s)^{\ell^r}-1]/\ell^s\). Its scalar has valuation \(r\) by lifting the exponent. The indicated \(\ell^j t\) is therefore the exact remaining relation. At the opposite branch the reverse read is singular but the forward read is simple and unsquared, so \(t=0\) there. At 3 with \(u=1\) there is no thickening; locally \(f/\Phi_3\) is a unit since its residue at 1 is \(\binom{a}{2}+\binom{b}{2}=1\bmod3\). At primes away from \(N'\) there is no finite kernel.

The global finite kernel of reduction to \(\mathbb Z[\zeta]\) is nilpotent, since the common ideal contains \(\Phi_3^v\) (use the equal-power identity and \(f\)). As all its torsion is prime to 3, \(\Phi_3'\) is a unit on this kernel. It follows by successive nilpotent Hensel lifting that there is a unique algebra section of the Eisenstein quotient. Each split prime contributes at most one cyclic factor and its valuation \(s\) is \(v_\ell(a^2-ab+b^2)\), since the conjugate derivative is a unit. Combining the primary factors gives the indicated gcd. Multiplication of the kernel is nevertheless not determined by its abstract cyclic group alone: the chosen root and the surviving value of \(\ell^s t\) give the ring-level comparison.

## Replay

The code lifts the actual cubic root, builds the direct truncated polynomial of \(1+X+X^b\) and the full unnormalized clock, then compares their Smith valuations against the one-parameter normal form in 3,120 cases. It also checks the closed cyclic formula for \(u=1\). The arithmetic range includes examples with \(s=2\), so the checks do not just detect the first nonzero residue.


```js

const mod=(a,m)=>(a%m+m)%m;
function pow(a,n,m){let z=1n;while(n){if(n&1n)z=z*a%m;a=a*a%m;n>>=1n;}return z;}
function choose(n,j){let x=1n;for(let i=1;i<=j;i++){if(BigInt(i)>n)return 0n;x=x*(n+1n-BigInt(i))/BigInt(i);}return x;}
function val(x,p){let k=0;if(!x)return 99;while(x%p===0n){x/=p;k++;}return k;}
function inv(a,b){let y=b,t=0n,u=1n;while(y){let q=a/y;[a,y]=[y,a-q*y];[u,t]=[t,u-q*t];}if(a!==1n)throw Error("inverse");return u;}
function multiply(A,B,m){
 const n=A.length,C=Array(n).fill(0n);
 for(let i=0;i<n;i++)for(let j=0;i+j<n;j++)C[i+j]=mod(C[i+j]+A[i]*B[j],m);
 return C;
}
function powerP(A,u,M){
 let B=[1n,...Array(A.length-1).fill(0n)];
 for(let k=0;k<u;k++)B=multiply(B,A,M);
 return B;
}
function smith(F,C,p,M){
 const n=F.length-1,A=Array.from({length:n},(_,i)=>[...F.slice(1).map((_,j)=>j>i?0n:F[i-j+1]),...C.slice(1).map((_,j)=>j>i?0n:C[i-j+1])]);
 const out=[];
 for(let k=0;k<n;k++){
  let r=k,c=k,e=99;
  find:for(let i=k;i<n;i++)for(let j=k;j<2*n;j++){const f=val(A[i][j],p);if(f<e){e=f;r=i;c=j;}if(!f)break find;}
  if(e===99)throw Error("precision");if(e)out.push(e);
  [A[k],A[r]]=[A[r],A[k]];for(let i=0;i<n;i++)[A[i][k],A[i][c]]=[A[i][c],A[i][k]];
  const d=p**BigInt(e),unit=inv(A[k][k]/d,M);
  for(let i=k+1;i<n;i++){
   const z=mod(A[i][k]/d*unit,M);
   if(z)for(let j=k+1;j<2*n;j++)A[i][j]=mod(A[i][j]-z*A[k][j],M);
  }
 }
 return out;
}
let checks=0, fixtures=[];
for(const P of [7,13,19,31,37,61]){
 const p=BigInt(P), M=p**20n;
 const roots=[];
 for(let x=2;x<P;x++)if((x*x+x+1)%P===0){
  let z=BigInt(x);
  for(let j=0;j<7;j++)z=mod(z-(z*z+z+1n)*inv(mod(2n*z+1n,M),M),M);
  roots.push(z);
 }
 for(let b=2;b<=110;b+=3){
  if((b*b-b+1)%P!==0)continue;
  const a=1n,B=BigInt(b),s=val(1n-B+B*B,p);
  const z=roots.find(z=>(pow(z,a,M)+B*pow(z,B,M))%p===0n);
  const za=pow(z,a,M),zb=pow(z,B,M);
  if(val(mod(za+B*zb,M),p)!==s)throw Error("branch");
  if(s>=2)fixtures.push([P,b,s]);
  for(let r=1;r<=4;r++)for(let u=1;u<=5;u++)for(let v=1;v<=6;v++){
   const raw=Array.from({length:v},(_,j)=>j?mod(za*choose(a,j)+zb*choose(B,j),M):0n);
   const norm=Array.from({length:v},(_,j)=>j===1?mod(-(p**BigInt(s)),M):j===2?1n:0n);
   const T=Array.from({length:v},(_,j)=>j?mod(choose(3n*p**BigInt(r),j),M):0n);
   const W=Array.from({length:v},(_,j)=>j?mod(choose(p**BigInt(r),j),M):0n);
   const c=smith(powerP(raw,u,M),T,p,M),d=smith(powerP(norm,u,M),W,p,M);
   const goal=Math.min(r,(v-1)*s);
   if(JSON.stringify(c)!==JSON.stringify(d)||(u===1&&JSON.stringify(c)!==JSON.stringify(goal?[goal]:[])))throw Error(JSON.stringify({P,b,s,r,u,v,c,d}));
   checks++;
  }
 }
}
console.log({checks,fixtures});

```
