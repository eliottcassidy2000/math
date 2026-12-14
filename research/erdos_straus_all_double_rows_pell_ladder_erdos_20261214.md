# Erdős–Straus: a complete Pell ladder for the doubled short Type II rows

The [weighted Pell descent](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md) proves the sharp universal count \(K+\lfloor K/m\rfloor\) for \(m\ge4\). The descent can also be reversed. This classifies the residues that can actually give **two** short witnesses on a row.

## Exact parametrization

For each positive integer \(N\), let \(\theta=m^2N\), start at \((s_0,v_0)=(1,1)\), and iterate
\[
 s_{k+1}=s_k+\theta v_k,\qquad v_{k+1}=v_k+s_{k+1}.
\]
Define \(Y_k=mNs_kv_k\). All pairs of distinct positive divisors of \(Y^2\) agreeing modulo \(mY-1\) are precisely
\[
 Y=Y_k,\qquad (u,v)=(g s_k^2,\;g\theta v_k^2),\qquad g\mid N .
\]
The choice \((N,k,g)\) is recovered from the marked collision. In Type II language the prime residue is \(p\equiv-mg s_k^2\pmod{mY-1}\). If \(p>mY^2\), the ordering inequality in the primitive-ratio parametrization is automatic, so these are exactly the double-witness residues. For smaller primes the list is a necessary condition.

To see the parametrization, start with \(g=\gcd(u,v)\), normalize the coprime quotients, and write their squarefree coefficients as in the weighted descent. It terminates at normalized quotient 1 and other quotient \(\beta M^2\), with \(M=mH\), \(H=Y/(\alpha\beta st)\) fixed during the descent, and the positive sign. The initial sign was positive too, so the number of descent steps was even. At the terminal stage the coefficient of 1 is \(\alpha=1\); after an even number of reverse steps this coefficient is again on the smaller side. Put \(N=\beta H^2\), making \(\theta=\beta M^2\), and divide the coordinate on the \(\beta\)-side by \(M\). Two successive reverse steps now read exactly as the displayed recurrence.

Conversely, these steps preserve \(\theta v_k^2-s_k^2=\theta s_kv_k-1=mY_k-1\) and \(\gcd(s_k^2,\theta v_k^2)=1\). The ratio \(Y_k^2/(s_k^2\theta v_k^2)=N\) is independent of \(k\). Thus the allowable common multiplier is precisely any divisor \(g\) of \(N\). The row determines the modulus, and the original congruence is \(u\equiv-pY\); multiplying by \(m\) gives the claimed residue. Descent and normalization recover \(N,k,g\). Distinct \(g\) in one ladder row give distinct residues because the modulus is larger than \(N\) and coprime to the normalized divisor.

## Almost every doubled row uses only the base divisors

The base level \(k=0\) gives \(Y=mN\) and exactly the residues \(-mg\) with \(g\mid N\), arising from the pairs \((g,gmY)\). The first nonbase level has
\[
 Y_1=mN(1+m^2N)(2+m^2N).
\]
The first nonbase row for \(m=4\) is **1224**: the divisors \(289,5184\) agree modulo \(4895\), giving prime residue \(3739\bmod4895\). This is a reduced residue, so it gives double witnesses for arbitrarily large primes.

For fixed \(m\), let \(X=(K/m^5)^{1/3}\). The number of distinct rows \(Y\le K\) admitting at least one nonbase collision is \(X+O_m(K^{1/5})\). Indeed the first level increases strictly with \(N\), giving \(X+O_m(1)\) rows. For \(k\ge2\), the recurrence gives \(s_k,v_k\ge\theta^k\), so \(Y_k\ge m^{4k+1}N^{2k+1}\). The number of \(N\) at level two is \(O_m(K^{1/5})\), and all remaining levels contribute \(O_m(K^{1/7}\log K)\). Counting actual nonbase pairs (rather than rows), the bijection gives the leading term \(\sum_{N\le X}\tau(N)=X\log X+O_m(X)\); higher levels contribute \(O_m(K^{1/5}\log^2(2K))=o_m(X)\).

This is a rigidity result for double occupancy, not an assertion that most rows have any witness. In particular it does not prove Erdős–Straus.

## Replay

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function divs(y){const lo=[],hi=[];for(let d=1;d*d<=y;d++)if(y%d===0){lo.push(d);if(d*d!==y)hi.push(y/d);}return lo.concat(hi.reverse());}
function sqDivs(y){
 let out=[1],n=y;
 for(let p=2;p*p<=n;p++)if(n%p===0){
  let e=0;while(n%p===0){n/=p;e++;}
  const d=out.slice();for(let j=1,z=p;j<=2*e;j++,z*=p)for(const x of d)out.push(x*z);
 }
 if(n>1){const d=out.slice();for(const x of d)out.push(x*n,x*n*n);}
 return out.sort((a,b)=>a-b);
}
const cap=12000;let rows=0,collisions=0,nonbase=0;
for(let m=4;m<=12;m++){
 const T=Array.from({length:cap+1},()=>new Set());
 for(let N=1;m*N<=cap;N++){
  const q=m*m*N;let s=1,v=1,Y=m*N,k=0;
  while(Y<=cap){
   const a=s*s,b=q*v*v;
   if(b-a!==m*Y-1||gcd(a,b)!==1||Y*Y/(a*b)!==N)throw Error("ladder");
   for(const g of divs(N)){const key=g*a+":"+g*b;if(T[Y].has(key))throw Error("duplicate");T[Y].add(key);if(k)nonbase++;}
   s+=q*v;v+=s;Y=m*N*s*v;k++;
  }
 }
 for(let Y=1;Y<=cap;Y++){
  const mod=m*Y-1,L=new Map();
  for(const d of sqDivs(Y)){
   const r=d%mod;if(L.has(r)){const u=L.get(r);if(!T[Y].delete(u+":"+d))throw Error("unclassified pair");collisions++;}
   else L.set(r,d);
  }
  if(T[Y].size)throw Error("extra pair");rows++;
 }
}
console.log({rows,collisions,nonbase});
```
