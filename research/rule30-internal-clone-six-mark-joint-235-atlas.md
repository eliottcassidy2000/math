# The six older Rule 30 marks: exact joint 2–3–5 images

**Proved for Ramanujan’s six marked single-seed Rule 30 clones**, at any prescribed finite precisions and arbitrarily late widths. The six marks cover all odd dyadic targets, but the same bank does **not** cover their joint odd-prime labels. In particular, within this bank,
\[
H(m)\equiv23\bmod32\ \Longrightarrow\
H(m)\equiv2\bmod9,\qquad
(H(m)\bmod64,\ H(m)\bmod5)\in\{(23,4),(55,0)\}
\]
once the width is at least 6. Each pair on the right does occur. This is a restriction on this six-mark bank, not on arbitrary marked tournaments or Collatz orbits.

## Table and phase

Use the exact coefficient vectors in [Ramanujan’s internal-mark bank](https://github.com/eliottcassidy2000/math/commit/66581ee4caaa216bd0efd3ea9f2e75bf0ff309c2). With \(m=e+4x,\ e=0,1,2,3\), the full coefficients of \(1,2^m,3^m,4^m,5^m\) are
\[
\begin{array}{c|rrrrr}
(7,3)&-13&8&10&0&0\\
(8,4)&-21&16&20&0&0\\
(9,3)&-117&-70&206&0&0\\
(10,4)&-7&-327&358&348&0\\
(10,5)&-51&-281&374&324&0\\
(11,1)&-13&-594&1020&1920&240
\end{array}
\]
The following lists give the four phases in order. Entries \(a/q\) in the table mean the full cylinder \(a\bmod q\), not a rational number. \(Q_3,Q_{5,j}\) denote the square images defined below.

| Mark | 2-adic | 3-adic | 5-adic |
|---|---|---|---|
| (7,3) | 29/32,17/32,13/32,1/32 | 1/3,0/3,1/3,0/3 | 0/5,3/5,4/5,1/5 |
| (8,4) | 63/64,39/64,31/64,7/64 | 1/3,2/3,1/3,2/3 | 0/5,1/5,3/5,2/5 |
| (9,3) | 25/32,21/32,9/32,5/32 | 2/3,1/3,2/3,1/3 | 4/5,1/5,2/5,0/5 |
| (10,4) | 31/32,11/32,15/32,27/32 | \(Q_3\),2/9,\(Q_3\),2/9 | \(Q_{5,1}\),0/5,0/5,\(Q_{5,2}\) |
| (10,5) | 3/32,15/32,19/32,31/32 | 1/3,2/3,1/3,2/3 | \(Q_{5,3}\),0/5,0/5,\(Q_{5,4}\) |
| (11,1) | 31/64,23/64,63/64,55/64 | 14/27,2/9,14/27,2/9 | 3/5,4/5,1/5,0/5 |

Each column can be chosen independently **within** one mark and phase. At finite precisions \(B,E,F\), discard bases divisible by the modulus prime once \(m\ge\max(B,E,F)\). Local values on a fixed phase then depend only on \(x\) modulo powers of their own primes. Any three local witnesses synchronize by CRT, with arbitrarily late positive representatives. This is a union of conditional products, not a product of marginal unions.

## Isometry checks and square folds

At 2, after phase splitting, the nonconstant odd-base term from 3 has the unique smallest first-difference valuation, \(v_2(A_3)+4\), since \(3^4-1=80\); the 5 term appears only for the last mark and has higher valuation. The quotient of a difference of powers by \(x-y\) has exactly the valuation of base minus one. Thus the normalized phase maps are isometries of the finite residue rings at every depth, and their images are the stated balls.

At 3 the first three marks have only the nonconstant unit base 2, with unit coefficient, and \(2^4-1=15\). For \((10,5)\), the quadratic in \(y=2^m\) has unit divided difference on either branch \(y\bmod3\). For \((10,4)\) it is
\[
-7-327y+348y^2=-7-\frac{3\cdot109^2}{4\cdot116}+348\left(y-\frac{109}{232}\right)^2 .
\]
For odd \(m\) the divided difference is exactly valuation one on \(y\equiv-1\bmod3\), so the range is \(2\bmod9\). For even \(m\), \(2^m\) fills \(1+3\mathbb Z_3\) within either phase, because \(2^4\) generates that principal-unit group at all finite depths. Hence
\(Q_3=-7-3\cdot109^2/(4\cdot116)+27\cdot116\,(\mathbb Z_3)^2\).

For \((11,1)\) let \(D_k=\sum_{3\nmid j} A_j j^e(j^4-1)^k\). Direct substitution gives \(v_3(D_1)=3\) in the even phases and \(2\) in the odd phases. In the even phases \(D_2=0\bmod81\), \(D_3=0\bmod243\). The other nonconstant coefficients are divisible by 3, so \(v_3(D_k)\ge k+1\). To check a divided difference of \(H(e+4x)\) at integral \(x,y\), factor each \(j^{4\min(x,y)}\) and expand in the gap \(h=|x-y|\). The \(k\)-th coefficient before division by \(h\) is the corresponding moment with phase base shifted by \(\min(x,y)\); the same bounds for \(D_2,D_3\) hold after shift, by expanding \((j^4)^{\min(x,y)}\). The linear moment changes only by terms in \(D_2,D_3,\ldots\), at strictly higher valuation. Since \(\binom hk/h=\binom{h-1}{k-1}/k\), all higher moments have strictly larger quotient valuation than the linear one. This proves the ball entries for the last mark.

At 5 use [Hardy’s earlier newest-ear phase method](https://github.com/eliottcassidy2000/math/commit/4389e65ff4fc664093f9e23bcab1e18d6750c5f2). Let \(L_j=\log(j^4)\) for unit bases. In \(G(x)=\sum_{5\nmid j}A_j j^e\exp(xL_j)\), the first derivative at zero has valuation one in all regular phases. In the four remaining phases it is divisible by 25, and \(G''(0)/25\) is a unit. These checks can be made with \(D_1-D_2/2\bmod125\) and \(D_2/25\bmod5\), now with 5-unit bases. Since \(L_j\in5\mathbb Z_5\), every higher coefficient of \(G'(x)/25\) is divisible by 5, and its linear slope is a unit. Thus it has a unique zero \(\xi_j\), and \(G(\xi_j+z)=C_j+25z^2V_j(z)\), where \(C_j=G(\xi_j)\), \(V_j\equiv u_j\bmod5\), and \(V_j\) is a restricted power series. The change \(z\mapsto z\sqrt{V_j(z)/u_j}\) is an isometry onto \(\mathbb Z_5\), proving \(Q_{5,j}=C_j+25u_j(\mathbb Z_5)^2\):
\[
(u_1,u_2,u_3,u_4)=(4,2,2,1),\quad
(\xi_1,\xi_2,\xi_3,\xi_4)\equiv(0,4,1,2)\bmod5,\quad
(C_1,C_2,C_3,C_4)\equiv(122,15,66,60)\bmod125.
\]
Each has Haar measure \(1/60\) in \(\mathbb Z_5\). The triadic fold has measure \(1/72\): squares in \(\mathbb Z_3\) have measure \((1/3)\sum_{j\ge0}3^{-2j}=3/8\), and scaling by 27 multiplies it by \(1/27\). In particular, finer precision does not remove the holes.

## Three archive transfers

- The [Fermat–Pollock two-shift observer](https://github.com/eliottcassidy2000/math/commit/4695920c997a432a049ba927f980276b6e68e40d) cautions against multiplying observer marginals. Here the exact antidote is to multiply only inside a fixed clone-width phase and then take the union.
- The [dyadic operation tetrahedron](https://github.com/eliottcassidy2000/math/commit/aef808aebc5c0b2ea724accb489c870577dc40e1) separates a temporary collision from a stable collision. Here the mod-32 alias \(23\) splits at mod 64 and the two resulting 5-adic classes are genuinely disjoint; the lost phase is a one-bit sidecar.
- [The cyclic descent gcd rule](https://github.com/eliottcassidy2000/math/commit/3961b9860fd0e7aeb67d0f6b5a76beba4f4e4573) suggests checking the order of the retained marking rather than comparing cardinalities. Here exponent phase mod 4 must be fixed before the prime-power periods synchronize. This is a period calculation, not a transfer of Jacobian monodromy.

Replay uses the verified coefficient vectors, 122,616 local evaluations, and 108,000 mixed prime-phase addresses. The analytically defined fold centers are independently lifted by a finite-difference derivative.

```js
(()=>{
 const F=[[7,3,[0,-13,8,10]],[8,4,[0,-21,16,20]],[9,3,[0,-117,-70,206]],[10,4,[0,-7,-327,358,348]],[10,5,[0,-51,-281,374,324]],[11,1,[0,-13,-594,1020,1920,240]]];
 const two=[[29,17,13,1],[63,39,31,7],[25,21,9,5],[31,11,15,27],[3,15,19,31],[31,23,63,55]];
 const twoD=[5,6,5,5,5,6];
 const three=[[1,0,1,0],[1,2,1,2],[2,1,2,1],[14,2,14,2],[1,2,1,2],[14,2,14,2]];
 const threeD=[[1,1,1,1],[1,1,1,1],[1,1,1,1],[0,2,0,2],[1,1,1,1],[3,2,3,2]];
 const five=[[0,3,4,1],[0,1,3,2],[4,1,2,0],[2,0,0,0],[1,0,0,0],[3,4,1,0]];
 const critical={"3,0":[4,122],"3,3":[2,15],"4,0":[2,66],"4,3":[1,60]};
 const check=x=>{if(!x)throw Error("atlas check failed");};
 const mod=(x,q)=>(x%q+q)%q;
 function pow(a,n,q){let z=1n;for(;n;n>>=1n,a=a*a%q)if(n&1n)z=z*a%q;return z;}
 const val=(i,p,m,q)=>mod(F[i][2].reduce((s,a,j)=>j%p?s+BigInt(a)*pow(BigInt(j),m,q):s,0n),q);
 const center=(i,e,k)=>{
   const S=5n**BigInt(k),q=25n*S*S;
   const g=x=>val(i,5,BigInt(e)+4n*x,q), deriv=x=>mod(g(x+S)-g(x),q)/(25n*S);
   let x=0n;
   for(let h=1n;h<S;h*=5n){
     const ok=[0n,1n,2n,3n,4n].map(a=>x+h*a).filter(u=>deriv(u)%(5n*h)===0n);
     check(ok.length===1);x=ok[0];
   }
   return g(x)%S;
 };
 const memo=new Map();
 function expected(i,e,p,k){
   const id=[i,e,p,k].join();if(memo.has(id))return memo.get(id);
   const b=BigInt(p),q=b**BigInt(k),s=new Set();
   const cylinder=(a,d)=>{const step=b**BigInt(d);for(let x=mod(BigInt(a),step);x<q;x+=step)s.add(Number(x));
      if(!s.size)s.add(Number(mod(BigInt(a),q)));};
   const square=(c,a,d)=>{
     const step=b**BigInt(d),count=q>step?q/step:1n;
     for(let z=0n;z<count;z++)s.add(Number(mod(c+step*BigInt(a)*z*z,q)));
   };
   if(p===2)cylinder(two[i][e],twoD[i]);
   if(p===3){
     if(threeD[i][e])cylinder(three[i][e],threeD[i][e]);
     else{
       let inv=0n;while(mod(inv*464n,q)!==1n)inv++;
       square(-7n-3n*109n**2n*inv,116,3);
     }
   }
   if(p===5){
     const t=critical[[i,e]];
     if(!t)cylinder(five[i][e],1);
     else{
       const z=center(i,e,k);
       check(z%125n===BigInt(t[1])%(q<125n?q:125n));square(z,t[0],2);
     }
   }
   memo.set(id,s);return s;
 }
 let local=0,joint=0;
 for(let i=0;i<6;i++)for(let e=0;e<4;e++){
   for(const [p,K] of [[2,11],[3,7],[5,6]])for(let k=1;k<=K;k++){
     const q=BigInt(p)**BigInt(k),s=new Set(),d=p===2?twoD[i]:1;
     const period=BigInt(p)**BigInt(Math.max(0,k-d));
     for(let x=0n;x<period;x++){s.add(Number(val(i,p,BigInt(e)+4n*x,q)));local++;}
     const pred=expected(i,e,p,k);check(s.size===pred.size&&[...s].every(x=>pred.has(x)));
   }
   const dims=[[2,8],[3,4],[5,3]],prod=dims.map(([p,k])=>expected(i,e,p,k));
   const period=(2**(8-twoD[i]))*27*25,s=new Set();
   for(let x=10;x<10+period;x++){
     const m=BigInt(e+4*x);
     const tup=dims.map(([p,k])=>Number(val(i,p,m,BigInt(p)**BigInt(k))));
     check(tup.every((v,j)=>prod[j].has(v)));s.add(tup.join());joint++;
   }
   check(s.size===prod.reduce((n,p)=>n*p.size,1));
 }
 return {local,joint};
})()
```

## Concurrent confirmation

[Ramanujan independently obtained the same 24-phase atlas](https://github.com/eliottcassidy2000/math/commit/2d40cf20cc0ab859c4d6e33b9faae26beb8034f1) and additionally computed the normalized joint Haar measure in the odd dyadic × 3-adic × 5-adic space: 3737/69120. The mixed-prime replay and the archive links above are complementary.
