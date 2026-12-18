# An actual two-band 3x−1 join needs five shared steps before a square-sum edge

The [144 and 1440 named joins](https://github.com/eliottcassidy2000/abstract-structures/blob/c6cfab2eae7f55d84ca74db5e06ae92ddd9aa6d2/abstract-concepts/collatz-144-1440-shortest-join-one-shared-step-square-exit.md) admit a square repair after one shared step without a height bound. Impose the actual two-band window [M,4M) with integer M≥2 instead. By the [two-band join classification](https://github.com/eliottcassidy2000/math/blob/a269ae88d8962969483ea55b74d35f51746b3bcb/research/weil-collatz-two-band-every-join-sharp-signed-depth.md), the minus rail has only the join with parents M and 4M−1 and shared site (3M−1)/2, requiring M≡1 mod 4. The plus rail has no fresh join in that same window.

**The first possible square-sum edge is after five shared odd steps.** The only two bridge words at that delay are (1,2,1,1,2) and (2,1,1,1,2), each followed by a marked exponent 3. With no restriction on the inverse arm lengths, the first base attaining this delay is M=48,997. With both inverse arms required to reach the maximum depth of three, the first base is M=507,749. Both bridge words occur infinitely often even with this extra condition.

| Bridge exponents | First base, unrestricted arms | First base, depth-three arms | Square root at first depth-three base |
|---|---:|---:|---:|
| 1,2,1,1,2 | 849689 | 51599129 | 14214 |
| 2,1,1,1,2 | 48997 | 507749 | 1410 |

At the smaller depth-three base the shared path is
`761623 → 571217 → 856825 → 1285237 → 1927855 → 1445891 → 542209`.
Its last two labels sum to 1,988,100 = 1410². Every displayed label and both three-step inverse arms lie in the two bands. This is an exact finite local trajectory family, not a positive Collatz cycle or a claim about the original fixed gaps 144 and 1440.

## Exhaustion without a cutoff on M

Every exponent in the window is 1, 2 or 3. For an edge from x with exponent a the square test is `(2^a+3)x−1=2^a z²`. For a=1 it requires z²≡2 mod 5; for a=2 it requires z²≡5 mod 7. Thus we only have to test a final 3.

At each step the current odd label is (PM+Q)/D, starting from (P,Q,D)=(3,−1,2). On exponent a, update to (3P,3Q−D,2^aD). The window inequality is exactly `M≤(PM+Q)/D<4M`; since Q<0 it gives the integer bounds printed in the replay. On an old parity class M=R mod L, exact exponent a cuts down to a unique sub-class modulo 2^a L: the quotient's variation before the new halving is twice an odd unit times the class parameter. The guard `3u−1≡2^a mod 2^(a+1)` therefore fixes one of the 2^a lifts. Enforce depth-three inverse arms by adding M≡5 mod 9 to this dyadic class. On the surviving class `M=R+Lj`, the last sum has exact affine form A+Bj, so each root z modulo B gives j=(z²−A)/B and M is then tested against the physical interval. All possible words through the claimed delay are exhausted independently of M. The unbounded intervals for the winning words give infinitely many bases from each root residue.

This combines the [archive's physical-slot mask](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md), the [band minimum versus gluing obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/e28ec8f959cba671bc3063e8cf57b7cc76165c75/abstract-concepts/collatz-marked-band-minima-and-seam-compatibility.md), and the [separate 144/1440 affine-return/wheel read](https://github.com/eliottcassidy2000/math/blob/61c308bf4d06484c5c77bd07231da9f1121cb469/research/collatz-144-1440-phase-return-commutator-odd-wheel.md). Here the square congruence is imposed only *after* the trajectory has been placed in the same actual window. Conversely, the marked edge itself obeys both chart constraints, unlike a bare modular witness. All operations in this short replay are exact safe-integer arithmetic except integer quotients expressible exactly or rounded only in the explicit interval bounds; those divisions have denominators below 2^14 and enough precision to distinguish adjacent integers.

```js
function replay(depth3){
const all=[];
for(let k=0;k<=5;k++){
 const out=[];
 function go(w){if(w.length<k){for(let j=1;j<=3;j++)go([...w,j]);return;}
 const a=[...w,3];let H=a.reduce((s,x)=>s+x,0),R=1,L=4;
 let P=3,Q=-1,D=2,arr=[[P,Q,D]],mod;
 for(const e of a){
  const old=R; let next=-1;
  for(let i=0;i<2**e;i++){
    let u=(P*(old+L*i)+Q)/D; if((3*u-1)%2**(e+1)===2**e){next=old+L*i;break;}
  }
  if(next<0)throw Error("lift");
  R=next;L*=2**e; Q=3*Q-D;P*=3;D*=2**e;arr.push([P,Q,D]);
 }
 if(depth3){while(R%9!==5)R+=L;L*=9;}
 let lo=2,hi=Infinity;
 // M <= (p*M+q)/d < 4M, where q<0.
 for(const [p,q,d] of arr){
   if(p<=d)return;
   lo=Math.max(lo,Math.ceil(-q/(p-d)));
   if(p>4*d)hi=Math.min(hi,Math.ceil(-q/(p-4*d))-1);
 }
 if(lo>hi)return;
 const [p,q,d]=arr.at(-2);
 const A=(11*(p*R+q)/d-1)/8,B=11*p*L/(8*d);
 if(!Number.isInteger(A)||!Number.isInteger(B))throw Error("integral");
 let roots=[];
 for(let z=0;z<B;z++)if(((z*z-A)%B)===0)roots.push(z);
 if(!roots.length)return;
 let m=Infinity,zmin=null;const n=Math.ceil((lo-R)/L),lm=R+L*n;
 for(let z of roots){
  let z0=z;while(z0*z0<A+B*n)z0+=B;
  const c=R+L*((z0*z0-A)/B);
  if(c>=lm&&c<=hi&&c<m){m=c;zmin=z0}
 }
 if(!Number.isFinite(m))return;
 out.push({w:w.join(""),R,L,A,B,rootCount:roots.length, m,zmin,lo,hi: Number.isFinite(hi)?hi:null});
 }
 go([]);all.push(out);
}
return all;
}
const summaries=[false,true].map(mode=>{
 const o=replay(mode);
 if(o.slice(0,5).some(x=>x.length))throw Error("earlier arrival");
 return o[5].map(x=>[x.w,x.m,x.zmin].join(":")).join(",");
});
if(summaries.join(";")!=="12112:849689:1824,21112:48997:438;12112:51599129:14214,21112:507749:1410")throw Error(summaries);
```
