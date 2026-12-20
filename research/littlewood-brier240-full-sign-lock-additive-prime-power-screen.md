# Two named probes finish the additive prime-power screen in the full Brier sign locks

Take the exact 11,520 fixed-optimal 19-guard classes and 3,840 mobile 18-guard classes in the [signed, translated and inverted closures](https://github.com/eliottcassidy2000/math/blob/fdf830955604d62ba56b134988146d302a7a3729/research/nemenyi-brier240-no-auxiliary-modulus-obstinate-closures.md), including all admissible local sign flips. For each class and every n≥1, neither `|k−2^n|` nor `k+2^n` can be a prime power, without any auxiliary congruence. The same full family's multiplicative rays were [verified separately](https://github.com/eliottcassidy2000/math/blob/6c874f17619279f256bc6f68e4e11c79d1219fd3/research/nemenyi-brier240-no-auxiliary-modulus-obstinate-closures.md#stronger-statement-on-the-multiplicative-rays). The [two-probe calculation at 18 guards](https://github.com/eliottcassidy2000/math/blob/000ca3ec7ccba4e582cea9e00139d7792b772082/research/euclid-brier18-dihedral-prime-power-two-probe.md#extension-to-the-other-admissible-local-sign-lift) established the mobile-family extension; the new scope here is the full **19-guard** sign locks, together with a single uniform named pair for every remaining local alias in both families.

| support | additive sign hypotheses with one possible base | pass all small single-modulus screens | compatible exponents at 11 and 41 |
|---|---:|---:|---:|
| 18 guards | 2,150,400 | 592 | 0 |
| 19, long guards of orders 80 and 240 (first label) | 2,165,760 | 608 | 0 |
| 19, long guards of orders 80 and 240 (second label) | 2,165,760 | 608 | 0 |
| 19, both order-240 labels | 2,181,120 | 640 | 0 |

When at least two named primes divide the same additive value, it cannot be a pure prime power. When one prime q is the only divisor in the bank, compare the signed proposed value to powers of q at every other guard p≤1321. In an individually compatible register, its exponent must be a fixed residue modulo the order of q there. **Every one of the 2,448 remaining hypotheses is contradicted by the same pair of registers, 11 and 41:** their exponents differ modulo the gcd of the two orders. The phase range n=0…239 checks n≥1 by periodicity; the signed test handles absolute differences. No claim for all unrestricted optimal 18- or 19-guard phase assignments.

## Append to the closure replay

Run the construction of `one,two` in the linked residue-vector closure note. Their `support` maps store the ordered guard lists and distinct class vectors.

```js
const rr=(x,p)=>(x%p+p)%p;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const expected=[[2150400,592],[2165760,608],[2165760,608],[2181120,640]];
let got=[];
for(const W of [one,two])for(const {P,Z} of W.support.values()){
 const S=P.flatMap((p,i)=>p<=1321?[i]:[]);
 const V=P.map(p=>{let v=1;return Array.from({length:240},()=>{let z=v;v=2*v%p;return z});});
 const F=P.map(q=>S.map(i=>{
   const p=P[i], A=new Int16Array(p).fill(-1);
   if(q===p)return [A,1];
   let x=1,d=0;do{A[x]=d++;x=x*(q%p)%p;}while(x!==1);
   return [A,d];
 }));
 let total=0, survivors=0;
 for(const {c} of Z.values())for(const s of [-1,1])for(let n=0;n<240;n++){
   let q=-1;
   for(let i=0;i<P.length;i++)if(c[i]===(s<0?V[i][n]:P[i]-V[i][n])){
     if(q>=0){q=-2;break;}q=i;
   }
   if(q===-2)continue;if(q===-1)throw Error("missing cover");
   for(const e of [-1,1]){
     total++;let good=true,A=null,B=null;
     for(let j=0;j<S.length;j++){
       const i=S[j],p=P[i];if(i===q)continue;
       const [T,d]=F[q][j],r=T[rr(e*(c[i]+s*V[i][n]),p)];
       if(r<0){good=false;break;}
       if(p===11)A=[r,d];
       if(p===41)B=[r,d];
     }
     if(!good)continue;survivors++;
     if(!A||!B||(A[0]-B[0])%gcd(A[1],B[1])===0)throw Error("surviving exponent");
   }
 }
 got.push([total,survivors]);
}
if(JSON.stringify(got)!==JSON.stringify(expected))throw Error(JSON.stringify(got));
```
