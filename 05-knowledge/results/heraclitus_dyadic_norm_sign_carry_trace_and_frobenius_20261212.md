# Which dyadic sign carries occur, and which Frobenius symmetries survive?

Extends [Weil's even-degree section obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797049592701999) and [Hadamard's quadratic Sunrise sign carry](https://github.com/eliottcassidy2000/math/commit/bf6de7c08ba5c5a73a08373d33c3c95b40db51ad). Instead of merely detecting the forced defect, classify its outputs and their possible fixed subfields.

Let \(L/\mathbb Q_2\) be unramified of positive even degree \(f\), with integer ring \(O\), residue field \(k=\mathbb F_{2^f}\), and residue trace \(\tau:k\to\mathbb F_2\). A *sign lift* here is \(u\in1+2O\) with \(N(u)=-1\). Its carry is \(w=u^2\in1+4O\). Choose \(\theta\in k\) with \(\theta^2+\theta=1\); the choice of its two roots does not matter in the formulas.

**The exact carry image** consists of those \(w\in1+4O\) with \(N(w)=1\) and
\[
 c=(w-1)/4\bmod2,\qquad \tau(c)=0,\quad \tau(\theta c)=1.
\]
Each such \(w\) has exactly two sign roots, \(u,-u\). Thus the first carry has \(2^{f-2}\) outcomes, all nonzero, and **every** norm-one refinement of each outcome remains a carry. At mod \(2^n\), \(n\ge3\), interpreting norms as congruences at that depth, there are \(2^{f-2+(f-1)(n-3)}\) outputs and exactly \(2^f\) inputs per output.

**The Frobenius test.** For a divisor \(d\) of \(f\), write \(r=f/d\). Some carry mod 8 lies in the mod-8 ring of the degree-\(d\) subfield precisely when
\[
 r\text{ is odd},\qquad\text{or}\qquad d\text{ is odd and }r\equiv2\bmod4.
\]
From mod 16 onward, including the exact local field, the first alternative alone works. In particular when \(f\equiv2\pmod4\), the first carry can be Frobenius-fixed, but **no** such carry has a Frobenius-fixed next digit. When \(4\mid f\), the smallest possible orbit length is \(2^{v_2(f)}\) already at mod 8, and it stays that way.

## Why the two trace equations are complete

Write \(u=1+2x\). The linearization \(N(1+2x)\equiv1+2\tau(\bar x)\bmod4\) comes by expanding the product of conjugates. Squaring gives \(c=\bar x^2+\bar x\). The image of Artin–Schreier is the trace-zero hyperplane, and its kernel is \(\{0,1\}\). By Frobenius invariance of the trace and \(\sqrt\theta=\theta+1\),
\[
 \tau(\theta(\bar x^2+\bar x))=\tau((\sqrt\theta+\theta)\bar x)=\tau(\bar x).
\]
The conditions do not change on replacing \(\theta\) by \(\theta+1\) since \(\tau(c)=0\). This is an affine half of the trace-zero space, and its two Artin–Schreier preimages differ by 1. In particular both have trace 1 since \(f\) is even.

For an allowed \(w\) choose such an \(x\bmod2\) and lift to \(u_0=1+2x\). Then \(w/u_0^2\in1+8O\). Squaring from \(1+4O\) to \(1+8O\) is bijective: dividing \((1+4y)^2-1\) by 8 gives \(y+2y^2\), an isometry and bijection by Hensel. Correct \(u_0\) by its unique square root there. The corrected \(u\) has norm in \(\{\pm1\}\) because \(N(w)=1\), and its norm is \(-1\bmod4\), so equals \(-1\). The exact roots differ by sign.

For finite depth every principal residue with norm \(-1\bmod2^n\) lifts to exact norm \(-1\), by successively correcting with \(1+2^i x\) at \(i\ge n\); the residue trace is onto, so each digit can be corrected. The same is true of the norm-one target residues. Consequently reduction of the exact image is the full finite image, and each allowed mod-8 \(c\) has \(2^{f-1}\) norm-one choices per next digit. The domain has \(2^{(f-1)(n-1)}\) points by the same trace count from mod 2, and squaring is a homomorphism restricted to a coset, so division by the image count gives the constant fiber size \(2^f\).

## Fixed-subfield calculation

Modulo \(2^n\), the fixed ring under Frobenius to the \(d\)-th power is exactly the degree-\(d\) subring. For instance write an element in Teichmüller digits: Frobenius acts on each residue digit, and the fixed digits lie in \(k_d=\mathbb F_{2^d}\). At mod 8 only \(c\) matters. If \(r\) is odd, \(d\) is even and the conditions reduce to the corresponding two traces over \(k_d\). If \(d,r\) are both even, \(\theta\in k_d\) and the two full traces of \(c,\theta c\) are both zero, an obstruction. If \(d\) is odd, \(r\) is even and the relative trace of \(\theta\) is \(r/2\bmod2\). So \(\tau(\theta c)=1\) is possible exactly when \(r\equiv2\bmod4\), in which case it forces \(\operatorname{Tr}_{k_d/\mathbb F_2}(c)=1\).

In that exceptional case suppose \(w\bmod16\) lay in the degree-\(d\) subring. There its norm down to \(\mathbb Q_2\) is \(5\bmod8\), because the relative residue trace of \(c\) is 1. The full norm is the \(r\)-th power of this smaller norm. Since \(r\equiv2\bmod4\), that power is \(9\bmod16\) for either lift \(5,13\bmod16\), contradicting norm one. Conversely when \(r\) is odd, any sign lift in the smaller unramified field has full norm \(-1\); its carry lies there exactly, hence at every level. This proves the claimed sharp threshold.

For the original quadratic norm disk, \(f=2\): the unique carry \(c=1\) looks rational mod 8, but a rational-looking mod-16 carry would have norm \(9\bmod16\). A rational first defect is therefore not evidence of a rational section or of a Galois-equivariant choice of the exact defect.

## Archive splice and replay

A timestamp-indexed draw of distinct older marked-carry hits led to [the Collatz child compression audit](https://github.com/eliottcassidy2000/math/commit/f24cff6e207952e0e4c664e7be54d98ed10e42a3), whose useful warning is to distinguish a short retained address from the independent data needed to refine it. Here the apparent symmetry of a compressed mod-8 carry really does disappear one level later, and the next norm digit is an explicit witness.

The JavaScript replay checks 340 residue-field source values across degrees 2,4,6,8 (including the fixed-subfield test) and 9,808 modular source values by literal ring multiplication and determinant norms, comparing exact finite images to the trace criterion.

```js
const mod=(x,n)=>(x%n+n)%n;
function ops(f,bits,M){
 const mul=(u,v)=>{
  let a=Array(2*f-1).fill(0);
  for(let i=0;i<f;i++)for(let j=0;j<f;j++)a[i+j]+=u[i]*v[j];
  for(let i=2*f-2;i>=f;i--)for(let j=0;j<f;j++)if((bits>>j)&1)a[i-f+j]-=a[i];
  return a.slice(0,f).map(x=>mod(x,M));
 };
 return mul;
}
function norm(u,mul,M){
 let f=u.length, A=Array.from({length:f},(_,j)=>mul(u,u.map((_,i)=>+(i===j))));
 let z=1n, sign=1n; A=A.map(a=>a.map(BigInt));
 for(let k=0;k<f-1;k++){
   let l=k;while(l<f&&A[l][k]===0n)l++;
   if(l===f)return 0;
   if(l!==k){[A[l],A[k]]=[A[k],A[l]];sign=-sign;}
   let p=A[k][k];
   for(let i=k+1;i<f;i++)for(let j=k+1;j<f;j++)A[i][j]=(p*A[i][j]-A[i][k]*A[k][j])/z;
   for(let i=k+1;i<f;i++)A[i][k]=0n;z=p;
 }
 return Number(mod(sign*A[f-1][f-1],BigInt(M)));
}
let finite=0, modulo=0;
for(const [f,bits,ns] of [[2,3,[3,4,5,6]],[4,3,[3,4]],[6,3,[3]],[8,27,[]]]){
 let m2=ops(f,bits,2);
 const vec=(a,Q)=>Array.from({length:f},()=>{let t=a%Q;a=Math.floor(a/Q);return t;});
 const pow2=(x,d)=>{for(let i=0;i<d;i++)x=m2(x,x);return x;};
 const xor=(x,y)=>x.map((v,i)=>v^y[i]), one=vec(1,2);
 const Tr=x=>{let y=x;for(let i=1;i<f;i++)y=xor(pow2(y,1),x);return y[0];};
 let rows=Array.from({length:2**f},(_,i)=>vec(i,2));
 let th=rows.find(x=>xor(pow2(x,1),x).join("")===one.join(""));
 const pred=c=>!Tr(c)&&Tr(m2(th,c))===1;
 let cMap=new Map();
 for(const x of rows){
   let c=xor(pow2(x,1),x),k=c.join("");
   if(Tr(x)){cMap.set(k,(cMap.get(k)||0)+1);if(!pred(c))throw Error("trace");}
   finite++;
 }
 if(cMap.size!==2**(f-2)||[...cMap.values()].some(x=>x!==2))throw Error("carry count");
 for(let d=1;d<=f;d++)if(f%d===0){
   let observed=rows.some(c=>pred(c)&&pow2(c,d).join("")===c.join(""));
   if(observed!==((f/d)%2===1||(d%2===1&&(f/d)%4===2)))throw Error("period");
 }
 for(const n of ns){
   let M=2**n,Q=M/2,mul=ops(f,bits,M), I=new Map(),T=0;
   for(let j=0;j<Q**f;j++){
    let u=vec(j,Q).map((v,i)=>2*v+ +(i===0)),w=mul(u,u);
    if(norm(u,mul,M)===M-1){let k=w.join(",");I.set(k,(I.get(k)||0)+1);}
    modulo++;
   }
   for(let j=0;j<(M/4)**f;j++){
    let w=vec(j,M/4).map((v,i)=>4*v+ +(i===0)),c=w.map((v,i)=>((v- +(i===0))/4)%2);
    if(pred(c)&&norm(w,mul,M)===1){T++;if(I.get(w.join(","))!==2**f)throw Error("lift");}
   }
   if(I.size!==T||T!==2**((f-1)*(n-1)-f))throw Error("total");
 }
}
console.log({finite,modulo});
```
