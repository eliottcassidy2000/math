# Exactly which wild dyadic Frobenius graphs lift one more digit?

**Dec 12, 2026.** In the normalized comparison with each sheet of rank \(s\ge1\), [Gauss's restricted Gram theorem](https://github.com/eliottcassidy2000/math/commit/985ae00f875553ca2804968dd1425008dd1e7fbf) identifies the full Frobenius quotient with literal graph matrices \(T^tT=-I\) over the quotient by the different. At the wild even radicand, take \(\pi=\sqrt{2u}\) with \(u\) odd. Modulo \(\pi^3\) we have \(4=2\pi=0\) and \(\pi^2=2\); modulo \(\pi^2\) the ring is the dual numbers over \(\mathbf F_2\). The following counts matrices in the marked sheet coordinates (not isometry classes and not partial Frobenius factors).

Let \(o_s=|O_s(\mathbf F_2)|\) for the ordinary dot form. Then
\[
\begin{array}{c|c}
\text{precision or lift set}&\text{number of matrices}\\ \hline
\bmod\pi & o_s\\
\bmod\pi^2 & o_s\,2^{s(s+1)/2}\\
\bmod\pi^2\text{ admitting a lift modulo }\pi^3 & o_s\,2^{s(s-1)/2}\\
\bmod\pi^3 & o_s\,2^{s^2}.
\end{array}
\]
Every residue isometry occurs. At the middle level, **exactly a fraction \(2^{-s}\)** lifts, and each liftable matrix has \(2^{s(s+1)/2}\) terminal lifts. The condition is a single explicit vector equation of length \(s\), not just a determinant test. When the different itself has length two, the second row is the appropriate full count, with no length-three lift required.

## The exact obstruction and fiber

Write \(T=P+\pi A+2B\) with \(P,A,B\) binary matrices, viewed as integer matrices in the expansion. Modulo \(\pi\), \(P^tP=I\). Put \(S=P^tA\) and \(Y=P^tB\) over \(\mathbf F_2\). At precision two the condition is symmetry of \(S\). At precision three the extra coefficient of 2 is
\[
 Y+Y^t=W+A^t A,\qquad W=(P^tP+I)/2\bmod 2,
\]
where \(P^tP\) in \(W\) is the integer product of the binary lifts. Division is legitimate since every entry of the summed integer matrix is even. The mixed terms \(2\pi\) vanish. The linear map \(Y\mapsto Y+Y^t\) has image the symmetric zero-diagonal matrices and kernel the symmetric matrices.

The characteristic vector of the binary dot form is \(\mathbf1\): \(v\cdot v=\mathbf1\cdot v\). Every \(P\) fixes it. Hence \(\operatorname{diag}(A^tA)=S\mathbf1\), using symmetry of \(S\), and the lift criterion is exactly
\[
                   S\mathbf1=\operatorname{diag}W.
\]
Each choice of off-diagonal entries of \(S\) fixes its diagonal uniquely by this equation. For each such \(S\), choose one triangle of \(Y\) freely and solve the opposite triangle; its diagonal is free. This gives all of the counts and an explicit lift algorithm. In each nonempty terminal fiber the two possible determinant signs occur equally often: multiplying the first row by \(-1\) swaps determinants while preserving reduction modulo \(\pi^2\). A unit \(1+a\pi+2b\) squares to \(1+2a\), so there are exactly two possible determinant values satisfying \(\det(T)^2=(-1)^s\), and they differ by sign.

## Closed binary factor

For \(s=2h+1\), the characteristic vector is nonisotropic and its orthogonal complement is a nondegenerate alternating space of dimension \(2h\), so \(o_s=|\mathrm{Sp}_{2h}(2)|\). For \(s=2h\), put \(e=\mathbf1\), choose \(f\) with \(e\cdot f=1\), and let \(V=\langle e,f\rangle^\perp\). Then \(f\cdot f=1\), and \(V\) is nondegenerate alternating of dimension \(2h-2\). An isometry fixes \(e\), sends \(f\) to \(f+w+ae\) for arbitrary \(w\in V,a\in\mathbf F_2\), and sends \(v\in V\) to \(gv+(w\cdot gv)e\) for an arbitrary \(g\in\mathrm{Sp}(V)\). These formulas verify every pairing and give all choices. Thus \(o_{2h}=2^{2h-1}|\mathrm{Sp}_{2h-2}(2)|\). The usual symplectic basis count is \( |\mathrm{Sp}_{2j}(2)|=2^{j^2}\prod_{i=1}^{j}(2^{2i}-1)\): choose a nonzero vector, one partner of pairing one, and recurse in their orthogonal complement.

For sheet ranks \(s=1,2,3,4\) the binary counts are \(1,2,6,48\). At \(s=2\), of 16 middle graphs only 4 lift, each to 8 terminal graphs, for 32 in all. At \(s=4\), of 49,152 middle graphs only 3,072 lift. This contrast concerns choosing actual marked gluing maps at a wild prime, not a global absolute shtuka construction.

## Replay

The script directly checks 4,364 raw small-ring matrices at ranks one and two. It tests every middle lift of every binary orthogonal matrix through rank four, produces a literal third-level witness when permitted, and runs the full symmetric terminal-fiber parameter sweep through rank three.

```js
const check=x=>{if(!x)throw Error("failed");};
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const dot=(a,b)=>pop(a&b)%2;
function orth(s){
 const all=[];
 function rec(cs){if(cs.length===s){all.push(cs);return;}
  for(let a=1;a<1<<s;a++)if(dot(a,a)&&cs.every(b=>!dot(a,b)))rec([...cs,a]);
 }rec([]);return all;
}
function sym(s,code){
 let v=Array(s).fill(0),j=0;
 for(let k=0;k<s;k++)for(let l=k;l<s;l++,j++)if(code>>j&1){v[k]|=1<<l;v[l]|=1<<k;}
 return v;
}
const comb=(cs,v)=>cs.reduce((a,b,i)=>(v>>i&1)?a^b:a,0);
function valid(s,P,A,B,e){
 for(let j=0;j<s;j++)for(let k=0;k<s;k++){
  let x=0,y=0;
  for(let i=0;i<s;i++){
   const p=(P[j]>>i&1)+2*(B[j]>>i&1),q=(P[k]>>i&1)+2*(B[k]>>i&1),a=A[j]>>i&1,b=A[k]>>i&1;
   x+=p*q+(e===3?2*a*b:0);y+=p*b+a*q;
  }
  if((x+Number(j===k))%(e===3?4:2)||y%2)return false;
 }
 return true;
}
let stage2=0,stage3=0,witness=0,raw=0;
for(let s=1;s<=4;s++){
 const z=Array(s).fill(0), n=s*(s+1)/2, O=orth(s);
 check(O.length===[0,1,2,6,48][s]);
 for(const P of O){
  let good=0;
  for(let i=0;i<1<<n;i++){
   const A=sym(s,i).map(q=>comb(P,q));
   check(valid(s,P,A,z,2));stage2++;
   const W=P.map((p,j)=>P.map((q,k)=>(((pop(p&q)+Number(j===k))/2)^dot(A[j],A[k]))&1));
   const ok=W.every((row,j)=>row[j]===0);
   if(ok){
    good++;
    let Y=Array(s).fill(0);
    for(let j=0;j<s;j++)for(let k=0;k<j;k++)if(W[k][j])Y[j]|=1<<k;
    const B=Y.map(q=>comb(P,q));
    check(valid(s,P,A,B,3));witness++;
    if(s<=3)for(let a=0;a<1<<n;a++){
     const w=sym(s,a);check(valid(s,P,A,Y.map((q,k)=>comb(P,q^w[k])),3));stage3++;
    }
   }
  }
  check(good===2**(n-s));
 }
 if(s<=2)for(const e of [2,3]){
  let hits=0;const q=1<<e;
  for(let word=0;word<q**(s*s);word++){
   const P=z.slice(),A=z.slice(),B=z.slice();
   for(let k=0;k<s*s;k++){const x=word>>(e*k)&(q-1), i=k%s,j=(k/s)|0;
    P[j]|=(x&1)<<i;A[j]|=(x>>1&1)<<i;B[j]|=(x>>2&1)<<i;}
   if(valid(s,P,A,B,e))hits++;
   raw++;
  }
  check(hits===O.length*2**(e===2?n:s*s));
 }
}
console.log({stage2,stage3,witness,raw});
```
