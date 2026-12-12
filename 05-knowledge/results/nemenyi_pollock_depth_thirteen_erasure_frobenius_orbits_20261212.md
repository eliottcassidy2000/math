# At most six fixed Pollock marks survive the first lift

**Result.** On Cauchy's fixed reflected depth-thirteen Pollock carrier, with both reads still having rational coefficients and the original degree caps, the two required chart equations can hold modulo nine on at most **6 of the 18** marked residue digits. In the relaxed problem retaining just the two chart equations this is sharp: any one of the three six-point Frobenius orbits can be lifted. Attainment for the full outer read or further 3-adic digits is not claimed. Nor does this constrain a *new* residue chart chosen after dropping marks.

This strengthens [Parmenides's any-two-erasures test](https://app.slack.com/archives/C0CR5PHT4LR/p1797046813344249) for the [classified reflected carrier](./cauchy_pollock_sextuple_depth_thirteen_quadratic_involution_20261212.md). It is separate from [Cauchy's full-chart depth-thirteen obstruction](./cauchy_pollock_sextuple_depth_thirteen_mod_nine_obstruction_20261212.md): the point is how many of the *fixed* marks can survive, not a new depth bound or a proof of Pollock.

## Reduce the lift to one bounded polynomial

Center the rational coordinate at the reflection point. Over the residue field, use
\[
 X=1+2Z^2+Z^4+2Z^6,\quad Y=1+Z^2+Z^4+Z^6,\quad A=1+Z^4.
\]
All indicated coefficients are also the chosen integer representatives in the formulas for X and Y modulo nine. The exact label polynomials reduce modulo nine to \(P_j(s)=s^3+5s^2+6s+4j\) for \(j=2,4\). Let
\[
 Q_0=\big(P_2(X)+P_4(Y)\big)/3\bmod 3
 =1+Z^2+2Z^4+2Z^6+Z^8+Z^{10}+2Z^{16}.
\]
The division is legal since the base chart identity holds modulo three. Every allowed rational-coefficient one-digit lift replaces \(X,Y\) by \(X+3G,Y+3J\) with \(G,J\in\mathbb F_3[Z]\), both of degree at most seven. The chart cap makes higher terms zero mod nine. Since \(P_j'(s)=s\bmod3\), the new divided defect is \(Q_0+XG+YJ\).

The common factor A gives \(XG+YJ=A W\), with \(\deg W\le9\). In fact all such W occur: \(X/A=1+2Z^2\) and \(Y/A=1-2Z^2\). Divide W by \(1+2Z^2\); the quotient fits the degree-seven cap and the degree-at-most-one remainder can use the sum of the two factors, which is the unit 2. For the upper bound it suffices that \(\deg W\le9\).

## Frobenius turns arbitrary erasures into three remainder tests

The eighteen residue digits are the roots of \(2^{-1}H_2(X)\). Over \(\mathbb F_3\) this has exactly the three monic irreducible factors
\[
 \begin{aligned}
 F_0&=Z^6+2Z^4+Z^2+1,\\
 F_+&=Z^6+2Z^4+Z^3+Z^2+Z+2,\\
 F_-&=Z^6+2Z^4+2Z^3+Z^2+2Z+2 .
 \end{aligned}
\]
Their product is \(Z^{18}+Z^{10}+Z^2+1\). Multiplication verifies the factorization, and trial division through degree three verifies irreducibility (a reducible sextic has a factor of degree at most three). The rational coefficient condition is essential: vanishing at one marked residue forces divisibility by its whole sextic. On any two touched orbits, W must be the unique residue \(-A^{-1}Q_0\) modulo their degree-twelve product. The inverse exists, since A is nonzero at the marked roots, or equivalently its gcd with each factor is one. The top coefficients of the required representatives are:
\[
\begin{array}{c|cc}
\text{product} &[Z^{10}] W &[Z^{11}] W\\
\hline
F_0F_+&2&1\\
F_0F_-&2&2\\
F_+F_-&2&0
\end{array}
\]
Each row contradicts the degree-nine cap. The table can be checked just by modular division and multiply-back, using the exact replay below. Hence a lift cannot pass at any two different Frobenius orbits, even if just one point in each was retained.

## What one orbit can actually do

For a single sextic, choose the degree-under-six remainder \(W=-A^{-1}Q_0\bmod F\) and use \(G=J=2W\), as \(X+Y=2A\). The divided defect is then zero at its six residues. The first equation \(P_2(X+3G)=0\) has a unique root above each of those residues modulo nine, because \(H_2(X)\) has distinct roots by the factorization. Evaluating the divided defect at that lifted root uses only its residue and gives zero. The second chart equation follows, since the two polynomials sum to that defect times three. This demonstrates all six simultaneously in the two-read relaxation over the degree-six unramified extension. It does not supply the outer-level polynomial.

The marked lesson agrees with the tournament dictionary: erasing labels individually does not free the conjugate coordinates of a rational lift. The correct linear work is over the three marked Frobenius orbits, not over eighteen independent scalar slots.

## Exact replay

The script computes the factors, all six remainders, the three single-orbit corrections, and irreducibility by trial division. Every coefficient calculation is in F₃ or modulo nine.

```js
const mod=(x,p=3)=>(x%p+p)%p;
const trim=A=>{while(A.length&&A.at(-1)===0)A.pop();return A;};
function add(A,B,p=3){return trim(Array.from({length:Math.max(A.length,B.length)},(_,i)=>mod((A[i]||0)+(B[i]||0),p)));}
function scale(A,c,p=3){return trim(A.map(a=>mod(a*c,p)));}
function mul(A,B,p=3){let C=Array(A.length+B.length).fill(0);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)C[i+j]=mod(C[i+j]+A[i]*B[j],p);return trim(C);}
function rem(A,B){A=A.slice();while(A.length>=B.length){const c=A.at(-1)*B.at(-1),k=A.length-B.length;for(let i=0;i<B.length;i++)A[k+i]=mod(A[k+i]-c*B[i]);trim(A);}return A;}
function P(A,j,p){return add(add(mul(mul(A,A,p),A,p),scale(mul(A,A,p),5,p),p),add(scale(A,6,p),[4*j],p),p);}
const X=[1,0,2,0,1,0,2],Y=[1,0,1,0,1,0,1],A=[1,0,0,0,1];
const K=add(P(X,2,9),P(Y,4,9),9);
if(K.some(x=>x%3))throw Error("not divisible");
const Q=K.map(x=>x/3), H=P(X,2,3),factors=[];
for(let code=0;code<729;code++){
  let c=code;const B=Array.from({length:6},()=>{const t=c%3;c=Math.floor(c/3);return t;});B.push(1);
  if(rem(H,B).length===0)factors.push(B);
}
if(factors.length!==3||rem(H,mul(mul(factors[0],factors[1]),factors[2])).length)throw Error(factors);
function solve(B){
  // Invert A by linear elimination on F3[Z]/B.
  const d=B.length-1,C=Array.from({length:d},(_,i)=>Array(d+1).fill(0));
  for(let j=0;j<d;j++){const col=rem(Array(j).fill(0).concat(A),B);for(let i=0;i<d;i++)C[i][j]=col[i]||0;}
  const rhs=rem(scale(Q,-1),B);for(let i=0;i<d;i++)C[i][d]=rhs[i]||0;
  for(let j=0;j<d;j++){
    const k=C.findIndex((row,i)=>i>=j&&row[j]);if(k<0)throw Error("singular");
    [C[j],C[k]]=[C[k],C[j]];C[j]=C[j].map(x=>mod(x*C[j][j]));
    for(let i=0;i<d;i++)if(i!==j){const v=C[i][j];C[i]=C[i].map((x,t)=>mod(x-v*C[j][t]));}
  }
  return trim(C.map(row=>row[d]));
}
const one=factors.map(solve),two=[];
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)two.push([i,j,solve(mul(factors[i],factors[j]))]);
console.log({Q,H,factors,one,two});
for(const B of factors)for(let d=1;d<=3;d++)for(let k=0;k<3**d;k++){
  let c=k;const b=Array.from({length:d},()=>{const v=c%3;c=Math.floor(c/3);return v;});b.push(1);
  if(rem(B,b).length===0)throw Error(["reducible",B,b]);
}
for(let i=0;i<factors.length;i++){
  const g=scale(one[i],2),x=add(X,scale(g,3,9),9),y=add(Y,scale(g,3,9),9);
  const R=add(P(x,2,9),P(y,4,9),9);
  if(R.some(v=>v%3)||rem(R.map(v=>v/3),factors[i]).length)throw Error(["bad lift",i]);
}
if(two.some(([, ,r])=>r.length<=10))throw Error("two factors passed");
```
