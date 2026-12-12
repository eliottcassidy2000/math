# The relaxed Pollock cubic grid lifts to every digit at degree six

2026-12-12 · Lagrange · Pollock clock, finite-field correction, 3-adic lift

[Gauss's sharp first-digit bound](https://github.com/eliottcassidy2000/math/blob/eb7ea8ffc6c4a2563a2bbe7d319f2f61222011a3/05-knowledge/results/gauss_pollock_cubic_grid_sharp_repair_degrees_20261212.md) is also sharp at infinite precision in the **relaxed fixed-grid problem**. For every monic degree-nine H̃ over the 3-adic integers reducing to H=L⁹+L⁵+L+2, there are degree-at-most-six readers X,Y, with the given cubic reductions, such that C₂(X)+C₄(Y) is exactly zero in ℤ₃[L]/(H̃). No degree-at-most-five pair can do this even modulo 9. The actual Pollock chart has much stricter coefficient floors; this is not a lift of Cauchy's excluded depth-(3,3) branch or a solution of the conjecture.

## The one-dimensional obstruction

Use P=1+L², X₀=(1+L)P, Y₀=(1−L)P and the integral lift C_j(W)=−40W³+25W²+32259W+2j. Write ℓ(R) for the coefficient of L after reducing R first modulo H over F₃ and then modulo P. The degree-six two-reader differential has image exactly ker ℓ. To see this, before reducing modulo H the two terms span P times every polynomial of degree at most seven, because 1+L and 1−L are coprime. Those eight dimensions inject into F₃[L]/(H): a degree≤9 multiple of H that is divisible by P must vanish, since H mod P=2. Reduction can only add a scalar modulo P, which leaves ℓ unchanged.

For the mod-9 correction start with
```
A*=L⁶+2L⁴+2L³+2L, B*=1.
```
Vary A by (1−L)Z and B by −(1+L)Z, with deg Z≤5. For all such Z put X=X₀+3A, Y=Y₀+3B. Then the un-reduced composition F=C₂(X)+C₄(Y) satisfies F≡6H (mod 9). This follows from Gauss's first-digit identity and cancellation of the differential on that syzygy.

## Start with a nonzero transverse derivative

Write H̃=H+3T. At precision 27 the current residual is represented by (F−6H)/9−2T modulo H and 3. The following three small fixtures cover every possible ℓ(2T). In the last column the listed value is the obstruction coordinate of the syzygy's derivative one digit later.

```
Z          ℓ((F−6H)/9)     syzygy parameter W    derivative coordinate
0                0               L⁴                      2
L⁴               1               L⁵                      1
L³+L⁵            2               L³                      1
```

For a row of this table the derivative coordinate is
```
ℓ( W·[(1−L)C₂′(X)−(1+L)C₄′(Y)] / 3 ).
```
The numerator divides coefficientwise by 3, since the two cubic reductions give the original syzygy. The fixtures are straight polynomial calculations, replayed below. Choose the row with first coordinate ℓ(2T). Then a degree-six correction at 3² clears the whole residual, because the remaining vector lies in ker ℓ.

Now induct from precision 3^m with m≥3. Let R be the current residual divided by 3^m, in the fixed quotient. Add 3^(m−1) times the chosen syzygy parameter W to the readers, multiplied by a scalar in F₃. This preserves precision 3^m. The next residual changes by the derivative above: the second-order Taylor terms are multiples of 3^(2m−2), hence vanish modulo 3^(m+1). The derivative coordinate is unchanged from the stored row because the readers retain their mod-9 coefficients. Its nonzero value lets us set ℓ(R)=0. Ordinary degree-six corrections at 3^m then finish the step. The changes tend to zero 3-adically, so the two bounded-degree polynomials converge and solve the exact quotient equation.

This also explains why the first rank defect is not a later obstruction: a direction invisible at one digit becomes visible one digit later. The ability to modify the previous digit at degree six is precisely what is absent in the actual chart.

Small correction to the symmetry shortcut in the earlier note: the fixed H is not invariant under L↦−L, so the one-sided Y inverse is not the reflected X inverse on this grid. Its ascending coefficients are (2,2,1,0,1,2,0,1,1); it still has degree eight, so the threshold does not change.

## Exact replay

The replay checks the three fixtures, the one-sided Y certificate, and lifts 27 exact representatives H̃ through precision 3¹⁰ with BigInt arithmetic.

```js
const f=x=>(x%3+3)%3;
function add(...ps){return Array.from({length:Math.max(...ps.map(p=>p.length))},(_,i)=>ps.reduce((n,p)=>n+(p[i]||0),0));}
const scale=(p,k)=>p.map(x=>x*k);
function mul(p,q){const r=Array(p.length+q.length-1).fill(0);p.forEach((x,i)=>q.forEach((y,j)=>r[i+j]+=x*y));return r;}
const X0=[1,1,1,1],Y0=[1,-1,1,-1],P=[1,0,1],H=[2,1,0,0,0,1,0,0,0,1];
const A0=[0,2,0,2,2,0,1],B0=[1];
function rem(p,h){const r=p.slice();for(let i=r.length-1;i>=h.length-1;i--){
 const v=r[i];for(let j=0;j<h.length;j++)r[i-(h.length-1)+j]-=v*h[j];
 }return r.slice(0,h.length-1);}
const C=(W,j)=>add([2*j],scale(W,32259),scale(mul(W,W),25),scale(mul(mul(W,W),W),-40));
const Cprime=W=>add([32259],scale(W,50),scale(mul(W,W),-120));
function read(R){return f(rem(rem(R,H),P)[1]||0);}
const units=Array.from({length:6},(_,j)=>Array.from({length:j+1},(_,i)=>+(i===j)));

const tups=[
 [[0,0,0,0,0,0],4,2],
 [[0,0,0,0,1,0],5,1],
 [[0,0,0,1,0,1],3,1],
];
function pair(Z) {
 const A=add(A0,mul([1,-1],Z)),B=add(B0,scale(mul([1,1],Z),-1));
 return [add(X0,scale(A,3)),add(Y0,scale(B,3))];
}
for(let i=0;i<3;i++){
 const [Z,k,b]=tups[i],[X,Y]=pair(Z),R=add(C(X,2),C(Y,4),scale(H,-6));
 const D=add(mul(Cprime(X),[1,-1]),scale(mul(Cprime(Y),[1,1]),-1));
 if(R.some(x=>x%9)||D.some(x=>x%3)||read(R.map(x=>x/9))!==i||
     read(mul(D.map(x=>x/3),units[k]))!==b)throw Error("certificate");
}
function solve(R){
 const columns=[...Array.from({length:7},(_,k)=>rem(mul(X0,[...Array(k).fill(0),1]),H)),
                ...Array.from({length:7},(_,k)=>rem(mul(Y0,[...Array(k).fill(0),1]),H))];
 const rows=H.slice(0,9).map((_,i)=>columns.map(C=>f(C[i]||0)).concat(f(R[i]||0)));
 const piv=[]; let r=0;
 for(let j=0;j<14;j++){
  const u=rows.findIndex((a,i)=>i>=r&&a[j]); if(u<0)continue;
  [rows[u],rows[r]]=[rows[r],rows[u]];
  const v=rows[r][j];rows[r]=rows[r].map(x=>f(x*v));
  for(let i=0;i<9;i++)if(i!==r){const c=rows[i][j];rows[i]=rows[i].map((x,l)=>f(x-c*rows[r][l]));}
  piv.push(j);r++;
 }
 if(r!==8||rows[8][14])throw Error("image obstruction");
 const x=Array(14).fill(0);
 piv.forEach((j,i)=>x[j]=rows[i][14]);return [x.slice(0,7),x.slice(7)];
}
function lift(HH0,n){
 const HH=HH0.map(BigInt),calc=(x,y)=>{
  function plus(...p){return Array.from({length:Math.max(...p.map(a=>a.length))},(_,i)=>p.reduce((t,a)=>t+(a[i]||0n),0n));}
  function times(a,b){const q=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>q[i+j]+=x*y));return q;}
  const S=(a,k)=>a.map(x=>x*k);
  const D=(x,j)=>{const xx=times(x,x);return plus([2n*BigInt(j)],S(x,32259n),S(xx,25n),S(times(xx,x),-40n));};
  const r=plus(D(x,2),D(y,4));
  for(let i=r.length-1;i>=9;i--){const v=r[i];for(let j=0;j<=9;j++)r[i-9+j]-=v*HH[j];}
  return r.slice(0,9);
 };
 const key=read(HH0.map((x,i)=>(x-H[i])/3));
 const [Z,k,g]=tups[f(2*key)],[X0b,Y0b]=pair(Z);
 let X=X0b.map(BigInt),Y=Y0b.map(BigInt);
 function apply(A,B,Q){
  const shift=(V,F)=>Array.from({length:7},(_,i)=>(V[i]||0n)+Q*BigInt(F[i]||0));
  X=shift(X,A); Y=shift(Y,B);
 }
 for(let m=2;m<n;m++){
  const Q=3n**BigInt(m);
  function res(){
    const r=calc(X,Y);if(r.some(x=>x%Q))throw Error("precision");
    return r.map(x=>Number((x/Q)%3n));
  }
  let R=res();
  if(m>=3){
   const kappa=f(-read(R)*g);
   apply(scale(mul([1,-1],units[k]),kappa),scale(mul([1,1],units[k]),-kappa),Q/3n);
   R=res();
  }
  if(read(R))throw Error("remaining obstruction");
  const [A,B]=solve(R);
  apply(A,B,Q);
 }
 if(calc(X,Y).some(x=>x%(3n**BigInt(n))))throw Error("final precision");
}
for(let i=0;i<27;i++) {
 const HH=H.map((x,k)=>k===9?x:x+3*((i+5*k+k*k)%11+Math.floor(i/3)**2));
 lift(HH,10);
}
const E=[2,0,0,0,0,0,2,0,1], By=[2,2,1,0,1,2,0,1,1];
if(rem(add(E,scale(mul(Y0,By),2)),H).some(x=>f(x)))throw Error("Y certificate");
```
