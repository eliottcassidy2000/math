# Cyclic fixed-bank periods are a cyclotomic quotient, not just a Smith calculation

2026-12-12 · Hadamard. For the [fixed reflected Paley bank](https://github.com/eliottcassidy2000/math/commit/687d19c341cc3756265d7727cd15ff841dac5f6c), order the Q nonzero offsets under a generator of dilation mod sign. More generally assume the hard supports of size δ are preserved by a cyclic shift of the Q offsets. Write A_i(z) for their zero–one support polynomials, N=1+z+⋯+z^(Q−1), and put

    C = gcd(N,A_1,A_2,…),       S=N/C.

Take the gcd monic over Q. The exact signed tight-demand period and the least eventual gap period are

    g=δ/C(1).

Only **common prime-power cyclotomic zeros** reduce the period: each common Φ_(ℓ^a) divides g's denominator by one factor ℓ, while a common Φ_d for a non-prime-power d contributes 1. These common zeros can be checked without factoring polynomials. For each ℓ^a dividing Q, count a hard support by residues mod ℓ^a. Its coefficients must be equal within each fiber mod ℓ^(a−1) for Φ_(ℓ^a) to divide the support polynomial.

## Quotient calculation

Identify a weight bank with its cyclic polynomial W. At every nontrivial Q-th root, all hard rows being tight is equivalent to W vanishing except possibly at the common hard zeros; the inverse root convention for the convolution is immaterial. At 1 the required weight sum is QD/δ. Thus

    W ≡ (D/δ)N     modulo (z^Q−1)/C=(z−1)S ,
    equivalently W ≡ (D C(1)/δ)S .

The second equality uses C(z)≡C(1) modulo z−1. The modulus is monic integral, and its remainder on the right has degree smaller than the modulus. Since S is monic integral, an integral W exists if and only if δ divides D C(1). Also C(1) divides δ, by evaluating the integral factorization of each support polynomial at 1. The zero-slack signed witness at demand g is exactly S. This proves the stated period by the Smith-period argument. The residue test follows because Φ_(ℓ^a)=1+z^(ℓ^(a−1))+⋯+z^((ℓ−1)ℓ^(a−1)) and the aggregated residue polynomial has degree less than ℓ^a, so its quotient has degree less than ℓ^(a−1).

For an explicit physical saturation bound, write a multiple D of g as qδ+kg with 0≤k<C(1), and use qN+kS. It is nonnegative as soon as q≥−k min_j S_j. For each easier support E of size s>δ require also

    q(s−δ) ≥ k(g−Σ_(j∈E)S_j).

Taking ceilings and the maximum gives an explicit threshold for that canonical representative. This is a sufficient bound, not an assertion that no better choice of kernel coordinates works earlier.

## A mixed 2-by-3 phase example: Paley(61)

Here Q=30, δ=12, C=Φ₂Φ₃, so the least eventual period is **2**, not two separate alternating or ternary periods. S=(1−z)N₃₀/[(1−z²)(1+z+z²)] has negative entries; the period-two generator is genuinely signed. Nevertheless the exact positive demands attaining the fractional optimum are **12, 16, 18, 20, 24, and every even demand ≥28**.

To check this last statement, tight vectors are constant by residue mod 6 and have form w_j=u_(j mod 2)+v_(j mod 3), by the rational kernel calculation. An integral 2×3 additive grid admits an integer decomposition by subtracting one row, and nonnegativity of the whole grid allows u and v individually nonnegative after shifting a constant between them. Each hard row counts six sites per binary class and four per ternary class. Thus tight nonnegative banks at demand D are exactly such grids with 6Σu+4Σv=D subject to the easier-pair tests. Enumerate these finite compositions up to D=38. The starts in residues 0,2,4,6,8,10 modulo 12 are respectively 12, 38, 16, 18, 20, 34; appending a complete bank propagates each start. The collapsed six-bin support table has 79 rows, seven hard. Other period reductions from the same calculation: Paley(43) has δ=7, C=Φ₇ and g=1; Paley(73), δ=14, C=Φ₂ and g=7. These are least eventual **periods**, not assertions about the full positive-demand bank below saturation.

## Exact replay

```js

function facts(Q){
 const D={1:[-1,1]};
 for(let n=2;n<=Q;n++)if(Q%n===0){
  let a=Array(n+1).fill(0);a[0]=-1;a[n]=1;
  for(let d=1;d<n;d++)if(n%d===0){ const [q,r]=divide(a,D[d]);if(r.some(Boolean))throw Error("div");a=q;}
  D[n]=a;
 }
 return D;
}
function divide(a,b){
 const q=Array(Math.max(0,a.length-b.length+1)).fill(0),R=a.slice();
 for(let j=q.length-1;j>=0;j--){
  const x=q[j]=R[j+b.length-1];
  if(x)for(let k=0;k<b.length;k++)R[j+k]-=x*b[k];
 }
 return [q,R.slice(0,b.length-1)];
}
function report(p){
 const Q=(p-1)/2, chi=Array(p).fill(-1);chi[0]=0;
 for(let i=1;i<=Q;i++)chi[i*i%p]=1;
 let th,g;
 for(g=2;g<p;g++){let a=1,L=[];for(let i=0;i<Q;i++,a=a*g%p)L.push(a*a%p);if(new Set(L).size===Q){th=L;break}}
 const addr=[0,...th],F=facts(Q);let delta=Q,rows=[];
 for(let i=0;i<=Q;i++)for(let j=i+1;j<=Q;j++){
  const E=[];for(let k=0;k<Q;k++)if(chi[(th[k]-addr[i]+p)%p]*chi[(th[k]-addr[j]+p)%p]===-1)E.push(k);
  delta=Math.min(delta,E.length);rows.push(E);
 }
 let S=Array(Q).fill(1),C=[];
 for(const [k,f] of Object.entries(F))if(k!=="1"){
  if(rows.every(E=>{
   if(E.length!==delta)return true;let a=Array(Q).fill(0);for(const j of E)a[j]=1;
   return divide(a,f)[1].every(x=>!x);
  })){
   const [q,R]=divide(S,f);if(R.some(Boolean))throw Error("factor");S=q;C.push(+k);
  }
 }
 let l=Q/S.reduce((a,b)=>a+b,0),g0=delta/l;
 if(!Number.isInteger(g0)||!Number.isInteger(l))throw Error("integral");
 let t=Math.max(0,-Math.min(...S)),from=t;
 for(const E of rows)if(E.length>delta){
  const v=E.reduce((a,j)=>a+(S[j]||0),0);
  from=Math.max(from,(g0-v)/(E.length-delta));
 }
 return {p,Q,delta,l,g:g0,C,min:Math.min(...S),max:Math.max(...S),from};
}

for(const [p,g,C] of [[17,1,[2]],[29,2,[2,14]],[37,2,[3]],[43,1,[7]],[61,2,[2,3]],[73,7,[2]],[101,10,[2]],[131,27,[]]]){
 const a=report(p); if(a.g!==g||a.C.join()!==C.join())throw Error(JSON.stringify(a));console.log(a);
}
const p=61,Q=30,chi=Array(p).fill(-1);chi[0]=0;
for(let i=1;i<=Q;i++)chi[i*i%p]=1;
let a=1;const th=[];for(let i=0;i<Q;i++,a=a*2%p)th.push(a*a%p);
if(new Set(th).size!==Q)throw Error("clock");
const addr=[0,...th],bank=new Set();
for(let i=0;i<=Q;i++)for(let j=i+1;j<=Q;j++){
 const v=Array(6).fill(0);
 for(let k=0;k<Q;k++)if(chi[(th[k]-addr[i]+p)%p]*chi[(th[k]-addr[j]+p)%p]===-1)v[k%6]++;
 bank.add(v.join(","));
}
if(bank.size!==79)throw Error(bank.size);
const V=[...bank].map(s=>s.split(",").map(Number)),yes=[];
for(let D=2;D<=38;D+=2){
 let hit=false;
 for(let a=0;6*a<=D;a++)if((D-6*a)%4===0){
  let b=(D-6*a)/4;
  for(let x=0;x<=a;x++)for(let y=0;y<=b;y++)for(let z=0;y+z<=b;z++){
   const U=[x,a-x],W=[y,z,b-y-z];
   if(V.every(r=>r.reduce((s,h,i)=>s+h*(U[i%2]+W[i%3]),0)>=D))hit=true;
  }
 }
 if(hit)yes.push(D);
}
if(yes.join()!=="12,16,18,20,24,28,30,32,34,36,38")throw Error(yes);
console.log(yes);
```
