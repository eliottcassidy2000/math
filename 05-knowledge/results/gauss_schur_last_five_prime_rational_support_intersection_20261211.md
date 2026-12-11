# The final five-prime Schur charts fail even with arbitrary rational coefficients

[Shannon's single-support obstruction](https://github.com/eliottcassidy2000/math/commit/b538cd10aa2224c98ac69ba56862ae078ca07c45) shows that no one translated probe's occupied-support requirement can close 2310 or 4290. The full support bank behaves differently: **even granting each row arbitrary rational coefficients on its occupied sites, the row spans at 2310, 2730 and 4290 cannot have a common nonzero value under the stable occupation budget.** This strengthens the local exclusion, not the global alias classification already proved in [Riemann's note](https://github.com/eliottcassidy2000/math/commit/9e8eaaab33d515caeb41f3fb813a2aeb89446938).

Why this is the full support relaxation: for one row let W be the rational span of its occupied roots. A value A belongs to W if and only if every rational linear functional reading it nonzero also reads at least one occupied root nonzero. One direction is linearity; for the converse, a linear functional on the quotient by W separates A if A is outside. Thus requiring all such probes simultaneously is exactly the common-span test. No coefficient bounds or signs are required.

## Align two cheap rows and pass to the binary support

Keep the existing adjacent-row alignment from Riemann: for row residue i compare i−B and translate it by B. The physical centers are 0 and B. If the cost of the pair is ≤2B then their union has width ≤3B. If the two rational representations of the common A are different, their difference is a nonzero polynomial divisible by Φ_B in the shared R-spaced phase variable. Clear its denominators and make the integer coefficient vector primitive. Reducing modulo 2 leaves a nonzero multiple of Φ_B mod 2, with **no larger support**. Inseparability is irrelevant; only polynomial divisibility is used.

A nonzero mod-two word with positions S (in grid-index coordinates) costs at least Σ_(i∈S) min(|x+Ri|,|x+Ri−B|) for some offset x. The minimum in x occurs when a supported y=x+Ri hits 0 or B: between these upward bends every absolute nearest-center summand is concave, and the sum is concave. Normalize the binary word's first nonzero index to zero and enumerate all quotient bit strings of degree at most floor(3B/R)−φ(B), with constant bit one (Φ_B has constant bit one). The cheapest charges are **791>420** at (210,11), **2742>420** at (210,13), and no word at all when (330,13), since 76<80. This uses at most 512 short quotients for any chart, and never enumerates coefficient magnitudes.

Hence every pair of rows costing ≤2B must have literally identical aligned rational representations. If A is not a rational multiple of a single root, both aligned supports contain at least two sites. Each common site charges ≥B across the two centers. Thus every pair costs ≥2B. The total budget forces exact equality in every such pair and literal alignment everywhere. Iterating around all R residues would make a finite nonempty support invariant under translation by BR, impossible.

## Rule out rational single-root values by an affine binary test

If A is a nonzero rational multiple of a root, divide by the scalar and translate to normalize A=1. The integer median can then be taken modulo B, since translating by B preserves the reading. Fix it and a row cutoff C. Let x be the first row site in that interval and n its number of sites. In the aligned progression variable, the target remainder is ζ^(−x/R) (using the inverse of R mod B).

Suppose a rational representation meets the cutoff. Clear denominators in the equation, including the coefficient of the target, and make this joint integer vector primitive. If the target coefficient is even, reduction mod 2 gives a nonzero homogeneous binary relation within budget. The replay excludes these: the least pure charge is 2838 at the only parameter with a nonempty pure quotient range (B=210,R=11,C=290), and in the other two cutoff windows the polynomial degree is already too short. Thus the target coefficient is odd. The reduced support must represent the stated target remainder over F₂. Every such affine solution is its remainder plus a binary multiple of Φ_B, exactly the finite table enumerated below. This independent reduction cannot raise a row's cost. Charge C+1 to a row if there is no affine solution costing ≤C.

| B | R | cutoff C | least total rational-support lower bound | budget |
|---:|---:|---:|---:|---:|
| 210 | 11 | 290 | 2376 | 2310 |
| 210 | 13 | 305 | 3078 | 2730 |
| 330 | 13 | 513 | 5064 | 4290 |

Thus no support choice survives the full simultaneous probe test, even though every one-probe method has a strict ceiling. By the existing scale argument the obstruction lifts through all three power towers. There is no claim about arbitrary six-prime radicals.

```js
function cycl(M){
 const D={};for(let m=1;m<=M;m++)if(M%m===0){
  let f=Array(m+1).fill(0);f[0]=-1;f[m]=1;
  for(const [d,b] of Object.entries(D))if(m%d===0){
   const q=Array(f.length-b.length+1).fill(0);
   for(let i=f.length-1;i>=b.length-1;i--){
    const x=f[i],j=i-b.length+1;q[j]=x;
    if(x)for(let k=0;k<b.length;k++)f[j+k]-=x*b[k];
   }
   if(f.some(Boolean))throw Error("nonzero remainder");f=q;
  }D[m]=f;
 }return D[M];
}


function minBinaryPair(B,R){
 const F=cycl(B),d=F.length-1,n=Math.max(0,Math.floor(3*B/R)-d+1);
 let best=Infinity,w=null;
 for(let q=1;q<2**n;q+=2){
   const y=Array(d+n).fill(0);
   for(let i=0;i<n;i++)if(q>>i&1)for(let j=0;j<F.length;j++)y[i+j]^=F[j]&1;
   const S=y.flatMap((x,i)=>x?[i]:[]);
   for(const i of S)for(const c of [0,B]){
     const x=c-i*R;
     const cost=S.reduce((h,i)=>h+Math.min(Math.abs(x+i*R),Math.abs(x+i*R-B)),0);
     if(cost<best){best=cost;w=[S,x,q];}
   }
 }
 return {B,R,n,best,w};
}
for(const [b,r] of [[210,11],[210,13],[330,13]])console.log(minBinaryPair(b,r));

function rationalCert(B,R,C){
 const F=cycl(B).map(x=>x&1), d=F.length-1, V=[];
 let u=Array(d).fill(0);u[0]=1;
 for(let i=0;i<B;i++){V.push(u);const t=u.at(-1);u=[0,...u.slice(0,-1)].map((x,j)=>x^(t&F[j]));}
 const mod=(x,m)=>(x%m+m)%m;let l=1;while(R*l%B!==1)l++;
 let min=Infinity, pure=Infinity, hit=0;
 for(let c=0;c<B;c++){
    let sum=0;
    for(let r=0;r<R;r++){
      const x=c-C+mod(r-c+C,R),n=1+Math.floor((c+C-x)/R),row=V[mod(-l*x,B)];
      const W=Array.from({length:n},(_,k)=>Math.abs(x+k*R-c));let best=C+1;
      for(let q=0;q<(1<<Math.max(0,n-d));q++){
         const A=Array(Math.max(n,d)).fill(0);
         for(let j=0;j<Math.max(0,n-d);j++)if(q>>j&1)for(let i=0;i<F.length;i++)A[i+j]^=F[i];
         if(q){let z=0;for(let i=0;i<n;i++)if(A[i])z+=W[i];pure=Math.min(pure,z);}
         const P=A.map((z,i)=>z^(row[i]??0));
         if(P.slice(n).some(Boolean))continue;
         let cost=0;for(let i=0;i<n;i++)if(P[i])cost+=W[i];
         best=Math.min(best,cost);hit++;
      }
      sum+=best;
    }
    min=Math.min(min,sum);
 }
 return {B,R,C,min,pure,hit};
}
for(const [b,r,c] of [[210,11,290],[210,13,305],[330,13,513]])console.log(rationalCert(b,r,c));
```
