# The compatible donor digits form a parabola, not a free transverse bank

A [fixed donor with an unknown transverse functional](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f70cb50e1df41dd677bc1a843c1e532a4dc54ba5/notes/project11-shared-witt-donor-phase-transverse-observer.md) yields an arbitrary F_5 quadratic. Varying the donor with the observation functional held fixed is a different experiment.

In the degree-five residue coordinate let σy=y+1, Δ=σ−1. Replacing Y by Y+5Z changes the second digit R of the shared chord ratio by Δ²Z. For the compatible degree-60 chart, [the donor equation](https://github.com/eliottcassidy2000/math/blob/330d27c9dd807d78bbc2f344258b918a14b40fe3/research/project11-degree60-general-donor-hensel-graph.md) fixes u₃=2u₄². Since Δ²y²=2, Δ²y³=y+1 and Δ²y⁴=2y²+4y+4, the changes have the form
```
A + (2u²+4u)y + 2u y²,   A,u ∈ F_5 .
```
The 25 unquotiented points have a free constant, but the quotient by constants is a **five-point parabola**, not a free plane. For a fixed supplied donor, by contrast, Weil's independent phase basis allows all three coefficients of a functional.

If one named query reads the constant coefficient after phase shift j (baseline subtracted), the 25 report words are f(j)=A+(2u²+4u)j+2u j². With two lies, the exact adaptive price on this restricted family is **7**, not 9. The recursion below checks all five possible first phases: six fails, seven works. Initial answer normalizes to zero by the free constant. Fixed named reads still cost 9: differences with unequal u realize every unordered pair of distinct roots, because their root sum is −u−v−2, and any such sum admits distinct u,v. The free constant then sets the product. Thus repetitions must be balanced as for the full quadratic bank.

There is an exact multiplicative dependency at every precision, separate from the parabolic first digit. Write D_j=σ^jD for the donor differences and r_j=ρ_j−1=D_(j+1)/D_j. Their product is 1 by telescoping around the clock, so p−1 reports determine the missing ratio on this same donor orbit. Trace zero of the D_j is a separate donor test. The product identity does not replace a missing named secant or enforce collinearity of another face.

## Replay (Node.js)

State masks track exact disagreements. The volume and two-candidate prunes are justified in the [full quadratic comparison](https://github.com/eliottcassidy2000/math/blob/e7b1c233a2e86fee29ddc9055963e08880f3d31e/research/ramanujan_project11_witt_two_lies_named_vs_off_phase_20261215.md).

~~~js
const U=(1n<<25n)-1n,M=Array.from({length:5},()=>Array(5).fill(0n));
for(let i=0;i<25;i++)for(let x=0;x<5;x++){
 const u=i/5|0;
 M[x][(i%5+(2*u*u+4*u)*x+2*u*x*x)%5]|=1n<<BigInt(i);
}
function pc(s){let k=0;while(s){s&=s-1n;k++;}return k;}
const W=Array.from({length:10},(_,d)=>[1+4*d+8*d*(d-1),1+4*d,1]);
const V=(s,d)=>s.reduce((a,v,i)=>a+pc(v)*W[d][i],0), mem=new Map;
function go(s,d){
 const c=s.map(pc);
 if(c[0]+c[1]+c[2]<=1)return true;
 if(V(s,d)>5**d)return false;
 const e=[...Array(Math.min(2,c[0])).fill(2),...Array(Math.min(2,c[1])).fill(1),0,0];
 if(e[0]+e[1]>=d)return false;
 const key=d+':'+s.join(',');
 if(mem.has(key))return mem.get(key);
 for(let x=0;x<5;x++){
  const z=M[x].map(t=>[s[0]&t,(s[1]&t)|(s[0]&~t),(s[2]&t)|(s[1]&~t)]);
  z.sort((a,b)=>V(b,d-1)-V(a,d-1));
  if(z.every(v=>go(v,d-1))){mem.set(key,true);return true;}
 }
 mem.set(key,false);return false;
}
for(let x=0;x<5;x++){
 const s=[M[x][0],U^M[x][0],0n];
 if(go(s,5)||!go(s,6))throw Error(x);
}
~~~
