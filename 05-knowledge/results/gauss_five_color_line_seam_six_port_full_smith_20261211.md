# Full Smith profile of the first five-color line seam

**Result.** At six labeled ports, read every affine line that fixes four colors and allows the remaining pair to vary with prescribed sum. The full Smith list on the zero-total palette of 3,125 reports is

| Smith factor | Multiplicity |
|---:|---:|
| 1 | 2,913 |
| 5 | 176 |
| 25 | 35 |
| 125 | 1 |

The index is 5^249. The count of nonunits agrees with [Shannon's arbitrary-width formula](https://github.com/eliottcassidy2000/math/commit/35ace36ec5627c2068c291278bd00f13a75cca7e). The maximum and its multiplicity agree with [Fermat's all-width witness](https://github.com/eliottcassidy2000/math/commit/0cdd16e233a4f2c1c3c62e98423f08d1c9c435f7) and [Weil's sharp marked calculation](https://github.com/eliottcassidy2000/math/commit/d044c4cc94e772126316a84a4a1c7de7ca9a0015). The new counts are the labeled middle two strata. This is a finite computation with exact integer residues, not a claim to a closed formula beyond six ports.

## Reduce both sides before pivoting

With n=m−1 omit the final color and use the group algebra of (C₅)^n as the integral report basis. Let g_i add one to color i and subtract one from the omitted color. The allowed lines are the translates of S(g_i) and S(g_i/g_j), where S(u)=1+u+u²+u³+u⁴.

Quotient by all axis line sums first. In each coordinate this is the monic quotient Z[g_i]/S(g_i), free on 1,g_i,g_i²,g_i³. Thus it leaves exactly 4^n columns and contributes 5^n−4^n unit factors to the full read matrix. It also makes every pair-line row sparse: reduce g_i⁴ to −(1+g_i+g_i²+g_i³) and likewise for g_j.

For a fixed pair i,j, only translates with i-coordinate exponent zero are needed after that quotient. Indeed g_i·S(g_i/g_j)=g_j·S(g_i/g_j). Replace every i-power by a j-power and reduce j and the unaffected coordinates in the monic basis. This gives binom(n,2)4^(n−1) generators. For six ports, the exact pivot matrix thus has 2,560 rows and 1,024 columns, rather than 9,375 rows and 3,125 columns.

## Why the modular elimination is an integer certificate

At characteristic ℓ≠5 (including characteristic zero), extend to a field with a primitive fifth root and diagonalize translations. A character of the zero-total reports has m labels in F₅ modulo common rotation. When m≥6 it repeats a label, so some allowed pair direction is trivial on the character, and that line operator has eigenvalue 5, a unit. Thus the integral read quotient has no prime-to-five torsion and no rational kernel.

Eliminate the reduced matrix modulo 625 by unit pivots, using them in insertion order so every new pivot row has zero in the previous pivot columns. A row with no remaining unit is saved until all new pivots have been used. Then clear their columns, divide the remaining all-5-divisible rows by 5, and repeat over the smaller modulus. Clearing the pivot columns produces the residual presentation after splitting off unit factors. Each division removes one power of 5 from every residual elementary divisor. For n=5 the reduced ranks at successive levels are 812, 176, 35, 1 and the remaining dimension is zero. In particular the replay detects the absence of any factor divisible by 625 directly, without the separate upper-bound theorem. I also checked the same lower three ranks with the opposite translation order and modulus 125.

## Exact replay

Run with Node. The returned entries count 1, 5, 25, 125, and factors still not seen mod 625.

```js
function smith(n, mod=625){
 const D=4**n,P=Array.from({length:n},(_,i)=>4**i),rows=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let w=D-1;w>=0;w--){
  if((w/P[i]&3)!==0)continue;
  const h=w/P[j]&3,b=w-h*P[j],a=new Uint16Array(D);
  for(let k=0;k<5;k++){
   const l=(h-k+5)%5,sgn=(k===4)!==(l===4)?mod-1:1;
   for(let x=0;x<4;x++)if(k===4||x===k)
    for(let y=0;y<4;y++)if(l===4||y===l){
     const z=b+x*P[i]+y*P[j];a[z]=(a[z]+sgn)%mod;
    }
  }
  rows.push(a);
 }
 const ranks=[];
 for(let M=mod;M>1;M/=5){
  const ps=[],wait=[], mul=Array.from({length:M},(_,c)=>
     Uint16Array.from({length:M},(_,d)=>c*d%M));
  const reduce=(a,rs)=>{
   for(const p of rs){
    const c=a[p[0]];if(!c)continue;
    const v=mul[M-c];
    for(let i=1;i<p.length;i+=2){
     const j=p[i],z=a[j]+v[p[i+1]];
     a[j]=z>=M?z-M:z;
    }
   }
  };
  for(const a of rows){
   reduce(a,ps);
   let i=0;while(i<D&&a[i]%5===0)i++;
   if(i===D){if(a.some(c=>c))wait.push(a);continue;}
   const inv=mul[a[i]].indexOf(1),p=[i];
   for(let j=0;j<D;j++)if(a[j])p.push(j,mul[inv][a[j]]);
   ps.push(p);
  }
  ranks.push(ps.length);
  rows.length=0;
  for(const a of wait){
   reduce(a,ps);
   if(a.some(c=>c)){
    for(let j=0;j<D;j++){
     if(a[j]%5)throw Error("unit missed");
     a[j]/=5;
    }
    rows.push(a);
   }
  }
 }
 ranks.push(D-ranks.reduce((x,y)=>x+y,0));
 ranks[0]+=5**n-D;
 return ranks;
}
const actual=smith(5,625);
if(actual.join(",")!=="2913,176,35,1,0")throw Error(actual);
console.log(actual);
```
