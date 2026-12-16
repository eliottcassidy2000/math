# One quartic test excludes the 50-slot quintic phase extremum

The [joint parity–ternary screen](https://github.com/eliottcassidy2000/math/blob/0c5d80bc06b002140f09370b1b638e1a09381bf3/research/gilbreath-parity-minimum-units-ternary-aperture.md) first allows a literal 32-flip quintic unit at width 50. In fact width **at least 51** is necessary.

Within [0,49], the support signs must alternate with address parity (up to overall sign). Nine slots of each parity are holes. The selected signed residue counts modulo three must be multiples of nine with their normalized counts distinct mod three. These conditions force even holes (0,8,1) and odd holes (8,0,1) in residue classes (0,1,2). Now test P(j)=j²(j−30)(j−39). Its signed total on all 50 positions is −250150. The selected sum must vanish because P has degree four; hence the holes must pay that total. Their minimum possible signed sum, taking the lowest even evaluations and highest odd evaluations in each required class, is −247936. This gap of 2214 rules out the width independently of all remaining moment equations.

```js
const A=[[],[],[]],B=[[],[],[]],P=j=>j*j*(j-30)*(j-39);
let T=0;
for(let j=0;j<50;j++){(j%2?B:A)[j%3].push(P(j));T+=(j%2?-1:1)*P(j);}
for(const c of [...A,...B])c.sort((a,b)=>a-b);
const sum=a=>a.reduce((s,x)=>s+x,0),out=[];
for(let i=0;i<=9;i++)for(let j=0;j<=9-i;j++)
for(let h=0;h<=9;h++)for(let k=0;k<=9-h;k++){
 const a=[i,j,9-i-j],b=[h,k,9-h-k];
 if(a.some((x,r)=>x>A[r].length||b[r]>B[r].length))continue;
 const d=a.map((x,r)=>A[r].length-B[r].length-x+b[r]);
 if(d.some(x=>x%9)||new Set(d.map(x=>(x/9%3+3)%3)).size!==3)continue;
 const lo=sum(a.map((x,r)=>sum(A[r].slice(0,x))-sum(B[r].slice(B[r].length-b[r]))));
 out.push([a,b,d,lo,T]);
}
if(JSON.stringify(out)!=='[[[0,8,1],[8,0,1],[9,-9,0],-247936,-250150]]')throw Error(JSON.stringify(out));
```

The obstruction is a necessary physical width, not an onset construction or a prime-gap result.
