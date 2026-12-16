# The missing sixth prime gap has exact small-divisor certificate cutoffs

The [finite consecutive scan](https://github.com/eliottcassidy2000/math/blob/d3aef8642347298e7fa2b15337c7a84cebc7c28c/research/weil-gilbreath-cap-eighteen-consecutive-prime-prefix.md) has 36 starts surviving the mod-3 sixth endpoint filter, all at a=3 or a=6. Those are the only two gap translations considered here. We ask a different question: for each translation, how small can the largest named prime divisor be in a CRT certificate that would clear *the entire sixth gap*, without hitting any of the seven endpoints?

| Half-gap translation a | Sixth endpoints relative to start | Sharp largest divisor |
| --- | --- | --- |
| 3 | 64, 106 | 29 |
| 6 | 94, 142 | 31 |

The starting number is odd, so every odd offset is even as an integer position and gets divisor 2. The interior even offsets must be assigned to odd primes. Each prime p offers one residue r of offsets, since the start is fixed modulo p, and r must avoid all seven endpoint residues. The recurrence accumulates the union of these residue masks. It includes an unused prime: assigning any allowed residue only increases the union and cannot hit an endpoint. For example at a=3 use residues (p:r) 3:2, 5:2, 7:3, 11:1, 13:5, 17:5, 19:8, 23:7, 29:1. At a=6 one solution is 3:2, 5:1, 7:6, 11:3, 13:10, 17:10, 19:5, 23:16, 29:4, 31:6. Setting the start to −r modulo p realizes each mask simultaneously by CRT.

This does **not** say that all seven endpoints are prime anywhere on those progressions, or that the earlier five gaps are clear. It shows that local primality screening and a certificate covering the whole missing sixth interval are compatible, at a sharp divisor cap for these two shifts. In particular no claim of a global obstruction follows from the finite scan.

```js
const P=[3,5,7,11,13,17,19,23,29,31];
function test(a,cap){
 let m=[0];for(const b of [0,2,7,8,0,18])m.push(m.at(-1)+2*(a+b));
 let out=[];for(let j=m[5]+2;j<m[6];j+=2)out.push(j);
 let dp=new Map([[0n,[]]]);
 for(const p of P.filter(p=>p<=cap)){
  const D=new Map();
  for(let r=0;r<p;r++)if(m.every(x=>x%p!==r)){
   const b=out.reduce((s,x,i)=>x%p===r?s|1n<<BigInt(i):s,0n);
   for(const [s,L] of dp)if(!D.has(s|b))D.set(s|b,[...L,[p,r]]);
  }
  dp=D;
 }
 const full=(1n<<BigInt(out.length))-1n;
 return dp.get(full)??null;
}
if(test(3,23)!==null||test(6,29)!==null||!test(3,29)||!test(6,31))throw Error('cutoffs');
```
