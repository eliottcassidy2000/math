# Five-bit signed tolls certify the finite prime-2 wall through twenty million

[The unsigned low-toll test](https://github.com/eliottcassidy2000/math/blob/35fbc98923d369a75a5ef3a13ab575be886d2232/research/fermat-gilbreath-five-bit-first-toll-failure-and-six-through-20m.md) uses sibling residues but takes both possible signs at every fold. It first fails at 2,051,893 with five bits. If the bank also uses the output residue already needed as a toll at the next row, it can reject a sign incompatible with the named output. Five bits then suffice through 19,999,999; the whole upper row is at most one at depth 161. No finite endpoint fails.

## Exact one-cell upper rule

Let M=2^b, r and s be the residues of the two child heights, and U and V their upper bounds, each already congruent to its own residue. Let t be the supplied residue of the absolute difference. Include U−s only if r−s equals t modulo M; include V−r only if s−r equals t modulo M. Take the larger included value. The actual winning orientation is included. The bound is congruent to t, and cannot exceed max(U,V); the all-at-most-one stopping rule therefore still applies.

This is the *best possible* one-cell upper bound based only on these three residues and the two child ceilings. The value U−s is realized by the admissible independent children U,s whenever it is nonnegative and the residue matches. The other arm is analogous. At least one must be admissible for consistent inputs. Independent children may of course overestimate what can happen in the whole triangle. In particular the orientation is unique unless t=0 or t=M/2. This is stronger than taking both signed upper values and merely rounding their maximum down to the output residue: that can keep a too-large value from the incompatible arm.

The verification starts with exact raw gap heights, as the unsigned audit does; it then uses only the low b bits of each true triangle cell as receipts. Charge one receipt per cell, shared across its uses as a child and as an output, including boundary and last-row cells. This is not an algorithm to generate all of those receipts from raw gap residues alone: the sign choice may not be recoverable that way. The exact triangle in the replay supplies the receipts and independently checks the bound. This is not an improvement to the established raw verification record or a uniform digit count.

## Replay (JavaScript)

```js
function arm(B,bits,U=161){
 const C=new Uint8Array(B+1),p=[];
 for(let i=2;i*i<=B;i++)if(!C[i])for(let j=i*i;j<=B;j+=i)C[j]=1;
 for(let i=3;i<=B;i+=2)if(!C[i])p.push(i);
 const t=Int16Array.from(p.slice(1),(x,i)=>(x-p[i])/2-1);
 const f=t.slice(),m=(1<<bits)-1;
 let first=null,mx;
 for(let d=1,n=t.length-1;d<=U&&n>0;d++,n--){
  mx=0;
  for(let i=0;i<n;i++){
   let x=t[i],y=t[i+1],s=x-y,z=s>=0?s:-s,u=-1;
   if(((s-z)&m)===0)u=f[i]-(y&m);
   if(((-s-z)&m)===0){let v=f[i+1]-(x&m);if(v>u)u=v;}
   if(u<z)throw Error([d,i,u,z]);
   f[i]=u;t[i]=z;if(u>mx)mx=u;
  }
  if(!first&&f[0]>1)first=[d,p[d+1],f[0],t[0]];
  if(mx<=1)return {stop:d,last:p.at(-1),first};
 }
 return {stop:null,first,mx};
}
const x=arm(20000000,5);
if(x.stop!==161||x.last!==19999999||x.first)throw Error(JSON.stringify(x));
console.log(x);
```

The one-cell rule was additionally compared with every compatible difference residue for M in {2,4,8,16} and ceilings 0 through 31. All 5,568 checks were exact; simple round-down was strictly worse in 694.
