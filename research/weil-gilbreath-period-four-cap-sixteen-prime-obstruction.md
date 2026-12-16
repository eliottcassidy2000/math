# No cap-16 four-periodic reflected Gilbreath core has a prime-compatible row

Start with the [period-four reflected-core census](https://github.com/eliottcassidy2000/abstract-structures/blob/aead597d955f3734831b261c091e05921e01a906/abstract-concepts/gilbreath-reflected-period-four-core-sharp-height-sixteen.md). At height at most 16 the three head columns of any genuinely four-periodic reflected half-line with the specified phase are forced:
    
    (0,1,1,0), (0,1,2,1), (1,1,3,3).
    
The entries in each column are ordered by the time phase. This note proves that **no phase of any cap-16 continuation of that head** can have its first eight half-gaps become gaps of primes greater than 3, even nonconsecutive, after any uniform integer translation. Unlike [the earlier test of two explicit constructions](https://github.com/eliottcassidy2000/math/blob/8860fd60f43fdd44d7b0be031300810393c535d0/research/weil-gilbreath-reflected-lift-dyadic-prime-wheel-obstruction.md), this uses no zero plateau and imposes no choice of even tail. The check actually allows all local finite column continuations, even those that cannot continue forever.

A column v has next column w with w_t=v_t±v_(t−1), with plus forced if v_(t−1) is odd. This is exactly the reverse local abs-difference equation with no odd downward drop. After the head every column is even. Fix a phase t, the residue a of the common translation mod 3, and the residue r of the leftmost prime, either 1 or 2. Reading half-gap value w_t changes r to r+2(a+w_t) mod 3. Kill the state immediately if it reaches zero. Enumerating the local successors and this residue gives the following number of (a,initial residue) choices for which *some* continuation survives h additional even columns:

| phase | h=0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| 1 | 2 | 1 | 1 | 1 | 1 | 0 |
| 2 | 3 | 3 | 3 | 2 | 0 | 0 |
| 3 | 2 | 1 | 1 | 1 | 0 | 0 |

The first even column is forced (4,2,4,6) by the odd rises. In phase 1, for example, the head consists of three ones so a=2 is forced; some finite padding survives, but all fail before the fifth even column. Check:

```js
const H=[[0,1,1,0],[0,1,2,1],[1,1,3,3]];
function next(v,odd){
 const a=new Map();
 for(let m=0;m<16;m++){
   const w=v.map((x,i)=>x+(((m>>i&1)||(odd&&v[(i+3)%4]%2))?1:-1)*v[(i+3)%4]);
   if(w.every(x=>x>=0&&x<=16))a.set(w.join(),w);
 }
 return [...a.values()];
}
const T=[0,1,2,3].map(t=>Array.from({length:6},(_,k)=>{
 let n=0;
 for(let a=0;a<3;a++)for(let s=1;s<3;s++){
   let r=s;for(const w of H){r=(r+2*(a+w[t]))%3;if(!r)break;}
   if(!r)continue;
   function ok(v,r,k){
     if(!k)return true;
     const z=(r+2*(a+v[t]))%3;
     return !!z&&(k===1||next(v,false).some(w=>ok(w,z,k-1)));
   }
   if(next(H[2],true).some(v=>ok(v,r,k)))n++;
 }
 return n;
}));
if(JSON.stringify(T)!=="[[1,0,0,0,0,0],[2,1,1,1,1,0],[3,3,3,2,0,0],[2,1,1,1,0,0]]")
 throw Error("Prime compatibility census");
```

The necessary obstruction uses the actual prime condition, not a growth bound or an independence heuristic. It applies to finite seeds whose head and next five columns match this cyclic core, regardless of the rest of their row or a distant terminal patch. It does not cover longer periods, higher caps, or arbitrary reflected prime windows. The interaction is like the [raw-parity calibration check](https://github.com/eliottcassidy2000/math/blob/7ce90f699b5641da0305edb492bba15070dd37f7/research/weil-collatz-thirty-wrap-petersen-no-uniform-raw-baseline.md): record residue as part of the state before projecting to an incidence pattern.
