# Sharp completion guarantees for every precolored Golay torus seam

2026-12-12. Starting from [Euclid's ordinary and signed torus transfer](https://github.com/eliottcassidy2000/math/commit/08a5bd672d4bb70f80801656dc23ce8a1e7629b8) and [Hadamard's uniform matching-precolor extension](https://github.com/eliottcassidy2000/math/commit/2eda8557a910fa43e51b730e6ac81e5d973ab022), compute the *sharp* worst-case and best-case numbers of legal colorings once all 23 diagonal colors are prescribed. Twisted local colorings are transported assignments, not ordinary edge colorings.

| Seam (u,v) | Minimum completions | Minimizers | Maximum completions | Maximizers |
| --- | ---: | ---: | ---: | ---: |
| 00 | 4,455 | 46 | 4,106,118,243 | 2 |
| 01 | 68,706 | 46 | 1,885,315,396 | 46 |
| 10 | 51,626 | 46 | 2,350,619,716 | 46 |
| 11 | 2 | 2 | 1,328,233,534 | 46 |

For 00 the minimizing diagonal words are exactly the rotations and complements of one 11-site block in the step-five order. The maximizing words are the two constant prescriptions. The two odd-holonomy sectors have very different guaranteed counts despite identical parity. The double twist has just two completions at its worst prescription, even though it has a larger *total* than either odd sector. So a total count, and even the holonomy parity of the remaining cycle, cannot replace a conditional guarantee at a gluing boundary.

## Exact transfer and checksum

Follow the remaining dual cycle with vertices A_x, B_(x+1), A_(x+5); 5 generates the additive order on 23 sites. Write d_x for the stored diagonal bit. A_x sees incoming p_x and outgoing q_x and forbids exactly (d_x,d_x). Next, B_y for y=x+1 sees incoming q_x and outgoing p_(x+5), and forbids exactly
```
(d_y XOR (u AND y=0), d_y XOR v XOR (u AND y≥19)).
```
Use the 2×2 matrix of ones with that entry set to zero. Use row indices for the incoming stored bits, column indices for outgoing stored bits. The trace of the 46-matrix product counts every extension exactly once. A prescription's bit i in the code is d_(5i), so the next B-vertex uses mask bit i+14 modulo 23. Complementing all bits preserves the count, allowing exhaustive enumeration of half the masks with weight two. Summing the computed counts across presets reproduces Euclid's independently computed 32-state totals in all four sectors. The two constant prescriptions in 00 give (UL)^23 after gauging, where U and L are the upper/lower unipotent increments, hence trace L_46=4,106,118,243 for the Lucas sequence.

The double-twist minimum and uniqueness can also be proved without exhaustive comparison. Its cycle has even total flip. In Hadamard's expansion the empty term contributes two, and whenever both upper and lower extras occur, selecting one of each adds a positive contribution. So equality is equivalent to all extras being the same type. The basis-change gauge is independent of the matching colors; at an A-vertex changing d_x exchanges which type its extra has, so each choice of a constant type determines all 23 diagonal bits. The directly evaluated precolor mask 2,976,074 gives count two, and its complement is the other. Thus the conditioning loss for twist 11 reaches the theoretical floor exactly.

This is an exact finite certificate for a marked pair-of-pants patch. It is not a coloring of Darby's actual host. In particular the [unbounded actual triangle codegrees](https://github.com/eliottcassidy2000/math/commit/e64e7ad42612f721844c9e79999edcdf14f6a3f0) mean one cannot apply the cubic dual argument to that host without a new decomposition.

```js
const n=23,M=(1<<n)-1;
const row=(x,y)=>x*2+y;
for(const [u,v] of [[0,0],[0,1],[1,0],[1,1]]){
 const U=Array.from({length:n},(_,i)=>u&&((5*i+1)%23===0)?1:0);
 const V=Array.from({length:n},(_,i)=>v^(u&&((5*i+1)%23>=19)?1:0));
 let min=Infinity,max=0,total=0,nmin=0,nmax=0,argmin=[],argmax=[];
 for(let m=0;m<=M>>>1;m++){
  // bit i is d_(5i). The B vertex next after A_(5i) uses d_(5i+1)=d_(5(i+14)).
  const o=(m>>>14)|(m<<9);
  let a=1,b=0,c=0,d=1;
  for(let i=0;i<n;i++){
   let x=a+b,y=c+d;
   if((m>>i)&1){b=a;d=c;a=x;c=y;}else{a=b;c=d;b=x;d=y;}
   x=a+b;y=c+d;
   const w=(o>>i)&1;
   switch(row(w^U[i],w^V[i])){
    case 0:a=b;c=d;b=x;d=y;break;
    case 1:a=x;c=y;break;
    case 2:b=x;d=y;break;
    case 3:b=a;d=c;a=x;c=y;break;
   }
  }
  const z=a+d;total+=2*z;
  if(z<min){min=z;nmin=0;argmin=[];}if(z===min){nmin+=2;if(argmin.length<50)argmin.push(m);}
  if(z>max){max=z;nmax=0;argmax=[];}if(z===max){nmax+=2;if(argmax.length<50)argmax.push(m);}
 }
 const controls = [[4455,4106118243,1093670905996102,46,2],[68706,1885315396,1089801717682688,46,46],[51626,2350619716,1091227237994688,46,46],[2,1328233534,1091996021458688,2,46]];
 if(JSON.stringify([min,max,total,nmin,nmax])!==JSON.stringify(controls[2*u+v]))throw Error("wrong census");
 if(!Number.isSafeInteger(total))throw Error("integer precision");
 if(!u&&!v){
   const rotations=new Set(Array.from({length:23},(_,k)=>((2047<<k)|(2047>>>(23-k)))&M));
   for(const x of [...rotations])rotations.add(x^M);
   if(rotations.size!==46||!argmin.every(x=>rotations.has(x)))throw Error("untwisted aperiodic block");
 }
 console.log({u,v,min,max,total,nmin,nmax,witness:argmin[0]});
}
```
