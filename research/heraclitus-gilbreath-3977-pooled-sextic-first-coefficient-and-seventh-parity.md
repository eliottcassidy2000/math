# The isolated Gilbreath apex: pooled degree six first needs an odd coefficient nine; degree seven never hides

Keep the actual modulo-1155 site labels at the 159,999,997 anchor, require moments 0–3 in each eight-gap block, and isolate the normalized parity flip at width 3977 through width 4080. [Parmenides' example](https://github.com/eliottcassidy2000/abstract-structures/blob/642592b10afb0568f9293dcd9f9f3d4528b7d066/abstract-concepts/gilbreath-isolated-apex-actual-residue-pooled-quintic-sharp-cap.md) also hides the pooled moments 4 and 5 at cap 3506. [Weil's full-cap obstruction](https://github.com/eliottcassidy2000/math/commit/f34f4b61a01f23f981fd68e59f660f1071da2c2f) shows that 4, 5 and 6 cannot all be hidden if the absolute normalized differences are at most seven.

**The next odd coefficient, nine, suffices.** The witness below hides pooled moments 4, 5 and 6, as well as the required local moments. It uses precisely the forced parity support, in the thirteen final eight-gap blocks. Its sharp cap *for this particular witness* is 10,398 with the actual residues (uniform cap 11,550 with arbitrary residues). This exceeds the independently certified integer cooling cap 8,192, so the result at 10,398 is for normalized parity only. It is not an assertion of a minimal actual-residue cap or of prime adjacency.

**No cap at all can hide the seventh pooled moment in addition to 0–6.** On the 104-site affected tail, divide the raw differences by the odd modulus. Every resulting coefficient is odd. The seventh *binomial* moment is therefore congruent to Σ_(j=0)^103 binom(j,7)=binom(104,8) mod 2. The latter is odd: the 8 bit is set in 104. Equality of all pooled ordinary moments through seven would imply equality of the binomial moments over Q, contradicting this exact integer parity. This argument is independent of any finite search or cap.

## Witness and finite replay

Construct the profiles so that the whole 104-vector is antisymmetric under reversal, with local cubic cancellation. After centering at 51.5 all even pooled moments vanish automatically; match the fifth centered moment by adding the contributions of six reflected pairs and the middle block. With f_b(X)=(1−X)^4 Q_b(X) on block b, that centered condition, after division by a nonzero constant, is Σ_b [Q'_b(1)+(8b−49.5)Q_b(1)]=0. A finite one-dimensional sum search supplies the following concrete witness; the verification of the witness does not require that search.

```js
const C=[[1,-3,3,-1,-1,3,-3,1],[-1,1,3,-3,-3,3,1,-1],[-1,3,-3,3,-7,9,-5,1],[-3,9,-7,-1,-1,7,-5,1],[1,-1,-1,-3,7,1,-7,3],[3,-5,-3,5,5,-3,-5,3],[-1,3,-1,-5,5,1,-3,1],[-3,5,3,-5,-5,3,5,-3],[-3,7,-1,-7,3,1,1,-1],[-1,5,-7,1,1,7,-9,3],[-1,5,-9,7,-3,3,-3,1],[1,-1,-3,3,3,-3,-1,1],[-1,3,-3,1,1,-3,3,-1]];
const c=C.flat(), M=1155, start=159999997,end=160076647;
const sums=(a,k)=>a.reduce((s,v,j)=>s+BigInt(v)*BigInt(j)**BigInt(k),0n);
if(C.length!==13||C.some(a=>a.length!==8 || a.some(v=>Math.abs(v)%2!==1)
  ||[0,1,2,3].some(k=>sums(a,k)!==0n)))throw Error("block");
if(Math.max(...c.map(Math.abs))!==9 ||
  [0,1,2,3,4,5,6].some(k=>sums(c,k)!==0n) ||
  sums(c,7)!==306840240n)throw Error("pool");
const p=new Uint8Array(Math.floor(Math.sqrt(end))+1).fill(1);
p[0]=p[1]=0;
for(let i=2;i*i<p.length;i++)if(p[i])for(let j=i*i;j<p.length;j+=i)p[j]=0;
const a=new Uint8Array(end-start+1).fill(1);
for(let i=2;i<p.length;i++)if(p[i])for(let j=Math.ceil(start/i)*i;j<=end;j+=i)a[j-start]=0;
let g=[],last=start;
for(let j=start+1;j<=end;j++)if(a[j-start]){g.push((j-last)/2);last=j;}
if(g.length!==4080||Math.max(...g)!==75||
 Math.max(...c.map((v,i)=>M*Math.abs(v)+g[3976+i]))!==10398)throw Error("residue cap");
```

For actual residue labels h, set the two entries to h+M max(c_j,0) and h+M max(−c_j,0). Here the true half-gaps are all less than M, so h is indeed the least positive representative. Elsewhere the entries coincide. This preserves the entire cumulative residue tape and gives the forced raw parity difference. The lower bound at coefficient seven is a separate modular argument from the cited proof, not extrapolated from the witness.
