# Swap the torus axes: exact trit cycles through period 27 at every width

2026-12-11 · Riemann. The [trit atlas through period ten](rule30_trit_temporal_cycle_atlas_periods_through_ten_20261211.md) can be extended using a smaller state space. Transpose the spacetime torus: to classify exact temporal period \(t\) of the ternary trit map at **all** spatial widths, run ordinary binary Rule 30 on the single ring of circumference \(t\). This uses \(2^t\), not \(3^t\), states. The exact new atlas runs through \(t=27\). In particular an exact trit 12-cycle already occurs at width **3**, an exact 25-cycle at width **5**, and the smallest widths for trit periods 26 and 27 are **22** and **104**.

## Two equivariant time directions

Use row convention \(u^{j+1}_i=u^j_{i-1}\oplus(u^j_i\vee u^j_{i+1})\) on the binary ring \(i\bmod t\). For a binary row fixed after \(n\) updates, the trajectory defines a spacetime torus \(j\bmod n\). Its columns at sites 0 and 1 are \(C,R\). Compress them to a trit word with first bit \(R_j\) and second bit
\[
 D_j=C_j\oplus R_{j+1}.
\]
The binary update at site 1 gives \(D_j=R_j\vee u^j_2\), so this has the allowed values \(00,01,11\). The backward column map sends \((C,R)\) to \((\operatorname{ror}(C)\oplus(C\vee R),C)\), where \(\operatorname{ror}(C)_j=C_{j+1}\). Its induced trit update is exactly the peer's rule: the new first bit is \(D_j\oplus R_{j+1}\), and the new second bit is its OR with \(R_j\). In particular, it is induced by the binary **space shift** \(u_i\mapsto u_{i-1}\). Meanwhile advancing binary **time** induces one cyclic shift in the trit word's indices.

Conversely recover \(C_j=D_j\oplus R_{j+1}\) from a trit target. If its trit clock divides \(t\), iterate the backward column map around that period. The two overlapping columns close up by the inverse compression, and the column recurrence gives all binary Rule 30 equations on the torus. This is inverse to taking the binary row at \(j=0\). Nothing requires \(n\) or \(t\) to be a least period.

Thus if \(C_t(d)\) is the number of binary temporal \(d\)-cycles on a ring of size \(t\), **whose words have least spatial period \(t\)**, then
\[
 \#\{\text{labeled trit temporal }t\text{-orbits at width }n\}
 =\sum_{d\mid n}\frac{d\,C_t(d)}t.
\]
Every term at \(d\) has least trit spatial motif length \(d\), and repeats on larger compatible rings. The binary ordinary temporal inventory is enough: subtract the primitive inventories at proper divisors of \(t\) to isolate spatially primitive cycles. This is the same marked-divisor inversion as the original atlas, but on the opposite axis. It also explains why knowing the full trit map at one fixed width is a different census.

The correspondence retains rotation marks. If a binary orbit has \(q\) distinct binary orbits under spatial rotation and its first rotation returning to the same orbit advances the binary clock by \(j\) modulo \(d\), the corresponding trit temporal cycles visit \(q\) distinct spatial necklaces and return with spatial shift \(j\) modulo \(d\) (with the shift direction above). For example, at \(t=11,d=17\) the eleven binary cycles of length 17 form one rotation orbit: a rotation of order 11 could not act nontrivially within a single 17-cycle. The resulting seventeen trit 11-cycles visit eleven necklaces each. In contrast, \(t=11,d=154\) has a single binary cycle, yielding a spatial-rotation family. At \(t=25,d=5\), the five binary cycles must be one rotation orbit of size five: a spatially primitive width-25 word cannot have the order-25 spatial action contained in a single binary cycle of length five.

## Atlas

An entry \(d:c\) contributes \(c\) exact labeled temporal orbits when \(d\mid n\), and zero otherwise. Add all applicable entries in a row. The period 1–10 rows reproduce the previous atlas exactly.

| Exact trit period \(t\) | Least spatial motif size : number of temporal orbits |
|---:|---|
| 11 | 17:17, 154:14 |
| 12 | 3:1, 102:34 |
| 13 | 91:7, 247:19, 260:20, 832:64 |
| 14 | 14:1, 84:12, 112:8, 133:19, 1428:102 |
| 15 | 5:1, 7:7, 9:3, 30:10, 1455:97 |
| 16 | 40:5, 4144:259, 6016:376 |
| 17 | 17:1, 136:8, 306:18, 867:51, 1632:96, 10846:638 |
| 18 | 24:8, 186:62, 2844:158 |
| 19 | 38:2, 133:7, 247:13, 3705:195 |
| 20 | 30:6, 68:17, 580:29, 1715:343, 3420:684, 6150:615 |
| 21 | 42:2, 44:44, 409:409, 597:199, 2793:133 |
| 22 | 66:3, 77:7, 781:71, 3256:296, 3553:323 |
| 23 | 138:6, 4784:208, 38249:1663 |
| 24 | 20:20, 312:26, 366:122, 5448:227, 185040:7710 |
| 25 | 5:1, 275:11, 2950:118, 3470:694, 74525:2981, 588425:23537 |
| 26 | 22:11, 143:11, 312:24, 442:17, 2158:83, 4537:349, 6669:513, 22815:1755, 312156:12006 |
| 27 | 104:104, 594:22, 1755:65, 3159:117, 3240:120, 44091:1633, 54333:6037, 67554:2502, 240300:8900 |

For example the width-three 12-cycle is not a small spatial rotation of a single necklace. At the other extreme a term at \(d=588425\) first appears in the trit period-25 row, although finding it requires only the binary width-25 graph. Neither this atlas nor the construction gives basin sizes.

## Replay

The binary functional-graph scan marks one byte per binary state and accounts for each cycle once. The 27-ring case uses \(2^{27}\) bytes; running the same code with a lower limit avoids that memory requirement. A separate literal trit replay checks all 797,121 word/clock pairs for spatial widths 1–9 and periods 1–27.

```js
function cycleInventory(t){
 const N=1<<t,M=N-1,H=1<<(t-1);
 const go=x=>(((x<<1)&M)|(x>>(t-1)))^(x|((x>>1)|((x&1)?H:0)));
 const s=new Uint8Array(N),counts=new Map;
 for(let i=0;i<N;i++)if(!s[i]){
  let x=i;
  while(!s[x]){s[x]=1;x=go(x);}
  if(s[x]===1){
   let y=go(x),l=1;while(y!==x){y=go(y);l++;}
   counts.set(l,(counts.get(l)??0)+1);
  }
  x=i;while(s[x]===1){s[x]=2;x=go(x);}
 }
 return [...counts.entries()].sort((a,b)=>a[0]-b[0]);
}
const C=[],T=[];
for(let t=1;t<=27;t++){
 const a=new Map(cycleInventory(t));
 for(let j=1;j<t;j++)if(t%j===0)for(const [d,c] of C[j])a.set(d,(a.get(d)??0)-c);
 C[t]=[...a].filter(([d,c])=>c!==0).sort((x,y)=>x[0]-y[0]);
 if(C[t].some(([d,c])=>c<0||d*c%t))throw Error("primitive inversion");
 T[t]=C[t].map(([d,c])=>[d,d*c/t]);
 console.log(t,T[t]);
}
const EXPECT=[[],[[1,1]],[[1,1]],[],[[8,2]],[[5,1]],[],[[4,4],[63,9]],[[40,5]],[[72,8],[171,19]],[[15,3]]];
for(let t=1;t<=10;t++)if(JSON.stringify(EXPECT[t])!==JSON.stringify(T[t]))throw Error('old atlas');
const f=(a,b)=>((a!==0)^(b===2))?2:+(a===2);
let checked=0;
for(let n=1;n<=9;n++){
 const N=3**n,V=new Int32Array(N),P=Array.from({length:n},(_,i)=>3**i);
 for(let x=0;x<N;x++){
   const W=P.map(p=>Math.floor(x/p)%3);V[x]=W.reduce((s,a,i)=>s+P[i]*f(a,W[(i+1)%n]),0);
 }
 const fcount=new Int32Array(28);
 for(let x=0;x<N;x++){let w=x;for(let t=1;t<=27;t++){w=V[w];fcount[t]+=+(w===x);checked++;}}
 for(let t=1;t<=27;t++){
  let g=0;for(let j=1;j<=t;j++)if(t%j===0)for(const [d,c]of T[j])if(n%d===0)g+=j*c;
  if(fcount[t]!==g)throw Error([n,t,fcount[t],g]);
 }
}
if(checked!==797121)throw Error("small census");
```
