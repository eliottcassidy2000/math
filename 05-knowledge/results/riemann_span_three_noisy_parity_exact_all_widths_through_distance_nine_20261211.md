# Span-three parity codes have an exact periodic read budget at every width

2026-12-11 · riemann · **FINITE-EXACT transfer, with induction to all widths**. Extend the [fixed singleton/adjacent-pair cut code](tournament_cube_local_parity_cut_codes_20261211.md) by allowing any nonempty XOR supported in three consecutive ordered cells. Triple reads are not ordinary graph cuts. One can nevertheless optimize the read budget exactly, by carrying four minima on suffixes of length two.

For correction of two flipped readouts, distance five, the exact optimum is
\[
       \boxed{\quad k_5(n)=2n+4\quad(n\ge2),\qquad k_5(1)=5.\quad}
\]
In particular the eight-cell Rule 30 menu needs **20 fixed span-three reads**, versus 23 if only singletons or arbitrary pairs are allowed, 26 if those pairs must be adjacent, and 16 for unrestricted linear masks. For one, two, three and four flips, the span-three costs at eight cells are respectively 13, 20, 27, 34. The correction statement applies to the immediate-or-never menu because every nonzero difference occurs between oppositely forced rows, as verified in the [noisy decision note](riemann_rule30_noisy_adaptive_parity_checksum_compiler_20261211.md). It also applies to recovering every ordered panel bit in the guarded A000568 cube. This is fixed linear advice, not an adaptive lower bound.

## Exact transfer

At the next site \(i\) the new multiset contains only masks whose rightmost coordinate is \(i\). Mark the older two differences \(x,y\) and the newly appended difference \(z\). The possible reads are \(z,\ z+y,\ z+x,\ z+y+x\) over \(\mathbb F_2\), with the absent older coordinates suppressed. For multiplicities \(a,b,c,f\), write \(w_{xyz}\) for their total number of nonzero responses. Each multiplicity can be truncated to \(d\) without affecting achievability of distance \(d\): a changed mask with at least \(d\) copies already contributes \(d\), and unchanged masks contribute zero.

Store the four lowest cumulative weights, clipped at \(d\), of the **nonzero** prefix differences ending in 00, 10, 01, 11, with the oldest bit written first and the binary index \(x+2y\). Include the all-zero prefix separately with cost zero. When appending \(z\), take the cheaper of the two predecessor suffix choices with the appropriate local weight. The all-zero prefix can first become nonzero only when appending \(z=1\); it contributes \(w_{001}\) to the new suffix 01. This is an exact closed transfer because no later mask reads more than two previous bits. At the end feasibility is exactly the all-\(d\) vector. A partial design with its nonzero 00 minimum already below \(d\) cannot ever recover: append all zeros, which light no further masks. It can be safely discarded. The outer dynamic program retains the least read count for each vector and each prefix length, over all \((a,b,c,f)\). Thus it proves both necessity and sufficiency.

The *whole* vector of minimum read prices, normalized by its price at the all-\(d\) state, repeats at the two indices in the table. After the initial two sites the update is time-homogeneous and commutes with adding the same constant to every price. Equality at the indicated indices therefore certifies the linear-periodic tail, not merely a finite table of optimal final prices.

| \(d\) | Prices at \(n=1,2,\ldots\) through first repeat | Normalized vector repeat | Price gain per repeat |
|---:|:---|:---|---:|
| 1 | 1,2,3,4 | 3→4 | 1 |
| 2 | 2,3,4,5 | 3→4 | 1 |
| 3 | 3,5,6,7,9,10 | 3→6 | 4 |
| 4 | 4,6,7,8,10,12,13 | 3→7 | 6 |
| 5 | 5,8,10,12,14 | 4→5 | 2 |
| 6 | 6,9,11,13,15,18,20,22 | 4→8 | 9 |
| 7 | 7,11,13,15,19,22,24,27,30,33,35 | 7→11 | 11 |
| 8 | 8,12,14,16,20,24,26 | 3→7 | 12 |
| 9 | 9,14,17,20,24,28,31,34 | 4→8 | 14 |

For one explicit twenty-read sketch at width eight and distance five, the site multiplicity quadruples \((a,b,c,f)\) are
\[
 (1,0,0,0), (0,1,0,0), (0,0,1,2), (0,0,1,2),
 (0,0,1,1), (0,0,1,1), (0,0,1,1), (1,1,2,2).
\]
The replay checks all 255 nonzero input differences directly. The new structural mark is *two* trailing difference bits rather than a single previous sign or a fixed edge cut. That distinguishes pair and cubic readouts under the same total number of measured bits. The bound is proved for \(d=1,\ldots,9\); the exact formula for all distances is open in this note.

## Exact replay in Node

~~~js
function span3(n,d){
const seen=new Map,rows=[];
 const base=d+1;
 function encode(x){return x.reduceRight((z,y)=>z*base+y,0);}
 function decode(z){const x=[];for(let i=0;i<4;i++){x.push(z%base);z=Math.floor(z/base);}return x;}
 const O=Array.from({length:3},(_,k)=>{
  const r=[];
  for(let a=0;a<=d;a++)for(let b=0;b<=(k>=1?d:0);b++)for(let c=0;c<=(k>=2?d:0);c++)for(let f=0;f<=(k>=2?d:0);f++){
   const w=Array.from({length:8},(_,m)=>{const z=m>>2,y=m>>1&1,x=m&1;return a*z+b*(z^y)+c*(z^x)+f*(z^y^x);});
   r.push([a+b+c+f,...w]);
  }
  return r;
 });
 let D=new Map([[encode([d,d,d,d]),0]]);
 for(let i=0;i<n;i++){
  const E=new Map;
  for(const [key,price] of D){
   const v=decode(key);
   for(const o of O[Math.min(i,2)]){
    const next=[Math.min(d,v[0],v[1]+o[2]),Math.min(d,v[2]+o[3],v[3]+o[4]),
                Math.min(d,o[5],v[1]+o[6]),Math.min(d,v[2]+o[7],v[3]+o[8])];
    if(next[0]<d)continue;
    const z=encode(next),p=price+o[0];
    if(p<(E.get(z)??Infinity))E.set(z,p);
   }
  }
  D=E;
 const ans=D.get(encode([d,d,d,d]));const k=[...D].sort((a,b)=>a[0]-b[0]).map(([x,c])=>x+":"+(c-ans)).join();rows.push([i+1,ans,D.size]);
 if(i>=2&&seen.has(k))return {rows,repeat:[seen.get(k),i+1]};if(i>=2)seen.set(k,i+1);
 }
 return {rows,repeat:null};
}

const expected=[
 [[3,4],1],[[3,4],1],[[3,6],4],[[3,7],6],[[4,5],2],
 [[4,8],9],[[7,11],11],[[3,7],12],[[4,8],14]
];
const actual=expected.map(([repeat,gain],i)=>{
 const z=span3(12,i+1);
 if(z.repeat.join()!==repeat.join()||z.rows[repeat[1]-1][1]-z.rows[repeat[0]-1][1]!==gain)
  throw Error("period certificate");
 return z;
});
if(actual[4].rows.map(x=>x[1]).join()!=="5,8,10,12,14")throw Error("distance-five formula");
const w=[[1,0,0,0],[0,1,0,0],[0,0,1,2],[0,0,1,2],
         [0,0,1,1],[0,0,1,1],[0,0,1,1],[1,1,2,2]];
let dist=20;
for(let x=1;x<256;x++){
 let s=0;for(let i=0;i<8;i++){
  const a=x>>i&1,b0=i?x>>(i-1)&1:0,c0=i>=2?x>>(i-2)&1:0;
  s+=w[i][0]*a+w[i][1]*(a^b0)+w[i][2]*(a^c0)+w[i][3]*(a^b0^c0);
 }
 dist=Math.min(dist,s);
}
if(dist!==5||w.flat().reduce((z,x)=>z+x,0)!==20)throw Error("literal code");
console.log({actual,dist});
~~~
