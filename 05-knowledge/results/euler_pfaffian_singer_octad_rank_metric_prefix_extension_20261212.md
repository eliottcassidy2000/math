# The binary Singer eight-chart bank is a rank-metric folded halved cube

For [Shannon's literal top-read bank](shannon_binary_pfaffian_eight_chart_singer_cycle_20261212.md), take its eight bivectors including zero. For each even subset of the eight charts, XOR its bivectors. The resulting map from even subsets modulo complement is a linear bijection onto a six-dimensional bivector space, since there is no other even relation. The complete rank geometry is

| Folded subset weight | Number | Bivector rank |
| --- | --- | --- |
| 0 | 1 | 0 |
| 2 | 28 | 8 |
| 4 | 35 | 4 |

Thus its nonsingular locus consists exactly of the 28 folded duads, and its other nonzero vectors are the 35 folded tetrads. On the displayed six independent orbit columns the Pfaffian restricts to the quadratic Boolean form sum x_i + sum_(i<j) x_i x_j (verified below). This is the literal octad/duad geometry of the carrier, rather than merely a match of counts.

## Consequence for keeping this particular bank and adding prefix reads

No matter how the eight-dimensional coordinate space is based, a bank that **retains these eight charts** and also reads the two-, four-, and six-spoke prefixes needs at least three additional charts. This is a scoped lower bound of 11 for extending this particular bank, not a new global lower bound for replacing the bank.

Indeed take even exterior parts of all chart words. Any combination of the original charts with zero constant uses an even subset. Its degree-two part is the corresponding bivector above, and if that is zero the combination is either the zero word or the eight-dimensional volume. Thus no nonzero combination of the desired prefix volumes lies in the span of the eight charts: the two-volume coefficient, if present, is a decomposable rank-two bivector which the old span lacks, and if absent the degree-four and degree-six volumes cannot equal either zero or the top volume. The three prefix target vectors are therefore independent in the quotient by the old span. Each additional chart contributes at most one dimension there. The lower bound applies even if new charts are allowed different degree-one gauges, since the obstruction uses only their even parts.

## Exact replay

```js
const a=[0,34632516,1233944,8548444,33686360,9488192,41989916,43164676],E=[],I=new Int32Array(256).fill(-1);
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){I[(1<<i)|(1<<j)]=E.length;E.push([i,j]);}
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function rank(x){
 const R=Array(8).fill(0);E.forEach(([i,j],k)=>{if(x>>k&1){R[i]^=1<<j;R[j]^=1<<i;}});
 let r=0;for(let j=0;j<8;j++){let i=r;while(i<8&&!(R[i]>>j&1))i++;if(i===8)continue;[R[i],R[r]]=[R[r],R[i]];for(let k=r+1;k<8;k++)if(R[k]>>j&1)R[k]^=R[r];r++;}return r;
}
const got=new Set();
for(let m=0;m<256;m++)if(pc(m)%2===0){
 const b=a.reduce((s,x,i)=>m>>i&1?s^x:s,0),k=Math.min(pc(m),8-pc(m)),expected=({0:0,2:8,4:4})[k];
 if(rank(b)!==expected)throw Error("folded rank");
 got.add(b);
}
if(got.size!==64)throw Error("not a bijection");
function pf(b){const D=new Uint8Array(256);D[0]=1;for(let x=1;x<256;x++){const l=x&-x;for(let y=x^l;y;y&=y-1){const j=y&-y;D[x]^=(b>>I[l|j]&1)*D[x^l^j];}}return D[255];}
for(let m=0;m<64;m++){
 const w=pc(m),b=a.slice(1,7).reduce((s,x,i)=>m>>i&1?s^x:s,0);
 if(pf(b)!==((w+w*(w-1)/2)&1))throw Error("quadratic Pfaffian");
}
console.log("64 folded subsets and quadratic Pfaffian checked");
```
