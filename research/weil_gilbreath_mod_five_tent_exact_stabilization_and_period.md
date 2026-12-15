# Exact stabilization and minimal period of the mod-five tent span law

The [eventual two-slope formula](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) has **exact stabilization cutoff 16,017**, rather than the sufficient bound 195,195. There are precisely **50** exceptional positive scales at which the eventual formula overestimates the optimum. The last is
```
s = 16016:
  eventual shape 87, T=31, m=12012, span 1305304;
  winning shape 812, T=38, m=3003, span 1295294.
```
This is the admissibility width-thirteen mod-five model, not a claim about the corresponding consecutive-prime packets.

### A finite test with only 561 potentially exceptional scales

Use the same zero-minimum templates z, profile sum T, and total span 2sT+26m. For a residue class r mod 15015 let G be the product of the small wheel primes dividing r. All feasible m are multiples of G, including for competing templates. The preferred template w is 87 if 3∤r and 155 otherwise. Its least positive feasible m₀ depends only on r. Checking the unit wheel at 3 alone establishes that 87 is the unique least T among shapes surviving that prime when it is active; 155 is the unique least T among all shapes when 3 is inactive. Both are feasible at every r in their respective cases.

Every competitor thus has T≥T₀+1 and m≥G. It can tie or win only if
```
                        s ≤ 13(m₀−G).
```
This is a cutoff **for its own residue class**, not a worst-case CRT bound applied to every scale. Across all 15,015 classes, the inequality lists only 561 integer scales. At each, discard larger T once even m=G cannot tie the current incumbent. For the survivors, the first feasible positive multiple of G suffices. The replay gives 50 strict exceptions and no ties with the preferred template.

```js
const ps=[3,5,7,11,13],P=15015,inc=[0,1,2,3,4,5,5,4,3,2,1,0];
function shape(w){let z=[0],j=0;for(const d of inc) z.push(z.at(-1)+(d?((w>>j++&1)?d:-d):0));const M=Math.min(...z);return z.map(x=>x-M)}
const T=Array.from({length:1024},(_,w)=>{const z=shape(w);let M=ps.map(p=>{let a=0;for(let t=0;t<p;t++){let r=0,b=1;for(let x of z){r=(r+2*(t+x))%p;b|=1<<r;}if(b!==(1<<p)-1)a|=1<<t;}return a});return {w,T:z.reduce((a,b)=>a+b),M};});
T.sort((a,b)=>a.T-b.T||a.w-b.w);
const W=T.find(v=>v.w===87),V=T.find(v=>v.w===155);
function inverse(a,p){for(let i=1;i<p;i++)if(i*a%p===1)return i;return 0}
let maxM=[0,0,0],where=[],checks=0,exceptions=[],ties=[],maxOuter=0;
for(let r=1;r<=P;r++){
 const i=ps.map(p=>inverse(r%p,p)),G=ps.reduce((v,p,j)=>i[j]?v:v*p,1);
 const w=r%3?W:V;
 const good=(M,m)=>ps.every((p,j)=>i[j] ? M[j]>>((m%p)*i[j]%p)&1 : ! (m%p));
 let m0=G;while(!good(w.M,m0))m0+=G;
 if(m0>maxM[Number(!(r%3))]) {maxM[Number(!(r%3))]=m0;where[Number(!(r%3))]=r;}
 let upper=13*(m0-G);maxOuter=Math.max(maxOuter,upper);
 for(let s=r;s<=upper;s+=P){
  checks++;
  let score0=2*s*w.T+26*m0,minimum=score0,win=[w.w],pair=[w.w,w.T,m0];
  for(let t of T){
   if(t.T<w.T||t.w===w.w)continue;
   if(2*s*t.T+26*G>minimum)break;
   for(let m=G;2*s*t.T+26*m<=minimum;m+=G){
    if(!good(t.M,m))continue;
    const y=2*s*t.T+26*m;
    if(y===minimum)win.push(t.w);
    else {minimum=y;win=[t.w];pair=[t.w,t.T,m];}
    break;
   }
  }
  if(minimum<score0)exceptions.push([s,minimum,score0,...pair,m0]);else if(win.length>1)ties.push([s,score0,win]);
 }
}
exceptions.sort((a,b)=>a[0]-b[0]);ties.sort((a,b)=>a[0]-b[0]);
if(checks!==561||exceptions.length!==50||ties.length||
  String(exceptions.at(-1))!=='16016,1295294,1305304,812,38,3003,12012')
    throw Error(JSON.stringify({checks,exceptions,ties}));
```

### The correction period cannot be shortened

The function m₀(s) has period P=15015 and **least** positive period P. Since a least period divides P, test P/p for each prime divisor p. The table gives one witness r with different values before and after a shift:
```
p      r     m₀(r)     m₀(r+P/p)
3      2       9          6
5      1      12         15
7      1      12         27
11    10      15        165
13     2       9        234
```
These are obtained directly from the same wheel masks used in the loop. The sum of m₀ over a full period is 945000, so its average is 9000/143. Averaging separately gives 10350/143 on classes with 3∤s and 6300/143 on classes with 3|s. The largest m₀ is P itself and occurs on classes 5005, 10010 and 0. This minimum selector is where the arithmetic period enters: the piecewise slope depends only on 3, but the correction genuinely needs all five wheel primes.
