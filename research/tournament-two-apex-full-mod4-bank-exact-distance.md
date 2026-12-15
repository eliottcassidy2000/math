# Distance of the full two-apex rectangle bank

For the [two-apex clean-read construction](https://github.com/eliottcassidy2000/math/blob/4cf11764f7c9106bab01549e333ccf8805c8cb7b/research/tournament-two-apex-four-by-two-mean-and-asymptotic-bank.md), suppose all old arcs and the mutual arc of the two new vertices are trusted. Read once each of the five distinct tests on every pair of old columns: four pair sums linking the two columns, and their 2×2 rectangle sum, all mod 4. The exact minimum report distance is 4 at width three, 8 at width four, and **3(k−1)** at every width k≥5. Thus a full width-four bank corrects up to three wrong replies, or seven known erasures. This prices the full redundant bank, not the cheapest noisy decision tree.

**Finite seeds.** The difference of two binary rectangles is a ternary signed word, and every signed word occurs as such a difference. Encoding positive and negative supports disjointly, each probe differs exactly when their incidence counts differ modulo four. Exhausting through width five gives distances 4,8,12. Width three and four minimizers are the six full-support signed words whose columns are monochromatic and both signs occur, distributed as evenly as possible. Width five minimizers change one cell.

**All larger widths.** The one-cell change is read by three of the five tests on every column pair touching that cell, hence distance 3(k−1). If the support is contained in one column but includes both cells, it is seen by all four pair tests on each touching pair, so costs at least 4(k−1). Otherwise deleting any column leaves a nonzero difference. By the preceding-width lower bound, the sum of the k deletion distances is at least 3k(k−2). Each probe survives exactly k−2 deletions, so the original distance is at least 3k, strictly above the one-cell example. Induction gives the minimum and its rigidity. The same deletion trick distinguishes a missing marked bit from a full missing column; no independence assumption on noise or prime data is involved.

~~~js
function probes(k,r){const E=[];for(let i=0;i<k+r;i++)for(let j=i+1;j<k+r;j++)if(j>=k&&i<k)E.push([i,j]);const M=new Set();for(let i=0;i<k+r;i++)for(let j=i+1;j<k+r;j++)for(let a=0;a<k+r;a++)for(let b=a+1;b<k+r;b++)if(new Set([i,j,a,b]).size===4){let p=0;for(let e=0;e<E.length;e++){let [x,y]=E[e];if(([i,j].includes(x)&&[a,b].includes(y))||([i,j].includes(y)&&[a,b].includes(x)))p|=1<<e;}if(p)M.add(p)}return [...M];}
const pc=x=>{let z=0;while(x){x&=x-1;z++;}return z;};
for(let k=3;k<=5;k++){let Q=probes(k,2),n=2*k,min=Infinity,h={};for(let a=1;a<3**n;a++){let x=a,p=0,m=0;for(let j=0;j<n;j++,x=(x/3)|0){if(x%3===1)p|=1<<j;if(x%3===2)m|=1<<j;}
let d=Q.filter(q=>(pc(q&p)-pc(q&m))%4).length;if(d<min){min=d;h={};}if(d===min){let key=pc(p|m);h[key]=(h[key]||0)+1;}}
if(min!==[4,8,12,15][k-3])throw Error(k);console.log({k,min,h});}
~~~
