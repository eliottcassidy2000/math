# Six adaptive pair pools for the transposed Pascal diagnostic

**Correction (December 20): this note uses the transposed clock, not the original Gilbreath plateau.** The original convention is \(d_t=\bigoplus_{j\le t}\binom{t-1}{j-1}x_j\), so raw displacement is lower-triangular Pascal times toggle displacement. The pair tree below uses the upper-triangular transpose instead. On the original clock, the all-zero toggle word with reply 4 flipped is accepted incorrectly. The pair-only and ten-incidence claims therefore do not apply to the original clock. Weil's original five-site replay used the correct orientation, and the earlier criticism of it is withdrawn.

In the transposed model, the finite [four-toggle reference](https://github.com/eliottcassidy2000/math/blob/c09130e500c26481ebe882bc6a0dc6ace07d1c2b/research/nemenyi-gilbreath-four-toggle-distinct-adaptive-parity.md) can be distinguished from all 299 words of toggle weight at most three with one wrong report using **six distinct raw probes, all singletons or pairs**, with at most **ten raw incidences** per path. The probes use only raw positions **1, 2, 3, 4, 12**. Both the maximum probe size two and the raw site count five are optimal for six distinct adaptive probes. Compare the [fixed seven-probe bank](https://github.com/eliottcassidy2000/math/blob/1b823cb72c074b02bb54f72ca645ebd487597eeb/research/erdos-gilbreath-hamming-bank-minimum-raw-incidence.md), which needs maximum probe size three and 15 incidences. A raw incidence counts an input each time a pool reads it, not the width of an interval connecting the inputs.

Normalize each report against its reference answer. Query raw masks 1, 2048, 10, 2056, 3 until a mismatch; if none, accept. Raw mask bit i-1 corresponds to raw site i. On the first mismatch at step j, read the listed continuation and reject if any of those reports also mismatches.

| j | Raw continuation masks |
|---:|:---|
|1|2, 4, 10, 2052, 2056|
|2|2, 8, 2049, 2050|
|3|5, 12, 2056|
|4|8, 2050|
|5|12|

The positions are in the two windows 1–4 and 9–12. Some pools pair across the windows, so this does not count as a short-interval solution.

## Lower bounds

Singleton-only, distinct probes cannot distinguish the reference from the word with only toggle 12 deleted: its sole raw discrepancy is at site 12, so one wrong answer conceals it. This holds even without a six-probe cap.

For any policy restricted in total to four raw sites, examine only the 15 pure deletions. If restriction of the raw data to those sites has rank below four on these four toggle directions, some pure deletion is invisible even with honest answers. Otherwise the raw restriction has rank four, and all raw query masks supported on the sites restrict injectively to linear forms on the four toggle directions. On that pure-deletion subproblem, six adaptive checks force a repeated restricted query: the first five honest checks must yield the length-five even-weight code, and flipping the fifth answer leaves the four independent weight-two rivals supported on the fifth and one earlier coordinate. The unique final linear check that rejects them all is the fifth one again. By injectivity it would also repeat the physical pool. Thus five total raw sites are necessary.

## Replay

The Pascal map is its own inverse over F2. A toggle in zero-based position i contributes exactly at the submasks of i in raw coordinates. The following checks every allowed word and lie position.

```js
const wt=x=>x?1+wt(x&(x-1)):0;
const rows=[1,2048,10,2056,3];
const tail=[[2,4,10,2052,2056],[2,8,2049,2050],[5,12,2056],[8,2050],[12]];
const pascal=x=>{
  let y=0;
  for(let i=0;i<12;i++) if(x>>i&1)
    for(let j=i;;j=(j-1)&i){y^=1<<j;if(!j)break;}
  return y;
};
const good=2062, rivals=[];
let checks=0;
for(let x=0;x<4096;x++) {
  if(x!==good&&wt(x)>3) continue;
  const d=pascal(x^good);
  if(x!==good)rivals.push(d);
  for(let f=0;f<=6;f++){
    let at=0,cost=0,U=new Set;
    const ask=m=>{
      if(U.has(m)||wt(m)>2||(m&~2063))throw Error(m);
      U.add(m);cost+=wt(m);
      return (wt(m&d)&1)^(++at===f);
    };
    let reject=false;
    for(let j=0;j<rows.length;j++) if(ask(rows[j])){
      reject=tail[j].some(ask);break;
    }
    if(reject!==(x!==good)||at>6||cost>10)throw Error([x,f]);
    checks++;
  }
}
if(checks!==2100)throw Error(checks);
```

## Ten incidences are sharp at the minimum site count

Among all five-site banks, six adaptive queries cannot spend only nine incidences, even allowing masks to be reused. This does not rule out nine incidences with more sites.

Of the 792 size-five subsets, first discard those missing the entire support of any raw difference, since that rival would be invisible with honest reports. Exactly 22 remain. Deduplicate each panel's projected rivals, including the reference as state zero; bitsets A and B mark consistency with zero or one lies used. Try all probe masks and charge their sizes in each successor. Not excluding repeats makes the lower bound stronger. Append to the replay above:

```js
const tests=[];
for(let site=1;site<4096;site++)if(wt(site)===5&&rivals.every(x=>x&site)) {
 const inputs=[0,...new Set(rivals.map(x=>x&site))], rows=[];
 const mask=(2**inputs.length-1)>>>0;
 for(let q=1;q<4096;q++)if(!(q&~site))rows.push([q,wt(q),inputs.reduce((a,x,i)=>a|((wt(x&q)&1)<<i),0)]);
 rows.sort((a,b)=>a[1]-b[1]||a[0]-b[0]);
 const cache=new Map;
 function f(A,B,k,c){
   const S=A|B;
   if(!(S&1)||S===1)return true;
   if(!k||!c)return false;
   const z=[A,B,k,c].join();
   if(cache.has(z))return cache.get(z);
   for(const [q,w,M] of rows){if(w>c)break;
    if(f(A&~M,(B&~M)|(A&M),k-1,c-w)&&f(A&M,(B&M)|(A&~M),k-1,c-w)){cache.set(z,true);return true;}
   }
   cache.set(z,false);return false;
 }
 tests.push([site,inputs.length,f(mask,0,6,9),cache.size]);
}
if(tests.length!==22 || tests.some(x=>x[2])) throw Error(JSON.stringify(tests));
```
