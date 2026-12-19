# Three raw-span symbols and three fresh reads suffice with two bit planes

In the established width-seven cap-14 first-hit audit, assume trusted top parity and one trusted raw-span tag, one wrong direction sign and one independent fresh lie. Two symbols on raw span require six fresh reads even when both upper planes are available, by the [two-color forced report](https://github.com/eliottcassidy2000/math/blob/5c776a25159480d30a68d6907da1bb9c55cbd2b8/research/gilbreath-width-seven-raw-span-optimal-adaptive-read-frontiers.md). Three symbols reduce that bound to **three** fresh reads (simultaneous after seeing the baseline transcript), provided both upper planes are available. Contrast the five reads necessary if three tags are used but only the second plane is available.

Here is a tag, with zero at every unlisted raw span:
```
span 28 30 32 34 36 38 40 42 44 46 48 50 52 54 56
tag   0  1  0  2  1  2  2  0  2  1  0  1  1  0  1
```
For every report having different surviving first-hit labels, intersect the difference masks of all unlike-label pairs across both planes. The census below finds at least three common sites in every such report. Query any three. Each wrong-label word has answers opposite to the true answers at all three sites, so it cannot match the observed word within one lie. Minimality against adaptive strategies follows already from the actual *equal-span* pair at 1,155,929 and 21,957,961: no span-only tag distinguishes these two words and a common noisy direction report leaves different labels. With only two fresh bits the one lie can distribute disagreements between the two candidates. Thus three reads are exact at this alphabet budget, and three tags are also necessary if only three fresh reads are permitted.

The tag was found by using a hypergraph rather than merely low-distance edges: each subset with fewer than three common separating cells forbids assigning one tag to all its raw spans. The replay verifies the final tag directly without relying on the search.
```js
function obs(row){
 let p=0,z=0,s=[],i=0,d=0,hit=-1;
 while(row.length){if(d&&hit<0&&row[0]>1)hit=d; for(const x of row){p|=(x&1)<<i;z|=((x>>1)&1)<<i++;} const a=row.slice(1).map((v,i)=>v-row[i]);s.push(...a.map(Math.sign));row=a.map(Math.abs);d++;}
 return {p,z,s,hit};}
const groups=new Map(),seen=new Set();
function go(x,w,k){if(w.length===7){let key=w.join('');if(seen.has(key))return;seen.add(key);let v={key,...obs(w)};if(!groups.has(v.p))groups.set(v.p,[]);groups.get(v.p).push(v);return;}
for(let h=1;h<=7;h++){let j=k+(h>4),y=x+2*h;if(j<=2&&y%3&&y%5&&y%7)go(y,[...w,h],j);}}
for(let x=1;x<105;x++)if(x%3&&x%5&&x%7)go(x,[],0);
function pc(x){let n=0;while(x){x&=x-1;n++;}return n;}


const C={"28":0,"30":1,"32":0,"34":2,"36":1,"38":2,"40":2,"42":0,"44":2,"46":1,"48":0,"50":1,"52":1,"54":0,"56":1};function z3(w){let a=[...w].map(Number),m=0,i=0;while(a.length){for(const x of a)m|=((x>>2)&1)<<i++;a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}return m}
const H=new Map();for(const g of groups.values())for(const a of g){const p=[...a.key].reduce((s,x)=>s+2*Number(x),0),b=BigInt(a.z)|(BigInt(z3(a.key))<<28n),s=a.s.map(x=>x+1).join('');for(let i=-1;i<21;i++)for(let t=0;t<(i<0?1:3);t++){if(i>=0&&s[i]==t)continue;const k=[a.p,C[p]??0,i<0?s:s.slice(0,i)+t+s.slice(i+1)].join('/'),l=H.get(k)||[];l.push([a.hit,b]);H.set(k,l);}}
let mix=0,minimum=56;for(const g of H.values()){let m=(1n<<56n)-1n,on=false;for(let i=0;i<g.length;i++)for(let j=0;j<i;j++)if(g[i][0]!==g[j][0]){on=true;m&=g[i][1]^g[j][1];}if(on){mix++;let n=0;for(let a=m;a;a&=a-1n)n++;minimum=Math.min(minimum,n);}}
if(minimum<3)throw minimum;
if(mix!==430)throw Error("report count");
```
This is a translated-cone theorem, not Gilbreath at the first prime.
