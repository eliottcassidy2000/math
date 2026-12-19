# Raw physical span beats normalized span for the two-fault audit

In [the same cap-14 width-seven model](https://github.com/eliottcassidy2000/math/blob/e716cf57b2915cb97a516696cbd643ddadf1c6cd/research/gilbreath-width-seven-optimal-span-alphabet-two-independent-errors.md), change the trusted transmitter from a fixed function of S=Σ floor(h_i/2) to a fixed function of the actual physical span P=2Σh_i. There is still one wrong comparison sign and one independent wrong fresh bit, no pinned endpoints.

* With second bits only, exactly **three** trusted span symbols are needed. The coloring below takes three selected second bits on 456 ambiguous wheel transcripts, and five on the other one.
* With both upper bit planes, exactly **two** trusted span symbols are needed. The binary coloring below has a six-read simultaneous upper bound on the wheel.

There are 22 forbidden raw-span edges in the first case and 16 in the second. The raw-span graph is not the normalized-span graph: pairs in different parity fibers may be shifted by different offsets when moving from S to P. Parity never changes within an individual conflict pair, but the colors must work globally.

Use the following raw span tags (unlisted spans receive zero):
```
second only: 28:0, 30:1, 32:0, 34:2, 36:1, 38:2, 40:2, 42:0, 44:2, 46:1, 48:0, 50:1, 52:2, 54:2, 56:1
both planes: one precisely at 28, 32, 34, 38, 40, 44, 46, 50, 52, 56
```

The actual-prime triangle on physical spans 36, 40, 48 rules out two symbols with only second bits. The 36–40 edge still has distance two with both upper planes, ruling out an untagged decoder. The following starts are checked by trial division including all interlopers:
- 36,40: 27791 and 274831; words 1323432 and 3323432.
- 36,48: 282677 and 517571; words 1243323 and 3643323.
- 40,48: 96959 and 5327857; words 7354212 and 3354212.

Coloring characterizes feasibility with the whole allowed tape; the per-transcript multicover census proves the stated small banks. Only the alphabet lower bounds are asserted on actual primes here. As before, this is a translated finite first-hit audit, not the prime-2 wall.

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
let hist={},pairs=[];for(const g of groups.values())for(let j=1;j<g.length;j++)for(let i=0;i<j;i++){let a=g[i],b=g[j];if(a.hit===b.hit)continue;let ds=a.s.flatMap((v,i)=>v===b.s[i]?[]:[i]);if(ds.length>2)continue;let n=pc(a.z^b.z);hist[ds.length+','+n]=(hist[ds.length+','+n]??0)+1;pairs.push({a:a.key,b:b.key,ds,n,mask:a.z^b.z,l:[a.hit,b.hit]});}
function S(w){return [...w].reduce((s,x)=>s+(+x>>1),0);}
function third(w){let r=[...w].map(Number),z=0,i=0;while(r.length){for(const n of r)z|=((n>>2)&1)<<i++;r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));}return z;}
function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}
function assertWord(w,p){if(!prime(p)||p<=7)throw Error('start');for(let h of w){let q=p+2*Number(h);for(let r=p+1;r<q;r++)if(prime(r))throw Error('interloper');if(!prime(q))throw Error('prime');p=q;}}

function full(v){let z=BigInt(v.z),t=BigInt(third(v.key));return z|(t<<28n);}
function pop(x){let a=0;while(x){x&=x-1n;a++;}return a;}
function minbank(ms){let seen=new Set(),min=100;function go(q,c){
 if(c>=min||seen.has(q))return;seen.add(q);let t=0n,k=100;
 for(const m of ms){const d=3-pop(m&q);if(d<=0)continue;const r=m&~q;if(c+d>=min)return;if(pop(r)<k){k=pop(r);t=r;}}
 if(!t){min=c;return;}while(t){let b=t&-t;t^=b;go(q|b,c+1);}
 }go(0n,0);return min;}

const color={"false":{"k":3,"y":{"28":0,"30":1,"32":0,"34":2,"36":1,"38":2,"40":2,"42":0,"44":2,"46":1,"48":0,"50":1,"52":2,"54":2,"56":1},"E":[[42,46],[50,54],[38,42],[44,48],[36,40],[48,52],[32,36],[30,34],[48,56],[46,54],[42,50],[40,48],[36,44],[44,56],[42,54],[30,42],[36,48],[52,56],[34,42],[30,38],[38,50],[28,36]],"viol":[]},"true":{"k":2,"y":{"28":1,"30":0,"32":1,"34":1,"36":0,"38":1,"40":1,"42":0,"44":1,"46":1,"48":0,"50":1,"52":1,"54":0,"56":1},"E":[[38,42],[42,46],[50,54],[36,40],[48,52],[32,36],[44,48],[30,34],[48,56],[46,54],[42,50],[40,48],[36,44],[34,42],[30,38],[28,36]],"viol":[]}};
const span=w=>[...w].reduce((s,x)=>s+2*Number(x),0);
const cert={"36,40":{"a":"1323432","b":"3323432","ds":[0,6],"n":2,"mask":129,"l":[1,-1],"ps":[27791,274831],"h":2},"36,48":{"a":"1243323","b":"3643323","ds":[1,6],"n":2,"mask":129,"l":[-1,1],"ps":[282677,517571],"h":3},"40,48":{"a":"7354212","b":"3354212","ds":[0,6],"n":0,"mask":0,"l":[1,2],"ps":[96959,5327857],"h":2}};
for(const [key,v] of Object.entries(cert)){
 assertWord(v.a,v.ps[0]);assertWord(v.b,v.ps[1]);
 const a=obs([...v.a].map(Number)),b=obs([...v.b].map(Number));
 if(key!==[span(v.a),span(v.b)].sort((x,y)=>x-y).join()
 ||a.p!==b.p||a.hit===b.hit||a.s.filter((x,i)=>x!==b.s[i]).length>2||pc(a.z^b.z)>=3)throw Error('triangle');
 if(key==='36,40'&&pc(a.z^b.z)+pc(third(v.a)^third(v.b))>=3)throw Error('upper-plane edge');
}
for(const [upper,wanted] of [[false,{3:456,5:1}],[true,{3:831,4:1,5:7,6:1}]]){
 const tags=color[upper].y,T=w=>tags[span(w)]??0,tx=new Map(),E=new Set();
 for(const v of pairs)if(v.n+(upper?pc(third(v.a)^third(v.b)):0)<3){
  if(T(v.a)===T(v.b))throw Error('color');E.add([span(v.a),span(v.b)].sort((a,b)=>a-b).join());}
 if(E.size!==(upper?16:22))throw Error('edge count');
 for(const g of groups.values())for(const v of g){const s=v.s.map(x=>x+1).join(''),z=upper?full(v):BigInt(v.z);
  for(let i=-1;i<21;i++)for(let a=0;a<(i<0?1:3);a++){
   if(i>=0&&s[i]==a)continue;const t=i<0?s:s.slice(0,i)+a+s.slice(i+1),u=v.p+'_'+T(v.key)+'_'+t;
   if(!tx.has(u))tx.set(u,[]);tx.get(u).push({z,h:v.hit});}}
 const counts={};for(const g of tx.values()){
  const ms=[];for(let i=0;i<g.length;i++)for(let j=0;j<i;j++)if(g[i].h!==g[j].h)ms.push(g[i].z^g[j].z);
  if(ms.length){let k=minbank(ms);counts[k]=(counts[k]??0)+1;}}
 if(JSON.stringify(counts)!==JSON.stringify(wanted))throw Error('budget census');
}
```
