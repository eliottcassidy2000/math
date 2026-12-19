# The exact trusted span alphabet under two independent faults

Take the width-seven translated half-gap audit at ordinary cap 14, with at most two gaps above 8, after primes above 7. Keep full cone parity, allow one arbitrary wrong ternary comparison sign, and **independently** allow one wrong fresh bit. Neither endpoint is pinned. The trusted tag is a fixed function of the parity-normalized span S. Write S=Σ floor(h_i/2), with h_i the half-gaps. Given the top-row parity, S is exactly the span divided by 4 after subtracting the known parity contribution.

* With second bits only, **four span symbols are necessary and sufficient**; S mod 4 works, with three fresh reads chosen together after the noisy transcript and the tag. This is the operational equivalent of physical span mod 16 when parity is known (four effective possibilities).
* If all third bits are also allowed, **three span symbols are necessary and sufficient**; S mod 3 works, with at most six transcript-selected fresh reads on the wheel. The six-read finite maximum is a wheel bound, not claimed on actual primes. Different bits of the same cell may be read in this fuller bank.

Here the number of symbols measures the tag, not the bits needed to write it. This strengthens the [mod-5 construction](https://github.com/eliottcassidy2000/math/blob/5e2e497cbd02f3900a3875a0412154dde26a4404/research/gilbreath-wrong-sign-span-mod5-mod7-fresh-faults.md) in alphabet size, and complements [the no-span obstruction](https://github.com/eliottcassidy2000/math/blob/77893bd9e7fe8aeaefd9d6ec604aaaa99bc41ccc/research/gilbreath-width-seven-full-upper-planes-one-lie-impossible.md).

A pair with equal parity and sign Hamming distance at most two admits a common one-error sign report. If its first-hit labels differ and its full allowed fresh-bit distance is at most two, no decoder tolerating one fresh lie can distinguish it, even adaptively. Thus the tag must properly color the graph of such pairs on S. There are 19 edges with only second bits and 14 with both upper planes. Reduction mod 4 and mod 3 respectively properly color those wheel graphs. Conversely, after the tag, choose a bank in each candidate fiber meeting each unlike-label difference mask at least three times. All 271 ambiguous mod-4 fibers admit three jointly selected second bits. The mod-3 two-plane histogram of minimal simultaneous banks is 754 of size 3, one of size 4, five of size 5, one of size 6.

### Actual-prime lower bounds

The following consecutive-prime starts certify all edges of a K4 on spans S=7,8,9,10 for second bits. The three edges on S=8,9,10 are still conflicts when both upper planes are included. Within each edge the full parity tapes agree.

- 7,8: starts 429899 and 3427777; words 1323613 and 3323613.
- 7,9: starts 883213 and 229727; words 2613231 and 6613231.
- 7,10: starts 282677 and 517571; words 1243323 and 3643323.
- 8,9: starts 1570871 and 95701; words 1323435 and 3323435.
- 8,10: starts 3431459 and 8688571; words 7354321 and 3354321.
- 9,10: starts 166601 and 8573737; words 1323426 and 3323426.

The lower bound is for a fixed tag of S. Raw span tags or parity-dependent choice of tag are distinct models unless their respective conflict graph is also checked.

### Independent replay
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
const certs={"7,8":{"a":"1323613","b":"3323613","ds":[0,6],"n":2,"mask":129,"l":[1,-1],"c":2,"starts":[429899,3427777]},"7,9":{"a":"2613231","b":"6613231","ds":[0,11],"n":0,"mask":0,"l":[1,2],"c":1,"starts":[883213,229727]},"7,10":{"a":"1243323","b":"3643323","ds":[1,6],"n":2,"mask":129,"l":[-1,1],"c":2,"starts":[282677,517571]},"8,9":{"a":"1323435","b":"3323435","ds":[0,6],"n":2,"mask":129,"l":[1,-1],"c":2,"starts":[1570871,95701]},"8,10":{"a":"7354321","b":"3354321","ds":[0,6],"n":0,"mask":0,"l":[1,2],"c":1,"starts":[3431459,8688571]},"9,10":{"a":"1323426","b":"3323426","ds":[0,6],"n":2,"mask":129,"l":[1,-1],"c":2,"starts":[166601,8573737]}};
function S(w){return [...w].reduce((s,x)=>s+(+x>>1),0);}
function third(w){let r=[...w].map(Number),z=0,i=0;while(r.length){for(const n of r)z|=((n>>2)&1)<<i++;r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));}return z;}
function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}
function assertWord(w,p){if(!prime(p)||p<=7)throw Error('start');for(let h of w){let q=p+2*Number(h);for(let r=p+1;r<q;r++)if(prime(r))throw Error('interloper');if(!prime(q))throw Error('prime');p=q;}}
let e2=new Set(),e3=new Set();
for(const v of pairs){let a=S(v.a),b=S(v.b), t=pc(third(v.a)^third(v.b));
 if(v.n<3){e2.add([Math.min(a,b),Math.max(a,b)].join());if(a%4===b%4)throw Error('quaternary tag');}
 if(v.n+t<3){e3.add([Math.min(a,b),Math.max(a,b)].join());if(a%3===b%3)throw Error('trit');}}
if(e2.size!==19||e3.size!==14)throw Error('color census');
for(const [k,v] of Object.entries(certs)){
 assertWord(v.a,v.starts[0]);assertWord(v.b,v.starts[1]);
 const a=obs([...v.a].map(Number)),b=obs([...v.b].map(Number));
 if(k!==[S(v.a),S(v.b)].sort((x,y)=>x-y).join()||a.p!==b.p||a.hit===b.hit||a.s.filter((x,i)=>x!==b.s[i]).length>2||pc(a.z^b.z)>=3)throw Error('K4 edge');
 if(["8,9","8,10","9,10"].includes(k)&&pc(a.z^b.z)+pc(third(v.a)^third(v.b))>=3)throw Error('K3 edge');
}
function full(v){let z=BigInt(v.z),t=BigInt(third(v.key));return z|(t<<28n);}
function pop(x){let a=0;while(x){x&=x-1n;a++;}return a;}
function minbank(ms){let seen=new Set(),min=100;function go(q,c){
 if(c>=min||seen.has(q))return;seen.add(q);let t=0n,k=100;
 for(const m of ms){const d=3-pop(m&q);if(d<=0)continue;const r=m&~q;if(c+d>=min)return;if(pop(r)<k){k=pop(r);t=r;}}
 if(!t){min=c;return;}while(t){let b=t&-t;t^=b;go(q|b,c+1);}
 }go(0n,0);return min;}
for(const [d,upper,wanted] of [[4,false,[271,0,0,0]],[3,true,[754,1,5,1]]]){
 const tx=new Map();
 for(const g of groups.values())for(const v of g){const s=v.s.map(x=>x+1).join(''),z=upper?full(v):BigInt(v.z);
  for(let i=-1;i<21;i++)for(let a=0;a<(i<0?1:3);a++){
   if(i>=0&&s[i]==a)continue;const t=i<0?s:s.slice(0,i)+a+s.slice(i+1),u=v.p+'_'+(S(v.key)%d)+'_'+t;
   if(!tx.has(u))tx.set(u,[]);tx.get(u).push({z,h:v.hit});}}
 const counts=[0,0,0,0];for(const g of tx.values()){
  const ms=[];for(let i=0;i<g.length;i++)for(let j=0;j<i;j++)if(g[i].h!==g[j].h)ms.push(g[i].z^g[j].z);
  if(ms.length)counts[minbank(ms)-3]++;}
 if(counts.join()!==wanted.join())throw Error('query census');
}
```
