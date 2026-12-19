# Drop both endpoint pins in the noisy-span first-hit audit

In the cap-14 model at width at least five (at most two gaps above 8), keep the full parity and direction transcript, but **neither endpoint gap**. Read physical span modulo 5 and modulo 7, with at most one wrong residue. Then one selected second-bit cell still suffices for the first-positive-hot label. In fact the full surviving list always has either one label or **at least five cells** each individually distinguishing all unlike labels. Hence one wrong residue plus up to two wrong fresh bits can be handled by taking five of these cells before their answers. For full word recovery without fresh faults, two fresh bits suffice and are necessary. This distinguishes a first-hit test from the [pinned full-word test](https://github.com/eliottcassidy2000/math/blob/35e0b9b7e3a18639d155312c72372ae18540fb56/research/gilbreath-pinned-noisy-span-exact-residue-budget.md).

The complete [wheel collision bank](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-span-collisions-are-unit-endpoint-transfers.md) has at most three candidates under a common parity/sign transcript. A noisy residue pair keeps the union of the two single-residue lists. All 1,425 two-word reports have full second-bit distance ≥5. There are exactly seven three-word reports: two with only one label, five with two labels, and in each two-label triple there are five cells isolating the singleton label. Every full-word pair in those triples also differs somewhere. For two full-word reads, select two cells splitting the three words: any cell distinguishing two leaves at most one duplicate pair, which is separated by a second cell. These locations can be chosen without waiting for their answers.

**Actual sharpness.** The report (2 mod 5, 2 mod 7) fits the three half-gap words (2,3,1,2,3), (4,5,3,4,5), (4,5,1,2,3), all with the same parity and direction log. Their physical spans are 22,42,30 respectively, with residue pairs (2,1),(2,0),(0,2). The words occur at consecutive-prime starts 1597, 50069 and 10313. Their first-hot labels are none, none, and depth two. Thus two fresh bits for full word recovery and one for first hit are necessary. For two possible fresh lies, a fixed five-bit first-hit bank is sharp already on the actual distance-five pair from the earlier [actual-prime certificate](https://github.com/eliottcassidy2000/math/blob/222fd10f7064eb6553b4e27d4545024bee869acb/research/gilbreath-noisy-span-tradeoff-actual-prime-certificates.md): choose the report with one residue from each word and apply the distance lower bound.

```js
function audit(C,N=37,K=2){
function key(w){let a=w,t=w.map(x=>x%2).join("")+"/";while(a.length>1){a=a.slice(1).map((x,i)=>x-a[i]);t+=a.map(x=>1+Math.sign(x)).join("");a=a.map(Math.abs);}return t;}
function ok(w){if(w.filter(x=>x>4).length>K)return false;const B=[0];for(const x of w)B.push(B.at(-1)+2*x);
return [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53].filter(p=>p<=B.length).every(p=>new Set(B.map(x=>x%p)).size<p);}
let cur=new Map();for(let a=1;a<=C;a++)for(let b=a+2;b<=C;b+=2)cur.set(a+":"+b,[[a],[b]]);
let counts=[],ex={},pinned=[];for(let n=1;n<=N&&cur.size;n++){
 let c=Array(8).fill(0),d=Array(8).fill(0);
 for(const [u,v] of cur.values()){
  const pin=+(u[0]===v[0])+2*+(u.at(-1)===v.at(-1))+4*+(u.reduce((s,x,i)=>s+x-v[i],0)===0);
  function hit(w){while(w.length){if(w[0]>1)return w.length;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return 0;}
  // start at positive depth; distance in depth is encoded by remaining length.
  const hu=hit(u.slice(1).map((x,i)=>Math.abs(x-u[i]))),hv=hit(v.slice(1).map((x,i)=>Math.abs(x-v[i])));
  c[pin]++;if(hu!==hv)d[pin]++;pinned.push([n,u,v,hu,hv]);
  for(let mask=0;mask<8;mask++)if((mask&pin)===mask){ex[mask]??=[n,u,v,hu,hv];if(hu!==hv)ex[mask+8]??=[n,u,v,hu,hv];}
 }
 counts.push([n,c,d]);const nxt=new Map,cache=new Map;
 function read(x){const s=x.join(",");if(!cache.has(s))cache.set(s,ok(x)?key(x):null);return cache.get(s);}
 for(const [u,v] of cur.values())for(let a=1;a<=C;a++)for(let b=a%2||2;b<=C;b+=2)for(const left of [false,true]){
 const x=left?[a,...u]:[...u,a],y=left?[b,...v]:[...v,b],s=x.join(","),t=y.join(","),id=s<t?s+":"+t:t+":"+s;
 if(nxt.has(id))continue;const k=read(x);if(k!==null&&k===read(y))nxt.set(id,[x,y]);}
 cur=nxt;
 }return {C,K,counts,ex,pinned};}

const G=new Map();
function data(a){
 let k=a.map(x=>x&1).join("")+":",f=[],h=0,i=0,p=a.reduce((s,x)=>s+2*x,0);
 while(a.length){f.push(...a.map(x=>x>>1&1));if(i&&!h&&a[0]>1)h=i;
 const d=a.slice(1).map((x,j)=>x-a[j]);k+=d.map(x=>Math.sign(x)+1).join("");a=d.map(Math.abs);i++;}
 return {k,f,h,p};
}
const bank=audit(7,17);
if(bank.counts.length!==15)throw Error("frontier");
for(const [n,u,v] of bank.pinned)if(n>=5)for(const a of [u,v]){
 const d=data(a),g=G.get(d.k)||new Map();g.set(a.join(),d);G.set(d.k,g);
}
let pairs=0,triples=0,relevant=0;
for(const g of G.values())for(let p=0;p<5;p++)for(let q=0;q<7;q++){
 const b=[...g.values()].filter(x=>x.p%5===p||x.p%7===q);
 if(b.length<2)continue;
 if(b.length>3)throw Error("size");
 if(b.length===2)pairs++;else triples++;
 const C=[];
 for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++){
  const d=b[i].f.map((x,k)=>x^b[j].f[k]);
  if(d.reduce((x,y)=>x+y,0)<5)throw Error("distance");
  if(b[i].h!==b[j].h)C.push(d);
 }
 if(C.length){
  if(b.length===3)relevant++;
  if(C[0].reduce((s,_,i)=>s+Number(C.every(x=>x[i])),0)<5)throw Error("shared bits");
 }
}
if(pairs!==1425||triples!==7||relevant!==5)throw Error("census");
const prime=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
const cases=[[1597,[2,3,1,2,3]],[50069,[4,5,3,4,5]],[10313,[4,5,1,2,3]]];
const ds=cases.map(([x,w])=>{
 let p=x,P=new Set([x]);for(const a of w){p+=2*a;P.add(p);}
 for(let i=x;i<=p;i++)if(prime(i)!==P.has(i))throw Error("prime window");
 return data(w);
});
if(ds.some(x=>x.k!==ds[0].k||(x.p%5!==2&&x.p%7!==2))||ds.map(x=>x.h).join()!=="0,0,2")throw Error("witness");
```
This concerns translated capped cones only.
