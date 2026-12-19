# The clean seven-row wheel needs five reports on the named bit bank

With seven supplied off-wall rows, the fixed eight wheel predicates, and the [named eight-bit startup bank](https://github.com/eliottcassidy2000/math/blob/28e56d38c1f741ba308706042f2cf7063ccb87ca/research/gilbreath-seven-color-rows-residue-only-wheel-depth86.md), exactly **five XOR reports** are necessary and sufficient. Unlike [the five-primality-site erasure model](https://github.com/eliottcassidy2000/math/blob/00b7754e1d73674c01983923057006a5248f39bf/research/cauchy-gilbreath-seven-rows-eight-bit-packet-exact-rank.md), the clean eight-predicate model cannot omit any of the eight physical addresses if constrained to that bank. The five reports save transmission, not physical reads. The bulk binary reset at row 86 is independent of these reports.

In the previously named order A–H, send **A XOR B XOR C, A XOR B XOR D, E, F XOR G, H**. Appending the parity of the five reports tolerates one erased report, and six then is exact by deleting any one report from a safe bank. The wheel predicates are held exact.

## Complete-suffix lower bound

There are 113 distinct bad projections onto the eight addresses. For each projection a separate continuation search finds a bad history that exactly rejoins the measured diagonal through row 13 at append 87. The unchanged suffix therefore preserves every observation in this model. The projection lower bound is not based only on locally feasible histories. The numbers of surviving kernel subspaces of dimensions 0–4 are **1, 142, 1,621, 560, 0**. Thus five reports are necessary; equivalent bases are allowed. In addition, each of the eight coordinate unit vectors occurs as a bad projection. Omitting any one address would leave its unit discrepancy invisible, even if arbitrary linear reports of the other seven bits were allowed. These counts concern this physical bank, not arbitrary addresses. The prime-gap conjecture is open.

```js
const a=(()=>{
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};

const pp=[3,5,7], sites=[5,7,8,10,12,13], menu=[],bank=new Map([[5,[3]],[7,[3]],[8,[5,7]],[10,[3]],[12,[3,5]],[13,[3]]]);
for(let n=10;n<=87;n++)for(let j=8;j<=13;j++)if(j<n-1)for(let b of [2,4])menu.push([n,j,b]);
const menuAt=Array.from({length:88},()=>[]);
menu.forEach(([n,j,b],i)=>menuAt[n].push([j,b,1n<<BigInt(i)]));
function find(drop,B){
 let data=[],live=[{d:[],p:3,bad:false,dis:[0n]}];
 for(let n=1;n<=87;n++){
  data=step(data,actual[n-1]);let next=new Map();const checks=sites.includes(n)&&n!==drop;
  for(let {d,p,bad,dis} of live)for(let u=data[0]&7||8;u<=36;u+=8){
   let mark=p+2*u;if(checks&&bank.get(n).some(q=>mark!==q&&mark%q===0))continue;
   const f=step(d,u).slice(0,87);
   if(f.some((x,j)=>j&&j<=7&&n!==j+1&&((x^data[j])&7)))continue;
   let mask=0n;for(let [j,b,bit] of menuAt[n])if((f[j]^data[j])&b)mask|=bit;
   if(mask&B)continue;
   const H=bad||f.at(-1)>1, phase=n<13?mark:0,k=String.fromCharCode(...f)+"|"+phase+"|"+Number(H);
   let v=next.get(k);if(!v){v={d:f,p:phase,bad:H,dis:new Set()};next.set(k,v);}for(const x of dis)v.dis.add(x|mask);
  }
  live=[...next.values()];
 }
 return live.filter(x=>x.bad).flatMap(x=>[...x.dis]);
}
function parity(a){let p=0;while(a){a&=a-1n;p^=1;}return p;}
function one(S){
 const A=new Map();
 for(let x of S){let b=1;while(x){const v=x&-x;if(!A.has(v)){A.set(v,[x,b]);break;}const [y,c]=A.get(v);x^=y;b^=c;}if(!x&&b)return null;}
 let z=0n;for(const [p,[x,b]] of [...A].sort((a,b)=>a[0]>b[0]?-1:1)) if(parity(x&z)!==b)z|=p;
 return z;
}


const names=[[15,8,4],[23,8,4],[20,9,4],[23,9,4],[17,10,4],[17,11,4],[29,13,2],[29,13,4]];
const M=[...new Set(find(-1,0n))],K=names.map(x=>1n<<BigInt(menu.findIndex(a=>a.join()===x.join())));
const proj=[...new Set(M.map(m=>K.reduce((z,b,i)=>z|((m&b)?1<<i:0),0)))];
const Pbad=new Set(proj),counts=[1];let L=[[0]],saved=L;
for(let k=1;k<=8;k++){
 const next=new Map();
 for(const U of L){const set=new Set(U);
 for(let z=1;z<256;z++){if(Pbad.has(z)||set.has(z))continue;const V=U.map(x=>x^z);if(Math.min(...V)!==z||V.some(x=>Pbad.has(x)))continue;const W=[...U,...V].sort((a,b)=>a-b);next.set(W.join(),W);}}
 counts.push(next.size);L=[...next.values()];if(!L.length)break;saved=L;
}
let raw=9,reports=null,physical=9,num=0;
const w=x=>{let u=0;for(;x;x&=x-1)u++;return u;};
for(let b=0;b<256;b++)if(proj.every(m=>m&b))raw=Math.min(raw,w(b));
for(const u of saved){const r=[0];for(let v=1;v<256;v++){if(r.includes(v)||u.some(x=>parity(BigInt(x&v))))continue;r.push(...r.map(q=>q^v));}
 let b=0;for(const v of r)b|=v;const n=w(b);if(n<physical){physical=n;reports=r;num=1;}else if(n===physical)num++;
}
return {orig:M.length,proj,counts,raw,physical,reports,num};
})();
const b=(()=>{
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}

const N=8192,H=7,D=86,actual=primePanel();
const bank=new Map([[5,[3]],[7,[3]],[8,[5,7]],[10,[3]],[12,[3,5]],[13,[3]]]);
function step(old,u,limit){
 const d=[u];
 for(let i=0;i<Math.min(old.length,limit);i++)d.push(Math.abs(d[i]-old[i]));
 return d;
}

const points=[[15,8,2],[23,8,2],[20,9,2],[23,9,2],[17,10,2],[17,11,2],[29,13,1],[29,13,2]];
const dat=[[]],K=87;for(let n=1;n<=K;n++)dat.push(step(dat.at(-1),actual[n-1],13));
const group=Array.from({length:88},()=>[]);points.forEach(([n,j,b],i)=>group[n].push([j,b,i]));
const actualMasks=[1,48,16,49,17,28,12,60,44,8,24,40,56,61,57,25,29,140,156,172,188,152,184,136,168,185,41,9,42,26,58,128,176,144,160,177,200,216,232,248,212,244,196,228,249,194,242,210,246,132,180,148,164,32,134,166,150,182,179,130,146,178,162,153,145,157,66,98,82,114,115,65,112,113,76,108,92,124,88,120,72,104,121,81,106,90,122,89,64,80,105,73,68,69,116,84,93,2,34,18,50,51,4,52,20,192,240,208,204,220,252,236,5];
function splice(target){
 const dead=new Set(),t=[];
 function go(n,d,p,bad){
  if(n===K)return bad&&dat[n].every((x,j)=>x===d[j])?t.slice():null;
  const i=n+1,key=n+"|"+p+"|"+Number(bad)+"|"+String.fromCharCode(...d);if(dead.has(key))return null;
  const obs=dat[i];
  for(let u=(obs[0]&7)||8;u<=36;u+=8){
   const mark=p+2*u;if(bank.get(i)?.some(q=>mark!==q&&mark%q===0))continue;
   const f=step(d,u,D);if(f.some((x,j)=>j>0&&j<=H&&i!==j+1&&((x-obs[j])&7)))continue;
   if(group[i].some(([j,b,k])=>(((f[j]^obs[j])>>b)&1)!==((target>>k)&1)))continue;
   t.push(u);const r=go(i,f,i>=13?0:mark,bad||f.at(-1)>1);t.pop();if(r)return r;
  }
  dead.add(key);return null;
 }
 return go(0,[],3,false);
}
const saved=actualMasks.map(m=>[m,splice(m)]).filter(x=>x[1]);
return {saved,wanted:actualMasks.length};
})();
const reports=[7,11,16,96,128];
const odd=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
if(a.orig!==112861||a.proj.length!==113||a.counts.join()!=="1,142,1621,560,0"||
   a.raw!==8||a.physical!==8||b.saved.length!==113||b.wanted!==113||
   a.proj.some(x=>reports.every(y=>!odd(x&y))))throw Error("bad census");
console.log({counts:a.counts,raw:a.raw,physical:a.physical,splices:b.saved.length});
```
