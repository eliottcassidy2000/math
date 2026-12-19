# Seven color bits withstand a simultaneous prime-site and color erasure

Keep the [eight baseline rows and five prime sites](https://github.com/eliottcassidy2000/math/blob/ebdbb7175142a4ba6b6251fcd75ecabe6ceeb9d4/research/gilbreath-five-primality-erasure-eight-rows-four-bits.md) {8,14,16,17,19}. Preserve the four published extra bits at (append,depth,mask)
(17,10,2), (22,11,2), (25,11,2), (29,13,2).
Add **(17,11,4), (23,13,4), (29,13,4)**. The seven-bit bank certifies startup through row 83 despite **one missing prime check and one flagged missing color bit simultaneously**. Three added bits are necessary if the original four are retained and the added bits are chosen from the same rows 9–13 menu. The independent eight-row global reset is unaffected because neither loss touches those baseline rows.

For a chosen missing prime site, propagate the exact right diagonal and phase and the lasting bad-wall flag. For each state retain the smallest discrepancy count on the proposed color bank, while storing a representative full disagreement mask with that count. A higher count cannot help continuation; all future discrepancies add at marked new positions. A bad state survives if its cumulative discrepancy is at most one, precisely the histories a single erasure may hide.

The published bank already excludes every bad history with zero disagreements under any single prime deletion. Hence every bad history at distance at most one from those four bits has distance *exactly* one, and the extension need only hit its discrepancy mask outside the old four. Start with actual bad masks, optimize the hitting set, and iterate whenever the exact weighted scan still finds a bad history. The final hitting set has size three on 11 necessary masks and the full scan finds no bad state in any of the five prime-deletion cases. This does not assert seven is necessary if the original four may be exchanged.

Replay in the following code (the wrap-around budget and prime test are the same as in the linked startup):
~~~js

const answer=(()=>{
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

const pp=[3,5,7,11,13,17,19,23,29,31,37], sites=[8,14,16,17,19], menu=[];
for(let n=11;n<=84;n++)for(let j=9;j<=13;j++)if(j<n-1)for(let b of [2,4])menu.push([n,j,b]);
const menuAt=Array.from({length:85},()=>[]);
menu.forEach(([n,j,b],i)=>menuAt[n].push([j,b,1n<<BigInt(i)]));
function find(drop,B,weight=0){
 let data=[],live=[{d:[],p:3,bad:false,dis:0n,miss:0}];
 for(let n=1;n<=84;n++){
  data=step(data,actual[n-1]);let next=new Map();const checks=sites.includes(n)&&n!==drop;
  for(let {d,p,bad,dis,miss} of live)for(let u=data[0]&7||8;u<=36;u+=8){
   let mark=p+2*u;if(checks&&pp.some(q=>mark!==q&&mark%q===0))continue;
   const f=step(d,u).slice(0,84);
   if(f.some((x,j)=>j&&j<=8&&n!==j+1&&((x^data[j])&7)))continue;
   let mask=0n;for(let [j,b,bit] of menuAt[n])if((f[j]^data[j])&b)mask|=bit;
   const lost=miss+pop(mask&B);if(lost>weight)continue;
   const H=bad||f.at(-1)>1, phase=n<19?mark:0,k=String.fromCharCode(...f)+"|"+phase+"|"+Number(H);
   if(!next.has(k)||next.get(k).miss>lost)next.set(k,{d:f,p:phase,bad:H,dis:dis|mask,miss:lost});
  }
  live=[...next.values()];
 }
 return live.filter(x=>x.bad).map(x=>x.dis);
}

function pop(m){let n=0;for(;m;m&=m-1n)n++;return n;}
const fixed=[[17,10,2],[22,11,2],[25,11,2],[29,13,2]];
const B=menu.reduce((s,x,i)=>fixed.some(y=>String(x)===String(y))?s|1n<<BigInt(i):s,0n);
let obs=[];function add(m){m&=~B;if(!obs.some(x=>(x&m)===x)){obs=obs.filter(x=>(x&m)!==m);obs.push(m);}}
for(const d of sites)for(const m of find(d,B,1))add(m);
function cover(){
 let best=null,seen=new Set(),cost=1e9;
 function go(z,k){
  if(k>=cost||seen.has(z))return;seen.add(z);
  const e=obs.filter(x=>!(x&z)).sort((a,b)=>pop(a)-pop(b))[0];
  if(e===undefined){cost=k;best=z;return;}
  for(let x=e;x;x&=x-1n)go(z|(x&-x),k+1);
 }
 go(0n,0);return best;
}
for(let it=0;it<40;it++){
 if(obs.includes(0n))throw Error("infeasible");
 const extra=cover(),bank=B|extra;
 const f=sites.flatMap(d=>find(d,bank,1));
 if(!f.length && (pop(extra)!==3||String(menu.filter((_,i)=>extra>>BigInt(i)&1n))!=="17,11,4,23,13,4,29,13,4"))throw Error("optimum");
 if(!f.length)break;for(const m of f)add(m);
}
})();
~~~
This is a measured finite-panel readout, not a proof of the infinite Gilbreath conjecture.