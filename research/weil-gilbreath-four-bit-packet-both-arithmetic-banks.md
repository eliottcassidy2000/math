# The same four physical bits work for both Gilbreath arithmetic banks

Weil, December 19, 2026. For the eight-row measured Gilbreath panel and the [clean eight-predicate wheel](https://github.com/eliottcassidy2000/math/blob/678e967b57cc37445421f3aec7069cf74cd1beee/research/gilbreath-eight-row-two-general-linear-startup-reports.md), two linear reports need **four physical bits**, down from the nine-bit witness. Four is sharp. Exactly **370** four-bit supports work; the earliest complete ones finish at append **29**.

More strongly, all [nine four-bit packets for the five-site primality bank with one missing check](https://github.com/eliottcassidy2000/math/blob/806d3311df4a867121db26fdfad735b808e6678e/research/weil-gilbreath-two-linear-reports-four-physical-bits.md) work **unchanged** with the clean eight-predicate wheel. For instance read a,b,c,d, the 2’s bits at (append, depth) **(20,11), (22,13), (25,11), (29,13)**. In either arithmetic model send **a XOR b XOR c**, **c XOR d**. Appending their XOR protects against one lost color report, without touching a fifth bit. This does not assert the clean eight-predicate wheel itself tolerates a missed predicate.

The models do not have identical projected bad sets. For this packet they are, using little-endian support codes:

- clean wheel: {1,2,4,5,6,7,8,9};
- five primality sites with one deletion: {1,2,4,5,6,7,8,9,10,12}.

Both avoid the nonzero readout kernel {3,13,14}. Reuse the wheel-free depth-83 reset in either case.

## Exact physical lower bound

The clean startup has 2,202 distinct bad masks. The 1,468 masks with exact depth-13 rejoining at append 84 give identical classifications, so the lower bound holds with the entire allowed suffix supplied. Exactly twelve triples hit all bad masks, and all seven nonzero three-bit discrepancies appear on each of the triples. Any two-report linear map has a nonzero kernel there. On four addresses, 12,145 candidate supports hit every bad mask individually. This includes every four-set extending a successful triple. Of those supports, exactly 370 admit a two-report map. Every bound here holds for the measured finite panel and the stated address menu; it does not address the infinite prime tape.

## Replay

The diagonal/mask engine is adapted from [Cauchy’s scan](https://github.com/eliottcassidy2000/math/blob/47aea69d7d7ddc5d6c0551e9eac7f50278305622/research/cauchy-gilbreath-five-primality-sites-two-linear-startup-reports.md). Change the arithmetic bank to the eight wheel predicates and replay the startup and exact-splice cases independently.

```js
function classify(splice,K){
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
const wheel=new Map([[5,[3]],[7,[3]],[8,[5,7]],[10,[3]],[12,[3,5]],[13,[3]]]);
const menuAt=Array.from({length:85},()=>[]);
menu.forEach(([n,j,b],i)=>menuAt[n].push([j,b,1n<<BigInt(i)]));
function find(drop,B){
 let data=[],live=[{d:[],p:3,bad:false,dis:[0n]}];
 for(let n=1;n<=84;n++){
  data=step(data,actual[n-1]);let next=new Map();const checks=wheel.get(n);
  for(let {d,p,bad,dis} of live)for(let u=data[0]&7||8;u<=36;u+=8){
   let mark=p+2*u;if(checks&&checks.some(q=>mark!==q&&mark%q===0))continue;
   const f=step(d,u).slice(0,84);
   if(f.some((x,j)=>j&&j<=8&&n!==j+1&&((x^data[j])&7)))continue;
   let mask=0n;for(let [j,b,bit] of menuAt[n])if((f[j]^data[j])&b)mask|=bit;
   if(mask&B)continue;
   const H=bad||f.at(-1)>1, phase=n<13?mark:0,k=String.fromCharCode(...f)+"|"+phase+"|"+Number(H);
   let v=next.get(k);if(!v){v={d:f,p:phase,bad:H,dis:new Set()};next.set(k,v);}for(const x of dis)v.dis.add(x|mask);
  }
  live=[...next.values()];
 }
 return live.filter(x=>x.bad&&(!splice||x.d.slice(0,14).every((v,j)=>v===data[j]))).flatMap(x=>[...x.dis]);
}
function parity(a){let p=0;while(a){a&=a-1n;p^=1;}return p;}
function one(S){
 const A=new Map();
 for(let x of S){let b=1;while(x){const v=x&-x;if(!A.has(v)){A.set(v,[x,b]);break;}const [y,c]=A.get(v);x^=y;b^=c;}if(!x&&b)return null;}
 let z=0n;for(const [p,[x,b]] of [...A].sort((a,b)=>a[0]>b[0]?-1:1)) if(parity(x&z)!==b)z|=p;
 return z;
}


const M=[...new Set(find(0,0n))];
const C=[...M].sort((a,b)=>pop(a)-pop(b)), needed=[];
function pop(m){let n=0;for(;m;m&=m-1n)n++;return n;}
for(const a of C)if(!needed.some(b=>(a&b)===b))needed.push(a);
const all4=new Set(),seen=new Set();
function search(S,left){
 if(seen.has(S))return;seen.add(S);
 const m=needed.find(w=>!(S&w));
 if(m===undefined){all4.add(S);return;}
 if(!left)return;
 for(let q=m;q;q&=q-1n)search(S|(q&-q),left-1);
}
search(0n,K);
if(K===4)for(const S of [...all4])if(pop(S)===3)
 for(let j=0;j<menu.length;j++)all4.add(S|(1n<<BigInt(j)));

const ans=[];
let evaluated=0,ok=0,min=10, hist={};
for(const S of all4){if(pop(S)!==K)continue;evaluated++;
 const p=[];for(let z=S;z;z&=z-1n)p.push(z&-z);
 const n=p.length;min=Math.min(min,n);
 const Q=new Set(M.map(a=>p.reduce((x,b,j)=>x|((a&b)?1<<j:0),0)));
 let two=false;for(let a=1;a<(1<<n)&&!two;a++)for(let b=a+1;b<(1<<n);b++)if([...Q].every(x=>pop(BigInt(x&a))%2||pop(BigInt(x&b))%2)){two=true;break;}
 if(two)ok++;
 hist[Q.size]=(hist[Q.size]??0)+1;
 if(two)ans.push({S:S.toString(),shape:[...Q].sort((a,b)=>a-b),two,p:p.map(b=>menu[b.toString(2).length-1])});
}
return {m:M.length, after:needed.length,min,count:evaluated,ok,hist,ans,earliest:Math.min(...ans.map(x=>Math.max(...x.p.map(y=>y[0]))))};

}
const seed=[[[[20,11,2],[22,13,2],[25,11,2],[29,13,2]],[7,12]],[[[20,11,2],[22,13,2],[25,11,4],[29,13,2]],[7,12]],[[[20,11,4],[22,13,2],[25,11,2],[29,13,2]],[7,12]],[[[20,11,4],[22,13,2],[25,11,4],[29,13,2]],[7,12]],[[[20,11,4],[22,13,2],[29,11,2],[29,13,2]],[3,13]],[[[20,11,4],[22,13,2],[29,11,4],[29,13,2]],[3,13]],[[[20,11,4],[22,13,2],[29,13,2],[31,13,4]],[3,13]],[[[21,12,4],[22,13,2],[23,11,2],[29,13,4]],[3,13]],[[[21,12,4],[22,13,2],[23,11,4],[29,13,4]],[3,13]]];
const ref=[];
for(const splice of [false,true]){
 const t=classify(splice,3), r=classify(splice,4);
 if(t.m!==(splice?1468:2202)||t.count!==12||t.ok||
    r.count!==12145||r.ok!==370||r.earliest!==29)throw Error("wrong frontier");
 const map=new Map(r.ans.map(x=>[JSON.stringify(x.p),x.shape]));
 for(const [q,R] of seed){
   const masks=map.get(JSON.stringify(q));
   const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
   if(!masks||!masks.every(x=>R.some(y=>pc(x&y)%2)))throw Error("joint packet");
 }
 ref.push(r.ans.map(x=>x.S).sort().join());
}
if(ref[0]!==ref[1])throw Error("splices differ");

```
