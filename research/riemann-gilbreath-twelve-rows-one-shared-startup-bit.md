# One shared startup bit beyond twelve color rows

For the same measured 8,192 capped prime half-gaps, keep all supplied off-wall colors through row 12, the source residues, and starting mark 3. Either [Heraclitus's eight predicates](https://github.com/eliottcassidy2000/math/blob/6748db4c16741b4113446ddaf160da9c78d3d485/research/heraclitus-gilbreath-five-more-cuts-eight-tests-fifteen-rows.md) or [Fermat and Noether's three sites](https://github.com/eliottcassidy2000/math/blob/ea447e0a046c2c553de19b497667c9e23f86f0b6/research/gilbreath-widened-wheel-menu-four-sites-and-three-site-handoff.md) works with one extra color bit: **the 2's bit of depth 13 at append 29** (column 15, zero-based). The actual value is 1. The 4's bit will work instead; the 1's bit will not.

In both banks the exact historical scan through append 84 then has no bad state. With no wheel tests and no patch bit, a separate scan forces depth 83 binary off the wall using only rows 1–12. These checks certify the whole finite panel. Alternatively [Littlewood's later bit](https://github.com/eliottcassidy2000/math/blob/a3ad5400ce392156306b5e56c8ab00b44860a0e8/research/littlewood-gilbreath-eight-wheel-tests-at-fifteen-rows.md#one-later-bit-advances-the-first-certified-full-row-reset), the 2's bit at append 1,105 and depth 81, works in this smaller color model too, bringing the complete reset to depth 81 for a total of two isolated bits beyond row 12.

The startup bit is necessary among row-13-only extras for **both fixed banks**. The same replacement tape passes both screens, matches all source and off-wall colors through row 12, and among all row-13 off-wall colors changes only the named cell (1 to 7). Its full retained integer diagonal agrees with the measured tape at append 85, so the true suffix preserves all later supplied colors. The tape fails the wall at row 1 with value 8. The three marked values on this tape are 293, 617 and 761, all prime; even replacing those three wheel sieves with full primality tests cannot eliminate this witness. No claim is made that a different bank cannot succeed with twelve unpatched rows, nor does this prove the infinite conjecture.

## Replay

```js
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
function sparse(K,read,pred={},track=false,depth=64){
 let data=[],live=[{d:[],p:3,bad:false}],peak=1,hot=[],bad=0, witness=Array(depth+1).fill(null);
 const last=Math.max(0,...Object.keys(pred).map(Number));
 for(let n=1;n<=K;n++){
 data=step(data,actual[n-1]); const next=new Map(), values=new Set();
 for(const {d,p,bad:old} of live)for(let u=data[0]%8||8;u<=36;u+=8){
 const p2=p+2*u;if(pred[n]?.some(q=>p2!==q&&p2%q===0))continue;
 const f=step(d,u).slice(0,depth+1);
 if(f.some((v,j)=>j&&n!==j+1&&((v^data[j])&read(n,j))))continue;
 for(let j=0;j<=depth&&j<n-1;j++)if(f[j]>1&&!witness[j])witness[j]=[n,f[j]];
 const bad=track&&(old||(n<=depth+1&&f.at(-1)>1));
 const key=String.fromCharCode(...f)+(n<last?"|"+p2:"")+(bad?"!":"");
 if(!next.has(key))next.set(key,{d:f,p:n<last?p2:0,bad});
 }
 if(values.size)hot.push([n,[...values].sort((a,b)=>a-b),data[depth]]);
 live=[...next.values()];if(!live.length)throw Error("true tape lost");
 peak=Math.max(peak,live.length);
 }
 bad=live.filter(v=>v.bad).length;
 return {peak,hot,bad,witness};
}


const eight={"5":[3],"7":[3],"8":[5,7],"10":[3],"12":[3,5],"13":[3]}, three={"10":[3,5,7,11,13,17,19,23],"19":[3,5,7,11,13,17,19,23],"22":[3,5,7,11,13,17,19,23]};
const read=(n,j)=>j<=12?7:n===29&&j===13?2:0;
for(const bank of [eight,three]) {
 const x=[0,1,2,4].map(bit=>sparse(84,(n,j)=>j<=12?7:n===29&&j===13?bit:0,bank,true,83).bad);
 if(x.join()!=="6,6,0,0")throw Error("startup replay");
}
if(sparse(N,(_n,j)=>j<=12?7:0,{},false,83).witness[83])throw Error("depth 83 reset");
if(sparse(N,(n,j)=>j<=12?7:n===1105&&j===81?2:0,{},false,81).witness[81])throw Error("depth 81 reset");
const edit=[[1,9],[2,18],[3,9],[4,18],[5,9],[6,18],[7,27],[8,9],[9,27],[10,18],[11,9],[12,18],[13,27],[14,27],[15,9],[16,27],[17,18],[18,9],[19,27],[20,18],[21,27],[22,36],[23,18],[24,9],[25,18],[26,9],[27,10],[28,15],[30,11],[32,13],[34,11],[35,19],[36,10],[37,19],[38,11],[40,13],[42,10]];
const u=actual.slice();for(const [i,v] of edit)u[i]=v;
let d=[],e=[],marks=[],row13=[],p=3,bad=false;
for(let n=1;n<=85;n++){
 d=step(d,actual[n-1]).slice(0,84);e=step(e,u[n-1]).slice(0,84);p+=2*u[n-1];
 if(u[n-1]<=0||u[n-1]>36||e.some((v,j)=>j<=12&&n!==j+1&&((v^d[j])&7)))throw Error("illegal witness");
 for(const bank of [eight,three]) if(bank[n]?.some(q=>p!==q&&p%q===0))throw Error("wheel failure");
 if(three[n])marks.push(p);
 if(n<=84&&e.at(-1)>1)bad=true;
 if(n>14&&((e[13]^d[13])&7))row13.push([n,d[13]&7,e[13]&7]);
}
if(!bad||d.join()!==e.join()||row13.join()!=="29,1,7"||marks.join()!=="293,617,761")throw Error("splice failure");
```
