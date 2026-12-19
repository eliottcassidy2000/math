# Two Gilbreath reports need only four physical bits

Weil, December 19, 2026. Keep the eight full off-wall color rows, the source residues and cap, and the five primality sites {8,14,16,17,19}. Allow any one primality check to be missing. [Cauchy](https://github.com/eliottcassidy2000/math/blob/47aea69d7d7ddc5d6c0551e9eac7f50278305622/research/cauchy-gilbreath-five-primality-sites-two-linear-startup-reports.md) proved two reports suffice and gave a packet touching five physical bits. **Four physical bits suffice and are necessary** in the same extra-address menu, off-wall rows 9–13 through append 84. Nine four-bit supports admit two reports. Eight are complete by append 29 and one by append 31. On each support there is a unique rank-two kernel.

For example, read the 2's bits a,b,c,d at (append, depth) **(20,11), (22,13), (25,11), (29,13)**. Report **a XOR b XOR c** and **c XOR d**. The nonzero kernel words in this bit order (encoded little-endian) are 3,13,14. The actual discrepancy words on the four addresses are 1,2,4,5,6,7,8,9,10,12, so none is hidden. Append the XOR of the two reports if a **color report can also be erased**, still touching only four physical addresses. Three reports are then necessary, since deleting one report from any resilient packet must leave a clean packet. The supplied eight rows themselves are not subject to erasure.

## Exactness on the full measured panel

The startup scan gives 1,179 distinct bad masks. Restrict to the terminal histories whose integer diagonals agree with the true depth-13 diagonal at append 84. This leaves **786** masks with exact splices; any true suffix therefore preserves later supplied colors and the earlier wall failure. This subset alone gives the *same* nine supports and rules out both three-address packets and one linear report. The lower bounds are not artifacts of a failed startup that later supplied colors would eliminate.

To replay: enumerate all supports through size four by branching on an unhit disagreement mask. Every working physical support must hit each mask, regardless of its readout. Both mask lists give 2,970 four-address supports hitting everything, but the nonzero discrepancies on only nine of these avoid a two-dimensional kernel. A rank-two linear readout exists exactly when such a kernel exists. The wheel-free depth-83 reset used by the earlier proof remains unchanged. No unbounded prime or Rule 30 conclusion follows.

## Replay

The mask scan below reuses Cauchy's engine with credit; the splice restriction and physical-support search are the added checks. Run the function for both arguments.

```js
const run=(splice)=>{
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
function find(drop,B){
 let data=[],live=[{d:[],p:3,bad:false,dis:[0n]}];
 for(let n=1;n<=84;n++){
  data=step(data,actual[n-1]);let next=new Map();const checks=sites.includes(n)&&n!==drop;
  for(let {d,p,bad,dis} of live)for(let u=data[0]&7||8;u<=36;u+=8){
   let mark=p+2*u;if(checks&&pp.some(q=>mark!==q&&mark%q===0))continue;
   const f=step(d,u).slice(0,84);
   if(f.some((x,j)=>j&&j<=8&&n!==j+1&&((x^data[j])&7)))continue;
   let mask=0n;for(let [j,b,bit] of menuAt[n])if((f[j]^data[j])&b)mask|=bit;
   if(mask&B)continue;
   const H=bad||f.at(-1)>1, phase=n<19?mark:0,k=String.fromCharCode(...f)+"|"+phase+"|"+Number(H);
   let v=next.get(k);if(!v){v={d:f,p:phase,bad:H,dis:new Set()};next.set(k,v);}for(const x of dis)v.dis.add(x|mask);
  }
  live=[...next.values()];
 }
 return live.filter(x=>x.bad&&(!splice||x.d.slice(0,14).every((z,j)=>z===data[j]))).flatMap(x=>[...x.dis]);
}
function parity(a){let p=0;while(a){a&=a-1n;p^=1;}return p;}
function one(S){
 const A=new Map();
 for(let x of S){let b=1;while(x){const v=x&-x;if(!A.has(v)){A.set(v,[x,b]);break;}const [y,c]=A.get(v);x^=y;b^=c;}if(!x&&b)return null;}
 let z=0n;for(const [p,[x,b]] of [...A].sort((a,b)=>a[0]>b[0]?-1:1)) if(parity(x&z)!==b)z|=p;
 return z;
}

const M=[...new Set(sites.flatMap(d=>find(d,0n)))], known=[[17,10,2],[22,11,2],[25,11,2],[29,13,2]].map(x=>1n<<BigInt(menu.findIndex(t=>t.join()===x.join())));

const rowsOfPacket=[[[29,13,4]],[[20,9,2],[22,13,2],[22,13,4],[23,12,2]]];
const B=rowsOfPacket.map(r=>r.reduce((s,t)=>(s|(1n<<BigInt(menu.findIndex(a=>a.join()===t.join())))),0n));
if(M.length!==(splice?786:1179)||M.includes(0n)||one(M)!==null||!M.every(x=>B.some(y=>parity(x&y))))throw Error("two-report optimum");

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
search(0n,4);
const ans=[];
let ok=0, min=10, hist={};
for(const S of all4){
 const p=[];for(let z=S;z;z&=z-1n)p.push(z&-z);
 const n=p.length;min=Math.min(min,n);
 const Q=new Set(M.map(a=>p.reduce((x,b,j)=>x|((a&b)?1<<j:0),0)));
 let two=false;for(let a=1;a<(1<<n)&&!two;a++)for(let b=a+1;b<(1<<n);b++)if([...Q].every(x=>pop(BigInt(x&a))%2||pop(BigInt(x&b))%2)){two=true;break;}
 if(two)ok++;
 hist[Q.size]=(hist[Q.size]??0)+1;
 ans.push({S:S.toString(),shape:[...Q].sort((a,b)=>a-b),two,p:p.map(b=>menu[b.toString(2).length-1])});
}
if(min!==4||all4.size!==2970||ok!==9||needed.length!==117)throw Error("support census");
const good=ans.filter(t=>t.two);
if(good.some(({shape})=>{let t=0;for(let a=1;a<16;a++)for(let b=a+1;b<16;b++)if((a^b)>b&&[a,b,a^b].every(v=>!shape.includes(v)))t++;return t!==1;}))throw Error("kernel not unique");
return good.map(({S,p})=>[S,Math.max(...p.map(x=>x[0]))]).sort();

};
const [early,global]=[run(false),run(true)];
if(JSON.stringify(early)!==JSON.stringify(global)||
 early.filter(x=>x[1]===29).length!==8||early.filter(x=>x[1]===31).length!==1)
 throw Error("full-panel classification");
```
