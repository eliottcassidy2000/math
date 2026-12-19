# Eight color rows plus three shared bits certify the finite Gilbreath panel

Take the same measured 8,192 half-gap tape, source residues modulo 8, cap 36, and starting prime 3. Give all measured off-wall colors through row 8. Read only three more bits anywhere above those rows:

| Append (one-based) | Depth | Column (zero-based) | Bit value tested |
|---:|---:|---:|---:|
| 19 | 10 | 8 | 2's bit |
| 23 | 11 | 11 | 2's bit |
| 29 | 13 | 15 | 4's bit |

The three-bit patch works with **either** fixed bank in [the twelve-row shared-bit result](https://github.com/eliottcassidy2000/math/blob/fc0e9c1ed6bf1463250cec4446885091fe3dd3f6/research/riemann-gilbreath-twelve-rows-one-shared-startup-bit.md): eight divisibility predicates at six locations, or the wheel through 23 at the three locations 10, 19, 22. With either bank the exact scan through append 84 rules out all failures on wall rows 1–83. A separate scan, with **no** wheel or extra bits, certifies all off-wall entries of row 83 binary from the eight supplied rows alone (peak 9,419 states). Thus XOR certifies the remaining finite wall. Nine rows instead of eight need just the previous single depth-13 bit, and the wheel-free reset holds at depth 83 as well.

The three-bit bound is sharp **for each fixed bank among extra off-wall bits through depth 13**, not for arbitrary later coordinates or arbitrary wheels. Enumerate minimal masks of additional bits in which bad tapes disagree with the measured tape. Parity is already implied by the source residues. The candidate menu may be restricted to appends 1–84 for the upper bound; the identical minimal antichains of exact rejoins at append 85 give the lower bound with the suffix supplied too, for this startup-coordinate menu. There are 84 minimal masks in the eight-predicate case and 71 in the three-location case. Each case needs three bits. There are 12 optimal triples for the eight predicates, 31 for the three locations, and all 12 of the first set also work for the second. This is a certificate using measured colors, not a proof about all primes.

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



function run(bank,T){const H=8;
const D=83;
function st(old,u){const d=[u];for(let j=0;j<Math.min(old.length,D);j++)d.push(Math.abs(d[j]-old[j]));return d;}
function add(L,m){if(L.some(b=>(b&m)===b))return;for(let i=L.length-1;i>=0;i--)if((L[i]&m)===m)L.splice(i,1);L.push(m);}
const last=Math.max(...Object.keys(bank));let L=[{d:[],p:3,bad:false,M:[0n]}],data=[],peak=1;
for(let n=1;n<=T;n++){
data=st(data,actual[n-1]);const next=new Map();
for(const {d,p,bad,M} of L)for(let u=data[0]&7||8;u<=36;u+=8){
 const mark=p+2*u;if(bank[n]?.some(q=>mark!==q&&mark%q===0))continue;
 const f=st(d,u);if(f.some((v,j)=>j&&j<=H&&n!==j+1&&((v-data[j])&7)))continue;
 const b=bad||(n<=84&&f.at(-1)>1);
 const z=n<last?mark:0;
 const key=String.fromCharCode(...f)+"|"+z+"|"+Number(b);
 let v=next.get(key);if(!v){v={d:f,p:z,bad:b,M:[]};next.set(key,v);}
 let mismatch=0n;for(let j=H+1;j<=13&&j<n-1;j++)for(let k=1;k<=2;k++) if((f[j]^data[j])&(1<<k))mismatch|=1n<<BigInt((n-1)*26+(j-1)*2+k-1);
 for(const m of M)add(v.M,m|mismatch);
}
L=[...next.values()];peak=Math.max(peak,L.length);
}
const bad=[];for(const v of L)if(v.bad&&(T===84||v.d.every((x,i)=>x===data[i])))for(const m of v.M)add(bad,m);
return {peak,bad};
}

const eight={5:[3],7:[3],8:[5,7],10:[3],12:[3,5],13:[3]};
const three=Object.fromEntries([10,19,22].map(i=>[i,[3,5,7,11,13,17,19,23]]));
const tail=sparse(N,(_n,j)=>j<=8?7:0,{},false,83);
if(tail.witness[83]||tail.peak!==9419)throw Error("off-wall reset");
const patch=(n,j)=>j<=8?7:(n===19&&j===10||n===23&&j===11)?2:n===29&&j===13?4:0;
const w=a=>a.toString(2).split("1").length-1;
function minimum(clauses) {
 let best=4,seen=new Set(),sol=new Set();
 function go(x){
  if(seen.has(x))return;seen.add(x);
  const k=w(x);if(k>best)return;
  const r=clauses.filter(c=>!(x&c)).sort((a,b)=>w(a)-w(b));
  if(!r.length){if(k<best){best=k;sol.clear();}sol.add(x);return;}
  if(k===best)return;
  for(let m=r[0];m;m&=m-1n)go(x|(m&-m));
 }
 go(0n);return [best,sol.size];
}
const C=[eight,three].map((B,i)=>{
 if(sparse(84,patch,B,true,83).bad)throw Error("patched startup");
 const a=run(B,84).bad,b=run(B,85).bad;
 if(a.length!==[84,71][i]||a.map(String).sort().join()!==b.map(String).sort().join())throw Error("exact splice mismatch");
 if(minimum(a).join()!==[3,[12,31][i]].join())throw Error("minimum");
 return a;
});
if(minimum(C.flat()).join()!=="3,12")throw Error("shared optimum");
```
