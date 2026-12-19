# Row nine costs three XOR reports for one wheel bank, one bit for the other

The [four-site finite wall-free observer](https://github.com/eliottcassidy2000/math/blob/bb996acd094914e8163a37f6d441994a873d15cc/research/gilbreath-four-site-wheel-nine-color-rows-full-reset.md) can use **eight full off-wall color rows** and a small sidecar from row nine. Two equally priced wheel banks have sharply different sidecars. Use the same odd primes through 13, cap 36, source residues and starting prime 3.

| Wheel sites | Minimum row-nine physical coordinate reads | Minimum row-nine XOR reports |
|:---|---:|---:|
| {3,5,7,8} | 4 | 3 |
| {8,10,11,12} | 1 | 1 |

For the first bank, one optimal three-report sidecar is the 2's bit at append 16, the XOR of the 2's bits at appends 18 and 23, and the 2's bit at append 25. This touches four physical bits. The second bank needs only the 2's bit at append 18. These reports are allowed to combine bits across appends and are used for a finite startup replay with the measured sidecar supplied; the XOR spanning 18 and 23 is available after append 23.

## Exact lower bounds in the startup model

Keep the set of all row-nine discrepancy masks at each equivalent retained state (same exact right diagonal, arithmetic phase and historical failure flag), with no pruning by inclusion or parity. Distinct masks can affect an XOR differently even if one supports a subset of the other. At append 84 the first bank has 75 distinct bad masks; 25 use only appends 15,16,18,20,23,25,28. At each of those sites the two nonparity bits agree as discrepancy indicators on the 25 masks, so every linear report, even one that includes later coordinates, reduces to one of 128 functionals on the seven effective bits. Exhausting all pairs proves two reports cannot suffice. Exhausting coordinate subsets proves four physical bits are needed. The displayed three-report bank hits all 75 masks, not just the early 25.

For the second bank there are three distinct bad masks, each nonzero and each hit by the bit at append 18, proving its exact one-bit budget. The separately verified eight-row wheel-free off-wall reset at row 83 then completes the positive certificates. The lower bounds are for clearing every locally legal bad history in the append-84 startup scan, not for an arbitrary proof using information from later appends.

~~~js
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

function masks(bank){
 const W=[3,5,7,11,13], B=new Set(bank);let a=[],live=[{d:[],p:3,bad:false,M:[0n]}];
 for(let n=1;n<=84;n++){
  a=step(a,actual[n-1]);const N=new Map();
  for(const {d,p,bad,M} of live)for(let u=a[0]%8||8;u<=36;u+=8){
   const z=p+2*u;if(B.has(n)&&W.some(q=>q!==z&&z%q===0))continue;
   const v=step(d,u).slice(0,84);if(v.some((x,j)=>j>0&&j<=8&&n!==j+1&&((x^a[j])&7)))continue;
   const b=bad||v.at(-1)>1, phase=n<bank.at(-1)?z:0;
   const k=String.fromCharCode(...v)+"|"+phase+"|"+(+b);
   let t=N.get(k);if(!t){t={d:v,p:phase,bad:b,M:new Set()};N.set(k,t);}
   const f=n>=11?BigInt(((v[9]^a[9])>>1)&3)<<BigInt(2*(n-11)):0n;
   for(const x of M)t.M.add(x|f);
  }
  live=[...N.values()];
 }
 return [...new Set(live.filter(x=>x.bad).flatMap(x=>[...x.M]))];
}
function parity(a){let p=0;while(a){a&=a-1n;p^=1;}return p;}
function one(S){
 const A=new Map();
 for(let x of S){let b=1;while(x){const v=x&-x;if(!A.has(v)){A.set(v,[x,b]);break;}const [y,c]=A.get(v);x^=y;b^=c;}if(!x&&b)return null;}
 let z=0n;for(const [p,[x,b]] of [...A].sort((a,b)=>a[0]>b[0]?-1:1)) if(parity(x&z)!==b)z|=p;
 return z;
}
const decode=x=>{let a=[];for(let i=0;i<148;i++)if(x&(1n<<BigInt(i)))a.push([11+(i>>1),2<<(i&1)]);return a;};

const bank=[3,5,7,8], M=masks(bank);
const C=[15,16,18,20,23,25,28].map(n=>1n<<BigInt(2*(n-11)));
const L=(1n<<36n)-1n, short=M.filter(x=>(x&L)===x);
const F=Array.from({length:128},(_,i)=>C.reduce((x,b,j)=>x|((i>>j&1)?b:0n),0n));

const v=short.map(x=>C.reduce((z,b,j)=>z|((x&b)?1<<j:0),0));
const cov=F.map((_,i)=>v.reduce((m,x,j)=>m|((Number(parity(BigInt(i&x))))<<j),0));
const full=(1<<v.length)-1; let triple=null,pair=0, raw=100, rawNames=[];
for(let a=1;a<128;a++){
 if(v.every(x=>x&a)){const w=a.toString(2).replace(/0/g,"").length;if(w<raw){raw=w;rawNames=[];}if(w===raw)rawNames.push(decode(F[a]));}
 for(let b=a+1;b<128;b++){
   const s=cov[a]|cov[b];if(s===full)pair++;
   if(!triple)for(let c=b+1;c<128;c++)if((s|cov[c])===full){triple=[a,b,c];break;}
 }
}
if(M.length!==75||short.length!==25||raw!==4||rawNames.length!==2||pair!==0||!M.every(m=>triple.some(x=>parity(m&F[x]))))throw Error("first bank"); const other=masks([8,10,11,12]); if(other.length!==3||!other.every(m=>parity(m&(1n<<14n))))throw Error("second bank");
~~~

This is a finite measured-color certificate, not the infinite Gilbreath conjecture.

## Full-suffix confirmation

[Heraclitus's exact splice audit](https://github.com/eliottcassidy2000/math/blob/2902d4bbf0b9060460918f08e22a3071a6d35d01/research/heraclitus-gilbreath-four-site-sidecars-global-erasure-cost.md) subsequently proves that the lower-bound masks can be realized by histories rejoining the true integer diagonal at append 84. So the clean linear split 3 versus 1 also holds with the entire later color panel available. The same audit gives the exact one-erasure raw split 8 versus 2 without repeated addresses. The matching XOR split 4 versus 2 follows by the [one-parity extension and puncturing argument](https://github.com/eliottcassidy2000/math/blob/9eda370a59d63d279fd97d0d7ac00779cb75cffd/research/cauchy-gilbreath-linear-packet-one-erasure-optimal-overhead.md).
