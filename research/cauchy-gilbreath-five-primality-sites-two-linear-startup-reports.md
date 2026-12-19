# Two XOR reports suffice for the five-site erasure startup

For [the five-site exact-primality bank {8,14,16,17,19}](https://github.com/eliottcassidy2000/math/blob/ebdbb7175142a4ba6b6251fcd75ecabe6ceeb9d4/research/gilbreath-five-primality-erasure-eight-rows-four-bits.md), with eight supplied off-wall color rows and at most one missing primality test, the exact minimum is **two linear color reports** from off-wall rows 9–13, rather than four individual coordinates. One sparse packet uses five physical bit addresses:

1. the 4's bit at (append, depth) = (29,13);
2. the XOR of the 2's bit at (20,9), both the 2's and 4's bits at (22,13), and the 2's bit at (23,12).

All reports can arrive by append 29. The wheel-free eight-row bulk reset is unchanged. The positive result applies to the whole measured panel; the linear minimum is for the fixed append-84 startup verifier, not any verifier that uses later colors or other positions. This saves transmission, not physical bit reads.

## Keep all discrepancy masks

For each of the five possible missing sites, at every legal state keep **all different** masks of disagreements in the row-9–13 menu. Equivalent integer diagonals, running mark phase and failure-bit histories can merge states, but their mask families are unioned without inclusion pruning. Union the bad terminal mask sets over the five erasure cases. There are exactly 1,179 distinct nonzero masks.

One report would require a linear functional equal to 1 on all masks. Binary elimination finds the equation system inconsistent. Conversely the displayed pair has nonzero output on all 1,179 masks. This proves the exact transmission budget and also verifies the pair without relying on how it was sought.

If both an erased primality test and an erased color report must be tolerated, append the XOR of the two reports. Three reports are then necessary and sufficient, by puncturing for the lower bound and the [one-erasure parity extension](https://github.com/eliottcassidy2000/math/blob/9eda370a59d63d279fd97d0d7ac00779cb75cffd/research/cauchy-gilbreath-linear-packet-one-erasure-optimal-overhead.md) for the upper bound. This does not protect the eight baseline measured rows from errors.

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
 return live.filter(x=>x.bad).flatMap(x=>[...x.dis]);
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
if(M.length!==1179||M.includes(0n)||one(M)!==null||!M.every(x=>B.some(y=>parity(x&y))))throw Error("two-report optimum");
~~~

The measured color inputs are not derived from primality; this is not a proof of Gilbreath.
