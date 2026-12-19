# Five XORs are optimal on the named eight-bit, seven-row startup bank

Fix [Paley's five exact-primality sites and eight named color bits](https://github.com/eliottcassidy2000/math/blob/5c35317cad777ffb21f88c52fb0472c53b11918e/research/gilbreath-seven-color-rows-residue-only-wheel-depth86.md#five-primality-site-addendum-the-same-color-bank-tolerates-one-erased-site). The entire finite certificate uses seven supplied off-wall rows and tolerates any one missing primality test. The extra color bits can be reported as **five XORs with no change to the physical addresses**. Five is optimal when reports may touch only those eight bits.

In the order
```
A=(15,8,4)   B=(23,8,4)   C=(20,9,4)   D=(23,9,4)
E=(17,10,4)  F=(17,11,4)  G=(29,13,2)  H=(29,13,4)
```
where coordinates are (append, depth, bit mask), send
```
A⊕B⊕C,   D,   A⊕B⊕F,   A⊕B⊕G,   H.
```
In fact the new packet no longer touches E: seven distinct physical bits suffice for this particular packet, though no seven-address optimality is claimed. Its reports arrive by append 29. A sixth report, the XOR of the five, also tolerates one erased color report at the same time as the primality erasure. The original baseline colors and source residues stay exact.

## Why fewer reports cannot work on these addresses

Keep all exact differences at each merged integer-diagonal state through append 87, not just inclusion-minimal supports. The union over five missing-prime cases has 87,538 differences before restriction to the named bits in rows 8–13. Restriction to the original eight addresses leaves 150 distinct nonzero vectors in F₂⁸. A report map is valid exactly when its kernel misses these 150. Exhausting the subspaces in the complement gives the following counts by dimension:

| Dimension | 0 | 1 | 2 | 3 | 4 |
|:--|--:|--:|--:|--:|--:|
| Number | 1 | 105 | 558 | 35 | 0 |

To enumerate dimension k+1, take a retained k-space U and add one whole coset z+U disjoint from the forbidden set, with z its smallest numeric representative. Deduplicate the resulting full spaces. Thus no dimension 4 or larger works; any four reports have kernel dimension at least 4. The given five-report bank has kernel {0,3,16,19,101,102,117,118} under the ordered eight-bit coordinates. The unchanged independent row-86 reset proves the rest of the finite wall.

The lower bound is for the fixed startup verifier and the stated physical bank. It does not exclude fewer reports that touch other addresses.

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
for(let n=10;n<=87;n++)for(let j=8;j<=13;j++)if(j<n-1)for(let b of [2,4])menu.push([n,j,b]);
const menuAt=Array.from({length:88},()=>[]);
menu.forEach(([n,j,b],i)=>menuAt[n].push([j,b,1n<<BigInt(i)]));
function find(drop,B){
 let data=[],live=[{d:[],p:3,bad:false,dis:[0n]}];
 for(let n=1;n<=87;n++){
  data=step(data,actual[n-1]);let next=new Map();const checks=sites.includes(n)&&n!==drop;
  for(let {d,p,bad,dis} of live)for(let u=data[0]&7||8;u<=36;u+=8){
   let mark=p+2*u;if(checks&&pp.some(q=>mark!==q&&mark%q===0))continue;
   const f=step(d,u).slice(0,87);
   if(f.some((x,j)=>j&&j<=7&&n!==j+1&&((x^data[j])&7)))continue;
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


const M=[...new Set(sites.flatMap(d=>find(d,0n)))], names=[[15,8,4],[23,8,4],[20,9,4],[23,9,4],[17,10,4],[17,11,4],[29,13,2],[29,13,4]];
const K=names.map(x=>1n<<BigInt(menu.findIndex(a=>a.join()===x.join())));
const proj=[...new Set(M.map(m=>K.reduce((z,b,i)=>z|((m&b)?1<<i:0),0)))];

if(M.length!==87538||proj.length!==150||proj.includes(0))throw Error("wrong mask set");
const Pbad=new Set(proj), counts=[1];let L=[[0]];
for(let k=1;k<=4;k++){
 const next=new Map();
 for(const U of L){const set=new Set(U);
 for(let z=1;z<256;z++){
  if(Pbad.has(z)||set.has(z))continue;
  const V=U.map(x=>x^z);
  if(Math.min(...V)!==z||V.some(x=>Pbad.has(x)))continue;
  const W=[...U,...V].sort((a,b)=>a-b);next.set(W.join(),W);
 }}
 counts.push(next.size);L=[...next.values()];
}
if(counts.join()!=="1,105,558,35,0")throw Error("bad subspace census");
const R=[7,8,35,67,128];
if(proj.some(x=>R.every(r=>!parity(BigInt(x&r)))))throw Error("missed a discrepancy");
~~~
