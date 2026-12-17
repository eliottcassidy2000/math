# Eight intercepts certify both legality and every sharp quartic wait

The quartic alias wheel has two distinct certificate tasks. The [legality bank](https://github.com/eliottcassidy2000/math/blob/510cb7620451e03079841268b8b9dd3ee1a4552c/research/gilbreath-quartic-eight-core-optimal-intercept-bank.md) must exhibit an intercept defeating each minimal illegal marking. The [waiting-time census](https://github.com/eliottcassidy2000/math/blob/452fb5d48fcaed01bce634019652b8c089512b5f/research/gilbreath-quartic-alias-sharp-checkpoint-waiting-times.md) must exhibit an intercept attaining the maximum cyclic gap for each of the 81 maximal legal settings. A bank for legality need not work for the second task.

**Exactly eight actual intercepts suffice for both**, and the smallest possible largest representative is 349. One optimum is
```
86, 88, 92, 94, 341, 343, 347, 349.
```
The smallest-largest legality-only bank has largest representative 154. There are exactly 1,912,622,616,576 minimum joint banks with distinct actual intercepts in [0,15014].

## Counting proof

Use the same original and new offsets and moduli as in the cited notes. The eight owner-conflict witness classes are disjoint, so a joint bank of size eight must take exactly one actual intercept from each. Taking one per class also catches all four pair conflicts. In the legality task alone phases are identified mod 2145, so each class has 15 elements. For timing they cannot be identified: each has 105 actual intercepts in [0,15014].

For each actual intercept, associate an 81-bit mask indicating the settings whose sharp global wait is attained there. Enumerate possible checkpoint addresses by retrieving all roots j with f(j) congruent to each eligible shift minus the intercept. Sort those addresses; the largest consecutive gap, including the wrap, is the quantity to compare. The numerical targets are the proved census in the source; the replay separately verifies none is exceeded and that the chosen bank meets each one.

Within each owner class bucket addresses by identical timing mask, keeping the multiplicity of each bucket and its smallest representative. There are at most four buckets per class. Take a bucket from every class, requiring the union to cover all 81 bits. Exactly two bucket tuples pass. Their multiplicity products are 28^5·42^3 and 28^4·14·42^3; their sum gives the stated total. Taking the smallest representative in each bucket minimizes the largest address in its tuple, giving 349 after comparing the two tuples. This is a certificate for the wheel's sharpness witnesses, not an upper bound for arbitrary prime runs.

## Replay

```js
const TARGETS=[1155,12012,7007,12012,15015,15015,15015,15015,10010,12012,10010,12012,15015,15015,15015,15015,12012,12012,15015,15015,12012,12012,15015,15015,7007,12012,15015,15015,10010,12012,15015,15015,12012,15015,12012,15015,15015,15015,15015,15015,15015,15015,15015,15015,15015,15015,15015,15015,15015,15015,15015,15015,15015,15015,10010,12012,10010,12012,15015,15015,15015,15015,12012,12012,15015,15015,10010,12012,15015,15015,12012,15015,15015,15015,15015,15015,15015,15015,15015,15015,15015];
const timing=()=>{
const P=[3,5,7,11,13],W=15015,D=[0,2,6,8,30,32,36,38],N=D.map((a,i)=>a+(i<4?60:-60));
const mod=(x,p)=>(x%p+p)%p, f=j=> ((j*j)%W)**2+3*j;
const vals=Array.from({length:W},(_,j)=> (f(j)%W));
const ok=new Int32Array(W).fill(-1);
let good=0;
for(let s=0;s<W;s++)if(D.every(d=>P.some(p=>(s+d)%p===0))){
 let a=0,b=0; for(let i=0;i<8;i++) { if(P.slice(0,4).some(p=>(s+D[i])%p===0))a|=1<<i;if(P.some(p=>(s+N[i])%p===0))b|=1<<i; } ok[s]=a|(b<<8);good++;
}
const masks=Array.from({length:256},(_,i)=>i).filter(e=>!(e&(e>>4)&15));

const res=TARGETS;
const roots=Array.from({length:W},()=>[]);for(let j=0;j<W;j++) roots[vals[j]].push(j);
const goodS=Array.from({length:W},(_,s)=>s).filter(s=>ok[s]>=0);
const cert=[];
for(let b=0;b<W;b++){
 const hits=[];for(const s of goodS)for(const j of roots[mod(s-b,W)])hits.push([j,ok[s]]);
 hits.sort((a,b)=>a[0]-b[0]);let cover=0n;
 for(let z=0;z<81;z++){
   const e=masks[z],r=(255^e)|(e<<8);let start=-1,last=-1,mx=0;
   for(const [j,pp] of hits){if((pp&r)!==r)continue;if(start<0)start=j;else mx=Math.max(mx,j-last);last=j;}
   if(start<0)throw Error('miss');
   mx=Math.max(mx,start+W-last);
   if(mx>res[z])throw Error('above');
   if(mx===res[z])cover|=1n<<BigInt(z);
 }
 if(cover)cert.push([b,cover.toString(16)]);
}
return cert;
};
const joint=cert=>{
const U=(1n<<81n)-1n,F=Array.from({length:8},()=>new Map()), map=new Map(cert);
for(let b=0;b<15015;b++)for(const [i,d] of [0,2,6,8].entries()){
 const x=b+d;if(x%15!==4)continue;const u=x%13,v=x%11,L=u===3||([3,10].includes(v)&&[0,12].includes(u)),R=u===11||([0,7].includes(v)&&[2,12].includes(u));
 const j=L?i:R?i+4:-1;if(j<0)continue;
 const k=map.get(b)??"0";const f=F[j];if(!f.has(k))f.set(k,[]);f.get(k).push(b);
}
let count=0n, types=0, bottleneck=15015,best;
function walk(i,m,n,bs){
 if(i===8){if(m===U){count+=n;types++;const u=Math.max(...bs);if(u<bottleneck){bottleneck=u;best=bs.slice();}}return;}
 for(const [k,b] of F[i])walk(i+1,m|BigInt("0x"+k),n*BigInt(b.length),[...bs,b[0]]);
}
walk(0,0n,1n,[]);
return {count:String(count),types,bottleneck,best,sizes:F.map(a=>[...a].map(([m,b])=>[m,b.length]))};

};
const out=joint(timing());
if(out.count!=="1912622616576" || out.types!==2 || out.bottleneck!==349 ||
   out.best.slice().sort((a,b)=>a-b).join()!=="86,88,92,94,341,343,347,349" ||
   out.sizes.some(g=>g.reduce((t,x)=>t+x[1],0)!==105))throw Error("joint certificate");
```
