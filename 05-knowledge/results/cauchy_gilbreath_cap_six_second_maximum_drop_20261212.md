# Cap-six Gilbreath has a second strict drop, sharp at depth 28 for admissible words

For consecutive primes above 17 with ordinary gaps at most 12, every half-gap cell at depth 28 or later has value at most 3. The proof is local to its cone. Value 5 already disappears at depth 3, sharp on actual primes. For value 4 the last possible depth is 32 through wheel 11, 28 through wheel 13, and 27 through wheel 17 or all prime moduli. The last depth is sharp among admissible words, not claimed attained by actual primes. There is no binary-entry result here.

## First drop: eliminate 5 at depth 3

Translate the initial half-gap alphabet \([1,6]\) by \(-1\). The maximum-cone rule shows that an apex 5 needs all contributing half-gaps in \(\{1,6\}\). Both steps have ordinary increment 2 modulo 5, so four such gaps cover every residue. This proves the depth-3 bound and gives the first drop in [Kaczynski's wheel framework](./kaczynski_gilbreath_modular_wheel_maximum_drop_20261212.md). The consecutive primes \(197,199,211,223\) give the half-gap word \((1,6,6)\), with second difference equal to 5.

## Second drop: eliminate 4 at depth 28

The third row is bounded by 4. If a later cell is 4, each contributing third-row cell is 0 or 4, and their binary mask has odd Lucas read. Thus build a directed graph on the start residue and the last three gaps, keeping only transitions whose next four-gap window has third difference 0 or 4. The emitted bit is that third difference divided by 4. This is the [cap-five admissibility method](./cauchy_gilbreath_cap_five_all_prime_admissibility_20261212.md) at one extra memory layer. It complements [Erdős's binary cap-five check](./gilbreath_sparse_gap_ten_binary_cutoffs_erdos_20261212.md), rather than replacing it.

Modulo \(1155=3\cdot5\cdot7\cdot11\), the graph has 5,537 states and 3,552 edges, no directed cycles, and longest path 32. Every late maximum cone is therefore accounted for by the finite scan. At each walk prefix, test the appropriate Pascal probe exactly and prune if the offset set exhausts a required modulus. At most 36 sites ever occur on these paths, so testing the further primes through 31 suffices for full admissibility. The replay finds ten residue-tagged depth-27 witnesses even after all such tests and checks a literal integer apex. No depth-28 or greater witness survives 13 and 17. Once row 28 is bounded by 3, all greater rows inherit that bound.

On wheel 105 alone there is no uniform depth bound for the second drop. The periodic 30-gap word in the replay advances the ordinary start by 210 and has cyclic third row in \(\{0,4\}\), with four marks and period not dividing 2. In the cyclic length-30 Pascal module, eventual annihilation by \(I+S\) would imply the vector is fixed by a power-of-two shift, hence by shift 2. The 4 therefore persists somewhere at every depth from 3 onward. As in the cap-five case, the addition of 11 is essential to make a uniform cutoff from this successive wheel.

## Exact replay

```js
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function build(P){
 const W=P.reduce((a,b)=>a*b),V=new Uint8Array(W),id=(x,a,b,c)=>x*216+(a-1)*36+(b-1)*6+c-1,G=new Map();for(let x=0;x<W;x++)V[x]=+P.every(p=>x%p);
 for(let x=0;x<W;x++)if(V[x])for(let a=1;a<=6;a++)if(V[(x+2*a)%W])for(let b=1;b<=6;b++)if(V[(x+2*a+2*b)%W])for(let c=1;c<=6;c++)if(V[(x+2*a+2*b+2*c)%W]){
 const e=[];for(let d=1;d<=6;d++)if(V[(x+2*(a+b+c+d))%W]){const z=D(D(D([a,b,c,d])))[0];if(z===0||z===4)e.push([id((x+2*a)%W,b,c,d),z/4,d])}G.set(id(x,a,b,c),e);
 }
 return G;
}
function sweep(G,extra){
 const covers=(w,p)=>{let x=0,k=1n;for(const g of w){x+=2*g;k|=1n<<BigInt(x%p)}return k===(1n<<BigInt(p))-1n};
 let last=-1,wit=[],seen=0;
 function walk(u,n,m,a,x){
  for(const [v,b,h] of G.get(u)){
   const w=[...a,h];if(extra.some(p=>p<=w.length+1&&covers(w,p)))continue;
   const z=m|(BigInt(b)<<BigInt(n));let f=0n;
   for(let t=n;;t=(t-1)&n){f^=(z>>BigInt(t))&1n;if(!t)break}
   seen++;if(f&&n+3>=last){if(n+3>last){last=n+3;wit=[]}wit.push({x,w})}
   if(n>40)throw Error('unexpected path length');
   walk(v,n+1,z,w,x);
  }
 }
 for(const u of G.keys())walk(u,0,0n,[(u%216/36|0)+1,(u%36/6|0)+1,u%6+1],u/216|0);
 return {last,count:wit.length,witness:wit[0],seen};
}
const G=build([3,5,7,11]);
const indeg=new Map([...G.keys()].map(u=>[u,0])),len=new Map();
let edges=0,top=0;
for(const e of G.values())for(const [v] of e){indeg.set(v,1+indeg.get(v));edges++}
const Q=[...G.keys()].filter(u=>!indeg.get(u));
for(let i=0;i<Q.length;i++)for(const [v] of G.get(Q[i])){
  len.set(v,Math.max(len.get(v)??0,1+(len.get(Q[i])??0)));top=Math.max(top,len.get(v));
  indeg.set(v,indeg.get(v)-1);if(!indeg.get(v))Q.push(v);
}
if(G.size!==5537||edges!==3552||Q.length!==G.size||top!==32)throw Error('DAG');
const bank=[[],[13],[13,17],[13,17,19,23,29,31]].map(p=>sweep(G,p));
if(String(bank.map(r=>r.last))!=='32,28,27,27'||bank[3].count!==10
   ||bank[3].seen!==26914)throw Error('sweep');
let a=bank[3].witness.w;while(a.length>1)a=D(a);if(a[0]!==4)throw Error('literal apex');
const period=[6,5,4,5,4,3,2,1,2,3,4,3,2,1,6,5,4,5,4,3,2,3,4,5,4,5,4,3,2,1];
let x=4;
for(const g of period){if([3,5,7].some(p=>!(x%p)))throw Error('step');x+=2*g}
const cyc=a=>a.map((v,i)=>Math.abs(v-a[(i+1)%a.length]));
const h=cyc(cyc(cyc(period)));
if(x!==214||h.some(v=>v!==0&&v!==4)||h.every((v,i)=>v===h[(i+2)%30]))throw Error('cycle');
const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(p=>n%p);
if(String(Array.from({length:27},(_,i)=>197+i).filter(prime))!=='197,199,211,223'
||D(D([1,6,6]))[0]!==5)throw Error('actual primes');
console.log({states:G.size,edges,top,bank});
```
