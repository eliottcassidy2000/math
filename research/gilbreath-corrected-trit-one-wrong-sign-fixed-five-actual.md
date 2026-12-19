# Corrected trit and one wrong sign: two selected left reads or five fixed, exactly

At width seven with half-gaps in 1–7, at most two above 4, trust top parity and the [corrected span trit](./gilbreath-cap14-one-corrected-span-trit-mixed-faults.md), and allow one arbitrary wrong sign among 21 reported comparisons (ties included). Determine the first positive left depth exceeding one. Fresh second bits are truthful. Then:

- **Two transcript-selected second bits suffice using only the left boundary**, including depth zero. Exactly 760 of the 761 wheel transcripts with mixed labels need just one left read, and the remaining transcript is Euler's three-label example. Its [three prime realizations](./gilbreath-width-seven-wrong-sign-three-real-prime-labels.md) make the two-read cost sharp on actual primes.
- **A fixed bank needs exactly five** among all 28 second-bit cells, also sharply on actual primes. One bank is (depth, zero-based column) = (0,0),(0,1),(0,3),(3,3),(4,1), or indices 0,1,3,21,23 in row-major order. Twelve actual prime pairs certify that every four-cell bank misses one unlike-label pair.

This complements [Shannon's no-span test](./gilbreath-width-seven-one-wrong-sign-sharp-boundary-bit.md), which needs a third-bit option, and [Hadamard's mod-7 test](./gilbreath-width-seven-one-wrong-sign-sharp-boundary-bank.md), which uses a larger trusted span alphabet to reach one selected or four fixed. The comparison here is for the corrected trit, not a claim about every three-symbol encoding.

## Replay

Enumerate all 10,146 wheel-admissible words. Put each into its exact direction report and all 42 single-symbol changes, keyed by parity and the corrected trit. For each report, form the difference mask of every unlike-label pair. A menu separates the report exactly when it hits every such mask. The fixed bank must hit the union of these requirements; to establish its lower bound, the twelve witnessed pairs below suffice. Each is verified by exact trial division including all interior composites, and the script independently checks the common noisy report and first-hit mismatch. This is a short unconditional certificate, not reliance on the bound of the prime search that located it.

```js
function audit(){
const cand=new Map();
function go(w,c,off){
 if(w.length===7){cand.set(w.join(),null);return}
 for(let i=1;i<=7;i++){if(c+(i>4)>2)continue;const o=[...off,off.at(-1)+2*i];if([3,5,7].some(p=>o.length>=p&&new Set(o.map(x=>x%p)).size===p))continue;go([...w,i],c+(i>4),o);}
}
go([],0,[0]);
const bank=new Map();let mx=0,ex=null;
for(const [str,p] of cand){const w=str.split(",").map(Number), S=w.reduce((a,x)=>a+(x>>1),0), t=S===2?1:((5-S)%3+3)%3, key=w.map(x=>x&1).join("")+t+":";
let a=w,dir="",L=[],bits=[];while(a.length){L.push(a[0]);bits.push(...a.map(x=>x>>1&1));const d=a.slice(1).map((x,i)=>x-a[i]);dir+=d.map(x=>1+Math.sign(x)).join("");a=d.map(Math.abs);}
const hot=L.findIndex((x,i)=>i>0&&x>1);
const ds=[dir];for(let i=0;i<dir.length;i++)for(const c of "012")if(dir[i]!==c)ds.push(dir.slice(0,i)+c+dir.slice(i+1));
for(const d of ds){const k=key+d;if(!bank.has(k))bank.set(k,[]);let ar=bank.get(k);ar.push({w,p,hot,dir,bits});const z=new Set(ar.map(e=>e.hot)).size;if(z>mx){mx=z;ex=[k,ar];}}
}

const L=[0,7,13,18,22,25,27], pairs=new Map();let one=0,two=0,easy=0;
for(const [k,ar] of bank){
 let P=[];
 for(let i=0;i<ar.length;i++)for(let j=i+1;j<ar.length;j++)if(ar[i].hot!==ar[j].hot){
  let M=0;for(let s=0;s<28;s++)if(ar[i].bits[s]!==ar[j].bits[s])M|=1<<s;
  P.push(M);if(!pairs.has(k))pairs.set(k,[]);pairs.get(k).push(M);
 }
 if(!P.length)continue;
 if(L.some(i=>P.every(M=>M&(1<<i))))one++;
 else if(L.some(i=>L.some(j=>i<j&&P.every(M=>M&((1<<i)|(1<<j))))))two++;
 else throw [k,ar];
 if(P.every(M=>M&((1<<0)|(1<<1)|(1<<3)|(1<<21)|(1<<23))))easy++;
}
if(cand.size!==10146||one!==760||two!==1||easy!==761)throw [cand.size,one,two,easy];
const records=[[32327,14014499,[7,6,3,2,3,1,3],[1,6,3,2,3,1,3],"10101111:200202201211020201001",1],[83,20725451,[3,4,2,1,2,1,2],[3,6,4,3,2,1,2],"10010102:200002201111011201102",142],[6591643,55669963,[2,1,2,3,4,5,1],[2,1,2,3,4,5,7],"01010111:022220111121112112122",220336192],[43,22252147,[2,3,3,1,3,2,1],[2,3,3,7,3,2,1],"01111010:212200021012020201102",4015624],[11396173,25687217,[3,6,3,5,3,4,3],[3,4,3,5,3,4,5],"10111010:202022101012020111111",450],[44617,11852251,[2,1,5,4,3,2,3],[6,5,3,4,3,2,3],"01101010:000002201111011201102",214458628],[1979,45273443,[4,3,2,1,2,4,3],[4,3,2,1,2,6,7],"01010010:000220111201121120210",194185248],[2710921,10873117,[3,2,1,2,3,7,3],[3,2,1,2,3,1,3],"10101110:002200111211120121201",112269344],[1069547,4943063,[3,4,5,1,2,3,4],[3,4,5,3,4,5,4],"10110102:220222120112101020111",30720568],[69463,15906949,[2,3,4,5,1,2,1],[2,3,4,5,3,4,3],"01011011:222022112011210202111",32081008],[11801,6555377,[3,3,4,3,2,1,3],[3,3,4,3,2,3,7],"11010111:120022211120112012021",220336160],[1825661,11697431,[3,3,3,4,3,3,6],[3,3,3,6,3,3,4],"11101101:112012121022020112122",2053704]];
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
function certify(p,w){if(!prime(p))throw p;for(const g of w){for(let j=1;j<2*g;j++)if(prime(p+j))throw [p,j];p+=2*g;if(!prime(p))throw p;}}
for(const [p,q,u,v,k,M] of records){
 certify(p,u);certify(q,v);const ar=bank.get(k);
 const A=ar.find(e=>e.w.join()===u.join()),B=ar.find(e=>e.w.join()===v.join());
 if(!A||!B||A.hot===B.hot||A.bits.reduce((s,x,j)=>s+((x!==B.bits[j])<<j),0)!==M)throw [p,q];
}
for(let i=0;i<28;i++)for(let j=i+1;j<28;j++)for(let k=j+1;k<28;k++)for(let l=k+1;l<28;l++){
 const F=(1<<i)|(1<<j)|(1<<k)|(1<<l);
 if(records.every(r=>r[5]&F))throw [i,j,k,l];
}
}audit();
```

The [Golay forced-interface test](./rule90-golay-overlap-parity-sharp-fixed-adaptive-phase-banks.md) distinguishes what a report can select from a globally fixed bank. The [pin-and-noisy-span result](./gilbreath-pinned-noisy-span-exact-residue-budget.md) has the fault in a different register: the direction log there stays exact. The [palindrome pruning certificates](./chord-palindrome-fixed-scale-linear-component-screen.md) likewise preserve named conflict edges, but use ordered-interval geometry instead of a binary hitting set. None of these translated audits proves the prime-2 wall.
