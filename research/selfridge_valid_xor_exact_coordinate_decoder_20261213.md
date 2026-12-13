# Exactly 24 fixed coordinates decode the valid Selfridge parity words

Use the [conditional XOR decoder](https://github.com/eliottcassidy2000/abstract-structures/commit/88ac100bc7212434b8ce4920248e510f6b4dab97) and [minimum autonomous clock](https://github.com/eliottcassidy2000/math/commit/0d7d7718078b0f9dd50a3f50e0ef64c700236609). On the restricted family of 144 valid, named seven-prime covers, call a coordinate read the parity of the divisor marks at one fixed address. The minimum size of a nonadaptive set of **raw coordinate** reads that recovers the address is **24**. Its minimizing sets are precisely those that read two of every triple {i,i+12,i+24}; all 3^12=531,441 choices work.

The exhaustive arithmetic check is small: enumerate the seven congruence-class choices, retain the OR-complete ones, and list their 9,714 distinct XOR differences. Their supports of size two are exactly the 36 pairs inside the twelve indicated triples. Therefore any decoding set must hit all those pairs, reading at least two in each triple. Moreover *every difference* contains some pair inside a triple. Thus any two-per-triple set hits every nonzero difference, proving both sufficiency and the classification. This is a finite exact result for coordinate probes, not a lower bound on arbitrary Boolean or linear encoders.

Independently, the 144 parity words still decode after any fixed number of Rule 90 rounds. The replay checks injectivity after two rounds. On the 36-cell ring the kernel chain stabilizes at the second power: only the root x=1 gives a zero eigenvalue, it has primary thickness four, and f=(x+1)^2/x has valuation two there. All other components are invertible. Hence no additional fixed-round collisions can occur. This does not classify shadows of *noncovering* arithmetic inputs or loss across unknown times.

```js
const M=[2,4,3,12,18,36,9], F=(1n<<36n)-1n;
const R=M.map(m=>Array.from({length:m},(_,r)=>{let z=0n;for(let i=r;i<36;i+=m)z|=1n<<BigInt(i);return z;}));
const W=[];
function gen(i,or,xor,labels){if(i<R.length){for(let j=0;j<R[i].length;j++)gen(i+1,or|R[i][j],xor^R[i][j],[...labels,j]);return;}if(or===F)W.push([xor,labels]);}
gen(0,0n,0n,[]);
const step=x=>((x<<1n)&F)^(x>>35n)^(x>>1n)^((x&1n)<<35n);
const pop=x=>{let c=0;while(x){x&=x-1n;c++}return c;};
const stats=W.map(([x])=>x);
const D=[...new Set(stats.flatMap((x,i)=>stats.slice(i+1).map(y=>x^y)))];
const dis=(S,mask)=>new Set(S.map(x=>x&mask)).size;
let S=stats;let result=[];
for(let i=0;i<5;i++){
 const groups={};for(const x of S)groups[x]=(groups[x]??0)+1; const counts={};
 for(const n of Object.values(groups))counts[n]=(counts[n]??0)+1;
 result.push(counts);S=S.map(step)
}
const P={};for(const dd of D){const d=pop(dd);P[d]=(P[d]??0)+1;}


const req=new Set();
for(let i=0;i<12;i++)for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)
 req.add((1n<<BigInt(i+12*a))|(1n<<BigInt(i+12*b)));
const rails=Array.from({length:12},(_,i)=>4097n<<BigInt(i)|(1n<<BigInt(i+24)));
let seen=0;
for(const d of D){
 if(pop(d)===2){if(!req.has(d))throw Error('nonrail pair');seen++}
 if(!rails.some(r=>pop(r&d)>=2))throw Error('transversal supports a collision');
}
if(seen!==36||W.length!==144||result.some(r=>r[1]!==144))throw Error('census');
console.log({optimalWidth:24,optimalMasks:3**12,seen,result});

```
