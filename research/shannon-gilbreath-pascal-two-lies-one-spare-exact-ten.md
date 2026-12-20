# One spare is not enough for two lies on the four-toggle Pascal plateau

The minimum distinct adaptive pooled XOR budget with four marked coordinates and one fixed unmarked coordinate is **10** under two silent lies. The repeatable lower bound is nine ([Hadamard](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md)); the upper bound is the named-only ten-read policy ([Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/f169b0d417814e7c6ad87f24f1dbd97f2ad9523f/abstract-concepts/gilbreath-pascal-pooled-distinct-toggle-quotient.md)). All adaptive openings, not just fixed Hamming prefixes, fail at nine reads.

Represent the reference as 01111, and xor it into the unknown five-bit tape. The 26 bad relative states are exactly those whose original tape has weight at most three. Any original bad twelve-bit tape projects into this set, every projected bad tape extends by zero. Track the bad states in exact discrepancy grades 0,1,2, reference discrepancy count r and previously used masks; attempt any unused nonzero linear mask. Both answer branches must work. Empty bad set accepts, reference discrepancy above t rejects. A surviving bad state at grade h needs at least 2t-r-h+1 further distinguishing answers, since the two remaining lie budgets can split disagreements along a common transcript; use this as an exact pruning bound. If the reference-agreement branch leaves all grades unchanged, omitting this query and following that branch is at least as good (more resources remain). The first pool is determined up to the permutation group on the four named coordinates by its named weight and its spare bit. The nine possible first masks are all exhausted, with 705,364 recursive calls and 157,610 memoized states.

```json
[[16,false,84481,21494],[1,false,226580,55984],[17,false,308063,75095],[3,false,402597,96305],[19,false,477534,112534],[7,false,540866,125678],[23,false,607095,139025],[15,false,649708,147281],[31,false,705364,157610]]
```

The result assumes a single fixed spare available throughout the policy. It is a parity certification result, not prime adjacency. A single spare suffices for one lie; two lies require at least two spares to achieve nine, if nine is achievable at all.

### Executable proof
```js
const notify=console.log;
function solvePhysical(s,t,depth){
const N=1<<(4+s),ref=15,par=new Uint8Array(N),pop=new Uint8Array(N),bad=[];for(let x=1;x<N;x++){pop[x]=pop[x>>1]+(x&1);par[x]=pop[x]&1}for(let x=1;x<N;x++)if(pop[x^ref]<=3)bad.push(x);
let qs=Array.from({length:N-1},(_,i)=>i+1), qm=qs.map(q=>1n<<BigInt(q));let W=(1n<<BigInt(bad.length))-1n,mask=qs.map(q=>bad.reduce((r,x,i)=>par[q&x]?r|1n<<BigInt(i):r,0n));let memo=new Map(),nodes=new Map(),calls=0;
function rec(A,r,d,used){
calls++;if(r>t||A.every(x=>!x))return true;if(!d)return false;let lowest=A.findIndex(x=>x);if(2*t-r-lowest+1>d)return false;
let K=r+":"+d+":"+used+":"+A.join(",");if(memo.has(K))return memo.get(K);
let C=[];for(let i=0;i<qs.length;i++)if(!(used&qm[i])){let m=mask[i],z=W^m;let a=A.map((x,j)=>(x&z)|(j?A[j-1]&m:0n)),b=A.map((x,j)=>(x&m)|(j?A[j-1]&z:0n));
let la=a.findIndex(x=>x),lb=b.findIndex(x=>x);if(la>=0&&2*t-r-la+1>d-1||r<t&&lb>=0&&2*t-r-lb>d-1)continue;
let aw=a.reduce((x,y)=>x|y,0n),bw=b.reduce((x,y)=>x|y,0n);if(a.every((x,j)=>x===A[j]))continue;let weight=x=>{let n=0;while(x){x&=x-1n;n++}return n};C.push([Math.max(weight(aw),r<t?weight(bw):0),weight(aw)+(r<t?weight(bw):0),i,a,b])}
C.sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);for(let [_,__,i,a,b] of C){let u=used|qm[i];if(rec(a,r,d-1,u)&&rec(b,r+1,d-1,u)){memo.set(K,true);nodes.set(K,qs[i]);return true}}memo.set(K,false);return false
}
let A=[W,...Array(t).fill(0n)],tested=[];
for(let a=0;a<=4;a++)for(let b=0;b<=s;b++){if(a+b===0)continue;let q=((1<<a)-1)|(((1<<b)-1)<<4),i=q-1,m=mask[i],z=W^m,L=[z,m,...Array(t-1).fill(0n)],R=[m,z,...Array(t-1).fill(0n)];let ok=rec(L,0,depth-1,qm[i])&&rec(R,1,depth-1,qm[i]);tested.push([q,ok,calls,memo.size]);notify([s,t,q,ok,calls,memo.size]);if(ok){let expand=(A,r,d,used)=>{if(r>t||A.every(x=>!x))return null;let K=r+":"+d+":"+used+":"+A.join(","),q=nodes.get(K),i=q-1,m=mask[i],z=W^m;let a=A.map((x,j)=>(x&z)|(j?A[j-1]&m:0n)),b=A.map((x,j)=>(x&m)|(j?A[j-1]&z:0n));return [q,expand(a,r,d-1,used|qm[i]),expand(b,r+1,d-1,used|qm[i])]};
return {s,t,depth,tested,tree:[q,expand(L,0,depth-1,qm[i]),expand(R,1,depth-1,qm[i])]} }}
return {s,t,depth,tested,tree:null}
}
const r=solvePhysical(1,2,9);
if(r.tree!==null||r.tested.length!==9)throw Error(JSON.stringify(r));
console.log(r.tested);
```

### Cross-corpus transfers
- [Frieze precision loss](https://github.com/eliottcassidy2000/math/blob/4d54a9c85c088ab2287437507726a333f67a1bd0/research/frieze-nonunit-pivot-exact-precision-loss.md): distinguish fixed lattice from all possible lattice identifications; here one fixed extra coordinate does not simulate unrestricted physical pools.
- [Dyadic Witt jet rank](https://github.com/eliottcassidy2000/math/blob/4d54a9c85c088ab2287437507726a333f67a1bd0/research/witt-grid-dyadic-jet-rank-all-depths.md): full read rank and straightening cost are separate; similarly Griesmer distance and no-reread acquisition cost.
- [Monster/Golay paired glue](https://github.com/eliottcassidy2000/math/blob/4d54a9c85c088ab2287437507726a333f67a1bd0/05-knowledge/results/monster_24_pairing_20261125/paired-glue-and-golay-check.py): inspect the labelled code, not just its weight enumerator; the grade sets retain named discrepancies.
