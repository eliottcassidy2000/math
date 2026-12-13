# A global cutoff at the first distinguished two-seven prime

**Claim.** For prime p≤9,777,541, a tournament of height 7p admits an order-seven automorphism moving at least two seven-orbits if and only if
[
p\in\{2{,}158{,}693,\ 2{,}163{,}467,\ 3{,}513{,}421,\ 3{,}520{,}009,\ 3{,}550{,}843,\ 9{,}777{,}541\}.
]
In the first five cases, the moving strong component is a bare 14-vertex pair. In the sixth it is a 15-vertex pair plus one distinguishing fixed vertex. Outside the strong component there is only transitive padding. The last p itself is realized by the apex word **1000001110100111101110110**. This extends [the all-order cutoff of 4,375,255](https://github.com/eliottcassidy2000/math/commit/4a952c0e8805c69be9e06fd88e2e01cf83e78b82) and [the marked 15-vertex census](https://github.com/eliottcassidy2000/math/commit/f839694d32f3eaca0422ec0fc06a8f0cdc2aecef) to larger hosts, not just that census.

## Proof

Let L=7·9,777,541=68,442,787. The [mixed-pair lower bound and two-visit argument](https://github.com/eliottcassidy2000/math/commit/6ecc78a12d3c6b3992129bdf2de152f48267c12e) exclude a third moved orbit, and exclude a nontrivial strong quotient in the case that every fixed vertex sees the two blocks alike: the latter bound is 75,173,392>L. Thus without a distinguishing vertex we are reduced to the five already archived bare-pair prime cofactors. Their p endpoints are [verified here](https://github.com/eliottcassidy2000/math/commit/d72bbf49b2292bc2b9bd80a458663aed708840de).

Otherwise choose a distinguishing vertex v. The induced board W on the two blocks and v is strong. By the truncated exact replay, the 15-vertex possibilities H(W)≤L split into just two ranges:

* At H(W)≤24,855,901 there are 32 normalized marked cases, all with composite cofactor. Test a further fixed vertex w not uniform toward W. Since w is fixed by the rotation, its signs toward the first block, second block and v are constant on each of those three pieces. Exactly six of the eight sign triples are mixed. The 192 induced boards give minimum **69,345,269>L**. Therefore such a w cannot exist. If all remaining vertices see W uniformly, W is a module. A strong quotient component containing that module and another vertex would give at least 17H(W) by the previous repeated-root argument (there are now 14 gaps at which to split a path of W). This is over budget; the other strong components can only be singletons if 7p is to be prime after division by 7. Hence in this range the composite cofactor cannot be rescued.
* Every other possibility below or at L has H(W)≥68,215,875. The [positive induced-extension gap of Session 214](https://github.com/eliottcassidy2000/math/blob/a89fb92bd5dc05b2d1bd8d96ae47a1144d1ee938/05-knowledge/results/session214_chan_pak_combined_proof_20261107/README.md#1-a-constructive-shuffle-closes-the-general-extension-bound), as also used by [Fermat](https://github.com/eliottcassidy2000/math/commit/4a952c0e8805c69be9e06fd88e2e01cf83e78b82), gives H≥(3H(W)+1)/2>L for any proper enlargement of W in its strong component. Thus it is enough to test W itself. The first prime cofactor is 9,777,541 and is in the census. In the normalized indexing a=b=0, seam mask 1, mode 1 gives it.

For the p endpoint, orient a transitive spine by its left-to-right order and let a bit be 1 if the new apex beats that site. When a 0 is appended, the last site before the apex may be that 0; its additional internal choices contribute the integer represented by the old prefix. Appending 1 contributes one for an adjacent 01 transition instead. The two endpoint cases contribute [first bit is 1] and [last bit is 0]. The resulting code evaluates the explicit 25-bit word to 9,777,541, without a large subset count. Leading zeros are unnecessary transitive padding. Neither the six-pair classification in this window nor the new pair establishes the general Chan–Pak conjecture.

## Exact replay

The endpoint array uses floating point only as storage for exact integers (even 16! is below 2^53). The two choices a=0,3 normalize the first active orbit by simultaneous scaling; the six ext values are the mixed fixed-vertex contacts.
```js
const H=(a,b,s,mode,ext)=>{const N=ext===undefined?(mode?15:14):16,S=1<<N,ad=new Uint16Array(N),d=new Float64Array(N*S);for(let i=0;i<7;i++){for(const x of a)ad[i]|=1<<((i+x)%7);for(const x of b)ad[i+7]|=1<<(7+(i+x)%7);for(let x=0;x<7;x++)if(s>>x&1)ad[i]|=1<<(7+(i+x)%7);else ad[7+(i+x)%7]|=1<<i;if(mode===1){ad[i]|=1<<14;ad[14]|=1<<(i+7)}if(mode===2){ad[i+7]|=1<<14;ad[14]|=1<<i}}if(ext!==undefined)for(let j=0;j<15;j++){
 const k=j<7?0:j<14?1:2;
 if(ext>>k&1)ad[j]|=1<<15;else ad[15]|=1<<j;
}for(let j=0;j<N;j++)d[(1<<j)*N+j]=1;for(let m=1;m<S;m++){let z=m;while(z){let e=z&-z;z^=e;let j=31-Math.clz32(e),v=d[m*N+j];if(!v)continue;let k=ad[j]&~m;while(k){let x=k&-k;k^=x;d[(m|x)*N+31-Math.clz32(x)]+=v}}}return d.slice(-N).reduce((x,y)=>x+y,0)};
const A=Array.from({length:8},(_,i)=>[1,2,3].map((x,k)=>i>>k&1?x:7-x));


function apex(w){let h=w[0]==="1"?1:0,B=Number(w[0]);
 for(let i=1;i<w.length;i++){if(w[i]==="0")h+=B;else if(w[i-1]==="0")h++;B=2*B+Number(w[i]);}
 return h+Number(w.at(-1)==="0");
}
const prime=n=>{if(!Number.isInteger(n)||n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const canon=s=>Array.from({length:7},(_,j)=>((s<<j)|(s>>(7-j)))&127).every(x=>x>=s);
const L=68442787, cases=[], bare=new Set(), marked=new Set();
let next=Infinity, all=0;
for(const a of [0,3])for(let b=0;b<8;b++)for(let s=1;s<127;s++)if(canon(s)){
  all++;const u=H(A[a],A[b],s,0);
  if(prime(u/7))bare.add(u/7);
  for(const m of [1,2]){
    const l=H(A[a],A[b],s,m);
    if(l<=L&&prime(l/7))marked.add(l/7);
    if(l<=24855901)cases.push([a,b,s,m]);
    else next=Math.min(next,l);
  }
}
let floor=Infinity;
for(const [a,b,s,m] of cases)for(let ext=1;ext<7;ext++)floor=Math.min(floor,H(A[a],A[b],s,m,ext));
if(all!==288||cases.length!==32||next!==68215875||floor!==69345269||
 [...bare].sort((a,b)=>a-b).join()!=="2158693,2163467,3513421,3520009,3550843"||[...marked].join()!=="9777541"||apex("1000001110100111101110110")!==9777541)throw Error('certificate');
console.log({cases:cases.length,next,floor,prime:[...marked],apex:apex("1000001110100111101110110")});
```
