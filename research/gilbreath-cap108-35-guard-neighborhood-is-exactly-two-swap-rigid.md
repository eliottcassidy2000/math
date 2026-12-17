# The canonical cap-108 near-cover cannot be repaired in one or two swaps

Take the [cap-108 ten-site word and its 36-guard certificate](https://github.com/eliottcassidy2000/math/blob/684f453dead4abca07652ecd56b341ad94d1bf19/research/gilbreath-cap108-guard-budget-weighted-overlap-32-36.md). Drop the final singleton at 277 to get the canonical 35-guard bank, missing only slot 181. Removing at most two of those 35 guards, then adding at most as many new guards at arbitrary available primes, cannot complete the cover. This excludes **all 630 one- and two-guard neighborhoods** of that base (35+595), not arbitrary banks of size 35. The global bracket therefore remains 32–36.

The certificate first freezes the retained guards and forms the exact uncovered set. For a one-guard repair, one hole must contain the entire set. For two, fix its least slot, choose a legal hole containing it, and complete the rest with one hole at a distinct unused prime. Allow even the original removed residues as candidates. It suffices to enumerate primes at most 271: every larger prime gives only a singleton, already allowed without limitation. This is the same allocation distinction as the [two-hit matching reduction](https://github.com/eliottcassidy2000/math/blob/8132485654735bdc07cf71283e31a8408292ca11/research/gilbreath-two-hit-primes-matching-reduction-and-residue-cycle.md), but here the leftover set after removing marked guards is recomputed **before** trying to reuse labels. A count of how many sites each original guard hit is not enough.

There are 22 neighborhoods with three uncovered sites, three with four, and 235 with five; at the other end one neighborhood frees twenty. In none can a small prime cover the residual up to a single site, so allowing an arbitrary fresh singleton cannot rescue a two-swap repair.

## Exact replay
```js
const V=[0,12,24,60,102,151,205,259,265,271], B=[[11,10],[13,1],[17,2],[19,6],[23,15],[29,13],[31,21],[37,7],[41,9],[43,29],[47,43],[53,30],[59,53],[61,43],[67,16],[71,55],[73,51],[79,75],[83,14],[89,71],[97,69],[101,94],[103,56],[107,49],[109,2],[113,34],[131,4],[137,37],[139,117],[151,96],[157,45],[179,31],[191,46],[197,67],[211,39]];
const U=Array.from({length:272},(_,i)=>i).filter(x=>!V.includes(x)&&x%3!==2&&x%5!==3&&x%7!==1);
const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>=2;};
const masks=[];
for(let p=11;p<=271;p++)if(prime(p))for(let h=0;h<p;h++)if(!V.some(x=>x%p===h)){
 const m=U.reduce((m,x,i)=>x%p===h?m|(1n<<BigInt(i)):m,0n);
 if(m)masks.push([p,h,m]);
}
const F=(1n<<BigInt(U.length))-1n, base=B.map(([p,h])=>masks.find(([q,r])=>p===q&&h===r));
function pop(a){let n=0;for(;a;a&=a-1n)n++;return n;}
let cases=0;const counts={};
for(let i=0;i<B.length;i++)for(let j=i;j<B.length;j++){
 const used=new Set();let union=0n;
 for(let k=0;k<B.length;k++)if(k!==i&&k!==j){used.add(B[k][0]);union|=base[k][2];}
 const need=F^union, n=pop(need), k=i===j?1:2;
 const opts=masks.filter(([p])=>!used.has(p)).map(([p,h,m])=>[p,h,m&need]).filter(t=>t[2]);
 if(n<=k||opts.some(a=>pop(need&~a[2])<=k-1))throw Error("small bank or singleton repair");
 if(k===2){
  const bit=need&-need;
  for(const a of opts)if(a[2]&bit)
   if(opts.some(c=>c[0]!==a[0]&&(a[2]|c[2])===need))throw Error("two-prime repair");
 }
 cases++;counts[n]=(counts[n]||0)+1;
}
if(cases!==630||counts[3]!==22||counts[4]!==3||counts[5]!==235||counts[20]!==1)throw Error("census");
```
