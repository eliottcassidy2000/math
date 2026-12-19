# Contiguous omission blocks: exact parity periods and two-edit mergers

[Hilbert's single-omission merger](https://github.com/eliottcassidy2000/math/blob/79da3bd8a09cce741c98ee896f6488799837a5c7/research/gilbreath-thirteen-single-omission-edges-merge-exactly.md) is controlled by same-residue runs. For two *blocks of k successive omissions* the exact controlling mark is instead a period-k segment in the original mod-4 tape.

Let the two omission blocks start at indices s<t, neither deleting the prime 3, and compare at a common endpoint past both blocks. The two shortened right edges have the same parity iff
```
p_j ≡ p_(j+k) mod 4   for all s≤j<t.
```
In particular a whole interval of block starts is one parity class exactly when the extended residue segment of length (t−s)+k has period k. For k=2 this includes an alternating mod-4 run, not just a constant run. Different classes never merge after any common future continuation; identical parity is only a necessary condition for an integer merger.

Proof: the right-edge parity update is invertible together with its first bit, so the entire edge is an invertible summary of the half-gap parities on that shortened tape. Those parities reconstruct every retained residue mod 4 from the common initial prime. In the two retained residue words, entries before output index s and from output index t onward agree automatically; between them the words have entries p_(j+k) and p_j. This proves necessity and sufficiency also when the omission blocks overlap. A common later append preserves equality and non-equality by the same invertibility.

## Two 14-history integer mergers on actual prime prefixes

Sieve consecutive odd primes starting at 3, and inspect maximal alternating runs starting at p≤20,000 (excluding the at-most-three-term initial run at 3). The maximum length is 15, attained at 521–613 and 4,201–4,289. Make fourteen tapes from each run by omitting each possible pair of adjacent primes within it. Keep the actual prime prefix before the run and the actual continuation after it. Each collection has one common parity word at its first common endpoint. Exact integer replays give:

| Alternating run | First common endpoint | Distinct integer edges there | First full integer merger | Genuine appends after first common endpoint |
|---|---:|---:|---:|---:|
| 521–613 | 617 | 10 | 661 | 8 |
| 4201–4289 | 4297 | 5 | 4409 | 10 |

All replayed apices are cold. Relative to the unedited prime tape, each of these histories has two actual omissions. The claim is not that all pairs of omissions are harmless, and it does not identify edited and genuine edges.

```js

const N=20000,M=40000,c=new Uint8Array(M+1),p=[];for(let j=3;j<=M;j+=2)if(!c[j]){p.push(j);for(let x=j*j;x<=M;x+=2*j)c[x]=1;}
function push(A,h){const B=new Uint16Array(A.length+1);for(let j=0;j<A.length;j++){B[j]=h;h=Math.abs(h-A[j]);}B[A.length]=h;return B;}
let b=new Uint16Array(0),max=0,records=[],first=null;
for(let i=0;p[i]<=N;i++){
 if(i>0&&p[i]%4!==p[i+1]%4&&(p[i-1]%4===p[i]%4)){
   let j=i+2;while(p[j]%4!==p[j-1]%4)j++;
   const len=j-i;if(len>=max&&len>=4){
    if(len>max){max=len;records=[];}
    records.push([i,j,p[i],p[j-1]]);
   }
 }
 if(i+1<p.length)b=push(b,(p[i+1]-p[i])/2);
}
const results=[];
for(const [i,j] of records){
 let A=new Uint16Array(0);for(let t=0;t<i-1;t++){A=push(A,(p[t+1]-p[t])/2);if(A.at(-1)>1)throw Error('actual prefix');}
 let ts=[];for(let s=i;s+1<j;s++){let B=A,last=i-1,hot=false;for(let t=i;t<=j;t++)if(t!==s&&t!==s+1){B=push(B,(p[t]-p[last])/2);if(B.at(-1)>1)hot=true;last=t;}ts.push({B,hot});}
 const num=()=>new Set(ts.map(({B})=>B.join(','))).size,par=()=>new Set(ts.map(({B})=>Array.from(B,x=>x%2).join(''))).size;
 let orig=num(), parity=par(),m=j;
 while(m<j+350&&num()>1){for(const o of ts){o.B=push(o.B,(p[m+1]-p[m])/2);if(o.B.at(-1)>1)o.hot=true;}m++;}
 results.push({i,j,block:p.slice(i,j),at:p[j],orig,parity,final:num(),end:p[m],delay:m-j,hot:ts.filter(x=>x.hot).length});
}if(max!==15||records.length!==2||JSON.stringify(results.map(x=>[x.at,x.orig,x.parity,x.final,x.end,x.delay,x.hot]))!=='[[617,10,1,1,661,8,0],[4297,5,1,1,4409,10,0]]')throw Error('replay');
console.log(results);
```

[Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) requires matching shifted addresses on the two edited tapes, not merely their endpoints. [Local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) is invertibility of the whole binary edge, despite loss in the underlying integer folds. [Shared probes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) separates a common parity class from a single integer edge, whose merger is checked independently. This is an exact parity theorem and a finite integer experiment, not a consecutive-prime wall proof.
