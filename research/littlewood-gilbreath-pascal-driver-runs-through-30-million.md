# One Pascal transform locates every terminal odd row in the prime prefixes

[Shannon's deepest-odd rule](https://github.com/eliottcassidy2000/math/blob/b1cd4746cbf1b603ed0474e0b432142026a20360/research/shannon-gilbreath-cap-two-three-last-odd-append-test.md#arbitrary-cap-exact-separation-of-row-uniformity-and-column-debt) locates an exact integer row worth checking. All prefixes share the same left parity diagonal, so one transform locates the row in every prefix simultaneously.

Let a_j be the first entry of the j-th iterated half-gap difference row, reduced mod 2. For each prefix with n half-gaps, its deepest odd fringe index, left or right, is exactly the last j<n with a_j=1. Indeed, the parity row at any depth is zero if and only if its whole left fringe is zero, by triangular Pascal inversion. Applying the same argument at the right gives the same last nonzero index. At that depth the parity row is constant one. Thus the length of the terminal odd row in a prefix is 1 plus the number of consecutive zeros since the last parity driver. This is not a statement about constant raw gap parity.

On the 1,857,857 positive prime half-gaps through 30 million:
* 929,133 left parity drivers are nonzero.
* The longest zero run has **24** entries, uniquely from indices 1,451,839 to 1,451,862. Its preceding driver corresponds to prefix endpoint 23,060,461; the final zero corresponds to 23,060,923.
* The longest one run has **19** entries, attained twice.
* The [independent finite interval certificate](https://github.com/eliottcassidy2000/math/blob/1ce0ae708a491a135ae47ae9de2bc758a729dd03/research/littlewood-gilbreath-full-append-interval-through-30-million.md) upgrades the odd row to a literal all-one integer row for each checked prefix. Consequently the largest terminal all-one row there has length 25. No parity model is required for the finite count, and it gives no uniform bound for all primes.

To compute the drivers, reduce the initial gap row mod 2. Since binomial(j,i) is odd exactly when i is a bit-submask of j, the first parity diagonal is the subset XOR transform of that initial word. It takes O(n log n), no separate transform per prefix and no integer difference triangle. The low 256 parity drivers are also checked below by direct differencing.

```js

function parity(N){
 const w=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!w[i]){p.push(i);for(let j=i*i;j<=N;j+=i)w[j]=1;}
 const a=Uint8Array.from(p.slice(2),(x,i)=>((x-p[i+1])/2)&1);
 for(let mask=1;mask<a.length;mask*=2)for(let base=mask;base<a.length;base+=2*mask)for(let j=0;j<mask&&base+j<a.length;j++)a[base+j]^=a[base+j-mask];
 let slow=Uint8Array.from(p.slice(2,258),(x,i)=>((x-p[i+1])/2)&1);
 for(let i=0;i<slow.length;i++){if(a[i]!==slow[0])throw Error(i);for(let j=0;j+1<slow.length-i;j++)slow[j]^=slow[j+1];}
 let d=-1, best=0, records=[],count=0, ones=[],best1=0, at=0;
 for(let i=0;i<a.length;i++){if(a[i]){d=i;count++; const r=i-at+1;if(r>best1){ones=[];best1=r;}if(r===best1)ones.push([at,i,p[at+2],p[i+2]]);}else at=i+1;const r=i-d;
 if(r>best){best=r;records=[];}if(r===best&&r>0)records.push([i,d,p[d+2],p[i+2]]);}
 return {count,best,records,ones,best1,L:a.length};
}

const z=parity(30000000);
if(z.count!==929133||z.best!==24||z.best1!==19||
 JSON.stringify(z.records)!=="[[1451862,1451838,23060461,23060923]]"||
 z.ones.length!==2)throw Error(JSON.stringify(z));
```
