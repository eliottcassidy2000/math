# Exact penultimate odd-pack coefficients at order 23 by marked vacancy
2026-12-25. Extends the [order-19 crossover](https://github.com/eliottcassidy2000/each-problem/commit/76a1b167437a6e1d0fe27e6f183e41adee11ceae) and [order-23 top-degree census](https://github.com/eliottcassidy2000/each-problem/commit/755850b58776a4139708691d4832c0354e7b683d). For the Paley and interval tournaments on Z/23, let α_k count unordered vertex-disjoint directed simple odd-cycle packs of size k. There are exactly four physical sectors at k=6: all triangles (5 vacancies), one pentagon (3 vacancies), one heptagon (1 vacancy), or two pentagons (1 vacancy); the remaining cycles are triangles. Odd cycles have length at least 3, and length 9 would require 24 total vertices.

| sector | Paley | interval |
|---|---:|---:|
| 6 triangles | 3,388,146,652 | 4,728,578,464 |
| 5 triangles + pentagon | 66,877,285,288 | 86,865,849,472 |
| 5 triangles + heptagon | 78,157,135,452 | 121,171,825,888 |
| 4 triangles + 2 pentagons | 164,822,991,322 | 199,516,589,360 |
| total α6 | 313,245,558,714 | 412,282,843,184 |

All four sectors favor interval; penultimate difference 99,037,284,470. The top and penultimate differences are both positive, but this is not a full phase diagram or H comparison.

## Mark a literal vacancy; count only covers on the remaining named 22 sites
Every physical pack in a sector has exactly h vacancies. Translation invariance gives h α_sector =23 times the number of packs missing vertex 0. This eliminates a whole layer of enumeration. For a triangle-cover support U, choose its least named vertex i, and recurse on U minus each directed triangle containing i that is a subset of U. The empty cover count is one. For each 5- or 7-set record the exact number of directed cyclic orders by starting at its least vertex and counting paths that close. For sectors 1 and 2 choose the other four or two vacancies explicitly, then evaluate the triangle cover on the complement of the vacancies and long cycle. For sector 3 choose the heptagon and fill its complement (0 already absent). For sector 4 choose two disjoint 5-sets in increasing mask order and multiply their cyclic-order counts and the complement triangle-cover count. The fixed-vacancy totals in sector order are Paley: 736553620, 8723124168, 3398136324, 7166217014; Interval: 1027951840, 11330328192, 5268340256, 8674634320. Every nonnegative proper-cover count and weighted sector sum is within exact JavaScript safe integers. Multiplying fixed-hole totals by 23 and dividing by h gives the displayed counts. Their squares are not used.

At p=23 the Paley affine group of size 253 acts freely on these packs too: a nonidentity translation has order 23, and every nontranslation has order 11 (conjugate to scaling). An element of order 11 cannot permute six cycles nontrivially and cannot preserve a cycle support of size at most seven unless it is contained in its single fixed site. Thus all four counts are divisible by 253. For any prime p, every sector of k>1 proper cycles is a union of free translation orbits (k<p and invariant support cannot be proper), even at zero vacancies. This is a check on the full coefficients, not an explanation for the sign.

The old [March complement-support theorem THM-160](https://github.com/eliottcassidy2000/math/commit/87533b9f8edbe2255f31a001ef9856b1eb6af4b0) treats overlap via the actual complementary set, not merely its size. The [minimum-triangle terrace packing strata](https://github.com/eliottcassidy2000/each-problem/commit/a0086a4f957a0c053dc593bb2eadb5b654a603ac) similarly use physical gaps to recover a dimension invisible to the degree. Here defect length from the triangle-only pack makes the expensive lower-degree spectrum unnecessary for the two highest coefficients. The [order-13 narrow intermediate phase](https://github.com/eliottcassidy2000/each-problem/commit/7171829dca270bec05cea4a85a55da270096a3ff) explains why no conclusion about the entire envelope follows.

## Executable exact replay (Node or V8)
```js
function penult(p,S){
 const N=1<<p,full=N-1,W=full^1,adj=Array(p).fill(0),tri=Array.from({length:p},()=>[]);
 for(let a=0;a<p;a++)for(let s of S)adj[a]|=1<<((a+s)%p);
 for(let i=1;i<p;i++)for(let j=i+1;j<p;j++)for(let k=j+1;k<p;k++){const a=(adj[i]>>j)&1,b=(adj[j]>>k)&1,c=(adj[k]>>i)&1;if(a===b&&b===c){let m=(1<<i)|(1<<j)|(1<<k);for(let t of [i,j,k])tri[t].push(m)}}
 const dp=new Float64Array(N);dp[0]=2;let calls=0;
 function cnt(U){if(dp[U])return dp[U]-1;calls++;let i=31-Math.clz32(U&-U),s=0;for(let t of tri[i])if((U&t)===t)s+=cnt(U^t);if(!Number.isSafeInteger(s))throw Error("unsafe");dp[U]=s+1;return s}
 const c5=new Uint16Array(N),c7=new Uint16Array(N);
 for(let r=1;r<p;r++){const allow= W & ~((1<<(r+1))-1);function go(last,M,l){if((l===5||l===7)&&(adj[last]>>r&1))(l===5?c5:c7)[M|(1<<r)]++;if(l===7)return;let next=adj[last]&allow&~M;while(next){let b=next&-next;next^=b;go(31-Math.clz32(b),M|b,l+1)}}go(r,0,1)}
 function choose(U,k,f,M=0){if(k===0){f(M);return}while(U){const b=U&-U;U^=b;choose(U,k-1,f,M|b)}}
 let a=0,b=0,c=0,d=0;
 choose(W,4,H=>a+=cnt(W^H));
 choose(W,5,M=>{const v=c5[M];if(!v)return;const U=W^M;choose(U,2,H=>b+=v*cnt(U^H));choose(U,5,L=>{if(L>M&&c5[L])d+=v*c5[L]*cnt(U^L)})});
 choose(W,7,M=>{if(c7[M])c+=c7[M]*cnt(W^M)});
 const vals=[a*p/5,b*p/3,c*p,d*p];if(![a,b,c,d,...vals].every(Number.isSafeInteger))throw Error("unsafe");
 return {p,fixedHole:[a,b,c,d],vals,total:vals.reduce((x,y)=>x+y,0),calls}
}
for(const type of ["Paley","Interval"]){const p=23,S=type==="Paley"?[...new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p))]:Array.from({length:(p-1)/2},(_,i)=>i+1);console.log(type,penult(p,S))}
```
