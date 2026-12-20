# A full prime Euler tour can stay hot: one cyclic shift changes the half-gap apex from 0 to 12

The earlier [finite near-Euler heat census](https://github.com/eliottcassidy2000/math/blob/e78d30a0a427825df9064d0491911a2173f0044c/research/littlewood-gilbreath-near-euler-actual-integer-heat.md) left full coverage undecided. Two adjacent 40-prime windows now settle the proposed implication in the negative. Their 32 named observation labels are both full Euler tours and differ only by cyclic rotation. More strongly, their **integer half-gap words themselves differ by the same cyclic rotation**, not just their parity tape. But their iterated absolute-difference apices are different:

| First prime | Last prime | 8-lane mask | Cooling depth | Half-gap apex |
|---:|---:|---:|---:|---:|
| 441104233 | 441105031 | 204 | 36 | 0 |
| 441104249 | 441105047 | 102 | none | 12 |

Both the removed and appended prime gap equal 16. The first word of half-gaps is
`
8 27 3 10 11 18 3 19 5 13 15 5 6 9 13 50 3 7 9 8 3 12 1 9 2 9 10 6 8 10 15 5 22 8 1 11 3 13 9
`
and its labels in order are
`
3 20 12 4 29 30 11 13 14 26 22 18 15 16 17 27 28 21 7 8 24 9 19 5 23 25 2 31 0 1 10 6
`
Move the leading 8 and the leading label 3 to their respective ends to obtain the second word. The last six rows of the second are [1,3,3,1,1,15], [2,0,2,0,14], [2,2,2,14], [0,0,12], [0,12], [12]; the last three rows of the first are all zero. The full closed tour, even kept in cyclic order, loses the cut where the integer difference triangle begins. Neither local window begins with the prime 2, so this is not a counterexample to Gilbreath.

I checked both intervals by trial division (every odd integer across the two endpoints, up to its square root). The following independent sieve found 26 full windows and 361 one-label-defect windows through 500,000,000. Among the full windows, these are the first hot example and the only positive apex through the cutoff. Depth counts from the half-gap row; a negative value records no cooling. For label conventions see the [32-step replay](https://github.com/eliottcassidy2000/math/blob/1647802ec6de000a417b488bc5701cd64509b08b/research/littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md).

~~~js
const N=500000000;const c=new Uint8Array((N>>>4)+1);for(let p=3;p*p<=N;p+=2)if(!(c[p>>>4]&(1<<((p>>>1)&7))))for(let j=p*p;j<=N;j+=2*p)c[j>>>4]|=1<<((j>>>1)&7);
const table=new Uint8Array(512);for(let w=0;w<512;w++){let b=(w^(w>>8))&1;for(let r=1;r<=4;r++)for(let m=8-r,j=m;;j=(j-1)&m){b^=((w>>((r+j)&7))&1)<<r;if(!j)break}table[w]=b}
const ring=new Uint32Array(64), labels=new Uint8Array(32), hist=new Int32Array(32);let k=-1,w=0,distinct=0, full=[], nearCount=0, hot=[];
function rows(k){let d=Array.from({length:39},(_,j)=>(ring[(k-38+j)&63]-ring[(k-39+j)&63])/2);let cool=-1,last;for(let dep=0;d.length;dep++){if(cool<0&&d.every(x=>x<=1))cool=dep;last=d[0];d=d.slice(1).map((v,j)=>Math.abs(v-d[j]))}return [ring[(k-39)&63],ring[k&63],cool,last]}
for(let p=3;p<=N;p+=2)if(!(c[p>>>4]&(1<<((p>>>1)&7)))){k++;ring[k&63]=p;w=(w>>1)|((p>>1&1)<<8);if(k<8)continue;let slot=(k-8)&31;if(k>=40&&--hist[labels[slot]]===0)distinct--;const b=table[w];labels[slot]=b;if(hist[b]++===0)distinct++;if(k<39)continue;if(distinct===32){let r=rows(k);full.push(r);if(r[3]>1)hot.push(r)}if(distinct===31)nearCount++}
console.log({N,totalPrimes:k+1,full,nearCount,hot});
~~~
