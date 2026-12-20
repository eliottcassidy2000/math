# Two arbitrary marks on a three-phase Gilbreath core

[Euler's two-ended alternating seam](https://github.com/eliottcassidy2000/math/blob/f9894935d705d72776cd46e79d36692bebbbfd62/research/euler-gilbreath-two-ended-alternating-exact-seam.md) cools the interior to zero in two rows. A three-phase core need not become zero, but its **two endpoint receipts** are still exact. Its numerical core is a subtractive Euclidean system, and after Euclidean cooling each endpoint needs just one repeated fold, a count, and the proper named phase.

Take n top half-gaps (x,a,b,c,a,b,c,…,y) with the two ends free and n−2 interior entries from the period-three tape. Let w^(t) be its infinite cyclic three-entry difference row, indexed from zero at the first interior site. Until the final meeting, update the left receipt with |x_t−w^(t)_0| and the right with |y_t−w^(t)_(n−t−3 mod 3)|, for t=0,…,n−3. The exact apex is the absolute difference of the resulting two receipts. No mutation of an extreme top value can affect a strictly interior cell: its backward cone misses both endpoints. This proves the recurrence and the first-meeting claim, and the same receipt identity works for an arbitrary fixed core if its interior values are available.

## Euclidean compression and exact inversion

After the first cyclic difference, the three magnitudes are u,v,u+v for the adjacent separations of the initial sorted triple. Each cyclic difference replaces the pair by |u−v| and min(u,v). For integral data it eventually reaches a rotation of (0,g,g), where g=gcd(u,v); the zero then advances one phase per step. From this row onward the left receipt sees the phases in reverse order and the right receipt in increments of −2 modulo 3, because its physical index also moves. Each three-step block thus applies two copies of F_g(z)=|z−g| and one identity on **each** side. A partial block just needs its zero position.

For any k, write z=qg+r with 0≤r<g (g=0 is identity). Then F_g^k(z)=z−kg for q≥k, and otherwise is r or g−r according as k−q is even or odd. Consequently a target t≤g has preimages qg+t or qg+(g−t), for q=0,…,k with the corresponding parity; a target above g has just one preimage kg+t. This is at most two clipped step-2g progressions in the first case, with any ties harmless. To solve for all right marks giving a unit apex, invert the two nonnegative targets left±1, then invert the finitely many pre-cooling folds using z↦c±z and discarding negatives. No scan over the magnitudes of candidate end marks is needed.

There is also an exact late rail without any periodicity assumption: if both marks exceed the sums of their respective tolls, both receipts are linear subtractions, and the unit condition is just |x−y−(left toll sum−right toll sum)|=1. On either fixed sign rail, translating both marks by a common multiple of all the wheel primes preserves all wheel tests and the unit output. This provides admissible arbitrarily tall *matched* ends if one admissible point already lies on that rail; it does not produce consecutive primes.

## Genuine bulk windows

The scan through 20 million, requiring at least two full interior periods, found 142 eight-gap, 18 nine-gap, and two ten-gap unit certificates with **both** ends changed from their three-phase extension. No such period-three core of length n−2 appeared for n=11,…,18 in this finite scan. The two ten-gap examples are

* 2,476,297–2,476,391: (3,2,7,6,2,7,6,2,7,5), receipts (0,1);
* 18,772,723–18,772,861: (3,5,9,7,5,9,7,5,9,10), receipts (2,1).

These are exact matches, not just cap tests. The mechanism combines the earlier period-three transport, the subtractive Euclidean difference clock, and the first-meeting distinction from marked staircase work. It remains a local certificate; it provides neither the location nor the density of such seams along the anchored prime-2 wall.

## Exact replay

14,000 synthetic integer fixtures and literal consecutive-prime scans. The receipt and direct triangle agree on all tested cores.

```js
console.log((()=>{function edges(n,x,y,w){let t=0,N=n-2;const cyc=(j)=>((j%3)+3)%3;function repeat(z,g,k){if(!g)return z;let q=Math.floor(z/g),r=z%g;if(q>=k)return z-k*g;return (k-q)&1?g-r:r;}
while(t<N){let g=Math.max(...w);if(w.some(v=>v===0)&&w.reduce((s,v)=>s+v,0)===2*g){let R=N-t,k=2*Math.floor(R/3),L=k,U=k;for(let j=0;j<R%3;j++){if(w[cyc(-j)])L++;if(w[cyc(n-t-3-2*j)])U++;}return [repeat(x,g,L),repeat(y,g,U)];}
x=Math.abs(x-w[0]);y=Math.abs(y-w[cyc(n-t-3)]);w=w.map((v,i)=>Math.abs(v-w[(i+1)%3]));t++;}
return [x,y];}
function apex(v){while(v.length>1)v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));return v[0];}
let test=0;for(let n=5;n<=32;n++)for(let i=0;i<500;i++){let w=[(17*i+n)%23,(31*i+2*n)%41,(37*i+3*n)%59],x=(i*i+n)%123,y=(i*(n+1))%158,v=[x,...Array.from({length:n-2},(_,j)=>w[j%3]),y],a=edges(n,x,y,w);if(apex(v)!==Math.abs(a[0]-a[1]))throw Error([n,i]);test++;}
const M=20_000_000,C=new Uint8Array(M+1),P=[];
for(let n=3;n*n<=M;n+=2)if(!C[n])for(let j=n*n;j<=M;j+=2*n)C[j]=1;
for(let n=3;n<=M;n+=2)if(!C[n])P.push(n);const g=P.slice(1).map((p,i)=>(p-P[i])/2),rows=[];
for(let n=8;n<=18;n++){let all=0,unit=0,both=0,unitboth=0,witness=[];
for(let i=0;i+n<=g.length;i++){const a=g[i+1],b=g[i+2],c=g[i+3];if(a===b&&b===c)continue;let j=4;while(j<n-1&&g[i+j]===g[i+j-3])j++;if(j<n-1)continue;
const x=g[i],y=g[i+n-1],isseam=x!==c&&y!==[a,b,c][(n-2)%3],r=edges(n,x,y,[a,b,c]),z=Math.abs(r[0]-r[1]);all++;unit+=+(z===1);both+=+isseam;unitboth+=+(isseam&&z===1);if(isseam&&z===1&&witness.length<6)witness.push([P[i],P[i+n],g.slice(i,i+n),r]);if(z!==apex(g.slice(i,i+n)))throw Error([i,n]);}
rows.push({n,all,unit,both,unitboth,witness});}
return {test,rows};})());
```
