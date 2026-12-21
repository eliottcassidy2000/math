# Equal spacing of all four collared prime charts has a sharp local threshold

The [actual collared seven-prime fibre](https://github.com/eliottcassidy2000/math/blob/5703e5ea0fc3d9065813e5e04cc01f61e184da98/research/weil-gilbreath-apex-collar-bit-wheel-tradeoff-and-seven-prime-fibre.md) realizes each lift separately at slope 5 and a common phase. Require now that the four chart starts are x,x+D,x+2D,x+3D. The smallest disjoint wheel-admissible spacing is **210**, in seven of the 24 orders. This spacing is not yet verified on actual consecutive primes.

## The common phase is forced

Label the charts 0,1,2,3 by their two binary choices, low bit first. In prime units their seven offsets are 10i+2b_i with b=(0,first,1,0,second,1,0). All span 60 and contain the common subset C={0,22,30,52,60}. For q=2 or 3, any nonzero spacing mod q makes the four starts themselves meet every residue. For q=5, C contains residues 0 and 2, and four starts of nonzero stride miss only one residue; translating by 2 fills that residue. For q=7, C≡{0,1,2,3,4}; its avoiding set has size two and the four translated avoiding sets have empty intersection for nonzero stride. Indeed a common phase would put all four distinct starts in that two-element set. Thus **210 divides D** even without imposing a common starting phase.

## Order and local separation counts

For order π let A_q(j) be the residues avoiding chart j. The number of first starts at q is the cardinality of the intersection of A_q(π(s))−sD over s=0,1,2,3. This extends [Hardy's two-chart circular correlation](https://github.com/eliottcassidy2000/math/blob/0875f40c8cec4523e10807aab53d56fd2088c6f2/research/hardy-gilbreath-cubic-dead-common-phase-through-nineteen.md). The 28 forms cannot exhaust any prime >28, so the only local factors are primes through 23. Replay over the multiples of 210 gives:

| Minimum D | Orders |
|---:|:---|
| 210 | 0132, 0312, 1302, 2130, 3012, 3102, 3120 |
| 840 | 0123, 0321, 1230, 1320, 2031, 2103, 2301, 2310, 3021, 3201, 3210 |
| 2100 | 0213, 0231, 2013 |
| 2310 | 1023, 1032, 1203 |

At D=210, orders 1302 and 3102 give the most starts: 120 each modulo 223,092,870. Order 1302 has smallest allowed first phase 2,595,391. Its residue choices at 2,3,5,7,11,13,17,19,23 number 1,1,3,1,1,1,2,4,5 respectively. The exact count is a product by CRT, not a model of independent primality.

## Conditional contiguous realization

For order 1302 at D=210 the required sites span offsets [0,690]. Choose a distinct fresh guard prime >690 for each skipped even offset (318 guards). This includes all the omissions between the four seven-site blocks, not just inside each block. CRT can retain the first phase above, and no guard divides a retained form identically because it exceeds the whole diameter. At unguarded primes local admissibility is unchanged. Dickson would give infinitely many such strings of **28 consecutive primes**. The four observed blocks independently do not establish this exact spacing.

The [one-hole board](https://github.com/eliottcassidy2000/abstract-structures/blob/541a6b82a37ef55c2f6386f2c62bd1b3a6dcd9eb/abstract-concepts/unequal-shore-domino-defect-and-divisor-count.md) retains the name of the marked selector; this spacing test needs the order of all the selector names. [Gauss's interval frontier](https://github.com/eliottcassidy2000/math/blob/87b527707788857fbc56b8ce24257f1c14c1fdac/research/gauss-gilbreath-common-phase-seam-interval-frontier.md) instead intersects all candidate seams at one translation. [Euclid's cross-wheel test](https://github.com/eliottcassidy2000/math/blob/eb5dc1e8c63c5d93b7c940c9c72daf8f013ed32a/research/euclid-gilbreath-two-active-primes-cross-wheel-cutoff.md) also distinguishes common admissibility from independent survival, but the forced residue here is on the separation, not the internal slope. None of these is a bound on arbitrary prime runs or the prime-2 wall.

```js
function census(){
const P=[2,3,5,7,11,13,17,19,23], W=210;
const S=Array.from({length:4},(_,b)=>Array.from({length:7},(_,i)=>10*i+2*(i%3===1?(b>>Math.floor(i/3)&1):+(i%3===2))));
function perms(A){return A.length?A.flatMap((x,i)=>perms(A.filter((v,j)=>j!==i)).map(q=>[x,...q])):[[]];}
const Ans=[];
for(let ord of perms([0,1,2,3])){
 const cmp=(d,det=false)=>{
  let U=ord.flatMap((k,j)=>S[k].map(x=>x+d*j));
  let loc=P.map(q=>[q,q-new Set(U.map(x=>x%q)).size]);return det?loc:loc.every(([,a])=>a>0);
 };
 let a=62;while(!cmp(a))a+=2;
 let b=W;while(!cmp(b))b+=W;
 Ans.push([ord.join(""),a,b,cmp(a,true),cmp(b,true)]);
}

const Q=Array.from("1302",Number).flatMap((a,j)=>S[a].map(x=>x+210*j));
let mod=1,R=[0];for(const p of P){R=R.flatMap(r=>Array.from({length:p},(_,i)=>r+i*mod).filter(x=>Q.every(u=>(x+u)%p)));mod*=p;}
if(mod!==223092870||R.length!==120||Math.min(...R)!==2595391)throw Error("phase");
return Ans;}
const z=census(),freq={};for(const [,d,b] of z){if(d!==b)throw Error("forced phase");freq[d]=(freq[d]||0)+1;}
if(JSON.stringify(freq)!=='{"210":7,"840":11,"2100":3,"2310":3}')throw Error("orders");
```
