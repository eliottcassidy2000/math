# Sharp joint spans for the four- and five-gram modular alias families

The [width-13 mod-5 classification](https://github.com/eliottcassidy2000/math/blob/21f6363aec4799d38da54221c831babc817c7c6b/research/gilbreath-sharp-fourgram-complete-mod-five-collisions-and-minimum-span.md) and [width-15 mod-15 classification](https://github.com/eliottcassidy2000/math/blob/66b63e10576832959839238072c996e49ba5247d/research/littlewood-gilbreath-sharp-fivegram-full-modulus-collisions.md) optimize the size of one window. A different optimization is the span of **both** windows on the same prime line, from the earlier start to the later finish. Let the two starts be separated by an even shift h>0. Check consecutiveness on the overlap and check admissibility on the translated union, not on two independent wheels or on an unshifted common phase.

| Width and entire tape read | Unique minimum jointly admissible hull | Each window | Shift | Loop variable, common tail | Local failure depths |
|---|---:|---:|---:|---|---|
| 13, mod 5 | 722 | 242 | 480 | (61,1) | (6,4) |
| 15, mod 15 | 1220 | 290 | 930 | (47,7) | (5,6) |

The orientation is as written by the generating arrays below. In particular, the shortest individual five-gram common-wheel example has tail 3 and span 282, but the shortest joint hull uses tail **7**, costing eight more units locally. Both winning placements are disjoint. The search includes overlapping placements and a shared endpoint; it does not assume either is forbidden.

## Proof

The cited complete classifications give the two loop families for the indicated moduli, up to interchange. In the first take y=16+15j, j≥1; in the second y=2+15j, j≥1. Removing equality y=16 or y=2 is safe; in the first family the smaller residue representative 1 is ruled out by the separate mod-7 wheels as shown in the classification. The window lengths L are 118+2(y+z) and 182+2(y+z), respectively. The explicit witnesses give upper bounds H=722,1220, so the exact bound L+2≤H is sufficient to enumerate all positive y,z, with no a priori gap cutoff.

For each even h≤H−L, translate the second offset set by h. If h≤L, on [h,L] the sets must agree exactly: a required prime on only one side would violate the other window's consecutiveness. This is the prefix/suffix gluing condition, not a congruence test. Then at each prime p reject if the union occupies every residue. There are at most 28 or 32 points, so checking through prime 31 is sufficient. The replay gives one winner in each census. An actual prime pair starting above 31 must pass these tests. For starts ≤31 the replay directly compares the actual consecutive-prime records through 31+H, avoiding misuse of a wheel at a prime that equals a required site. Thus the hull lower bounds also apply to actual prime windows, unconditionally.

For conditional sharpness, assign each unwanted even offset in the two disjoint windows a distinct prime greater than H and force it to be composite by CRT. At these primes no difference between a wanted and unwanted site can vanish. Keep the start odd, so odd offsets are composite above 2. On the resulting progression the wanted affine forms are admissible: at guard primes they are always nonzero, and at the other primes the original translated union was admissible. Dickson's conjecture would realize infinitely many such pairs. No actual prime realization or proof of the prime-2 wall is asserted.

This is the same induced-versus-subgraph distinction as the [convex unit-distance amplification](https://github.com/eliottcassidy2000/math/commit/a54643cb7f53a9de44e77f6ed8aece3c058629fb): required contacts are only half the evidence. See also the [addressed fold audit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) and the [small-wheel complement optimization](https://github.com/eliottcassidy2000/math/blob/2343823455acc2d8007e709561212ef9d2393b3d/research/gilbreath-trigram-wheel-complement-pareto.md).

```js
const assert=(x)=>{if(!x)throw Error("certificate")};
const eq=(a,b)=>assert(JSON.stringify(a)===JSON.stringify(b));
const P=[2,3,5,7,11,13,17,19,23,29,31];
const off=a=>a.reduce((v,x)=>[...v,v.at(-1)+2*x],[0]);
const wheel=(a,p)=>new Set(a.map(x=>x%p)).size<p;
function depth(w){for(let d=0;w.length;d++){if(w[0]!==1)return d;
 w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return null;}
const record=(w,k)=>JSON.stringify([w.slice(0,k),w.slice(-k),
 Array.from({length:w.length-k+1},(_,i)=>w.slice(i,i+k).join(",")).sort()]);
const four=(y,z)=>[[1,2,4,8,16,2,4,8,y,2,4,8,z],[1,2,4,8,y,2,4,8,16,2,4,8,z]];
const five=(y,z)=>[[1,2,4,8,16,y,4,8,16,2,4,8,16,2,z],[1,2,4,8,16,2,4,8,16,y,4,8,16,2,z]];
function census(k,H){
 const f=k===4?four:five, C=k===4?118:182, out=[];
 for(let y=k===4?31:17;C+2*(y+1)+2<=H;y+=15)
 for(let z=1;C+2*(y+z)+2<=H;z++){
  const [a,b]=f(y,z);if(depth(a)===depth(b))continue;
  const [A,B]=[off(a),off(b)], L=A.at(-1);
  assert(L===C+2*(y+z)&&L===B.at(-1));
  if(!P.every(p=>wheel(A,p)&&wheel(B,p)))continue;
  for(const rev of [false,true]) {
   const [X,Y]=rev?[B,A]:[A,B];
   for(let h=2;h+L<=H;h+=2){
    const Z=Y.map(x=>x+h);
    if(h<=L&&(X.some(x=>x>=h&&!Z.includes(x))||Z.some(x=>x<=L&&!X.includes(x))))continue;
    if(P.every(p=>wheel([...X,...Z],p)))out.push([y,z,rev,h,L,depth(a),depth(b)]);
   }
  }
 }return out;
}
eq(census(4,722),[[61,1,false,480,242,6,4]]);
eq(census(5,1220),[[47,7,false,930,290,5,6]]);
function isPrime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
function small(k,H){
 const primes=Array.from({length:H+32},(_,i)=>i).filter(isPrime);
 const W=primes.slice(0,-(k===4?13:15)).map((n,i)=>[n,primes.slice(i+1,i+(k===4?14:16)).map((x,j)=>(x-primes[i+j])/2)]);
 for(const [i,[n,a]] of W.entries())if(n<=31){
  const r=record(a,k),d=depth(a),M=k===4?5:15;
  for(const [m,b] of W.slice(i+1))if(m-n+off(b).at(-1)<=H&&r===record(b,k)&&d!==depth(b)&&a.every((v,j)=>(v-b[j])%M===0))throw Error("small prime exception");
 }
}
small(4,722);small(5,1220);
```
