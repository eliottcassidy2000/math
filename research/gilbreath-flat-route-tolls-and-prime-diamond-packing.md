# When sibling toll is independent of the staircase route

Let a finite nonnegative row a of length n generate an absolute-difference triangle under D. Trace a route backward from its apex to a specified top site, removing the left or right endpoint of the current support. Its toll is the sum of the heights of the siblings not chosen. Call the triangle **flat** if, for each top site separately, all routes to that site pay the same toll. This is an integer property, not the equality of the route tolls mod 2, which holds automatically for fixed endpoints.

## Complete classification from just the first two rows

For n≥4 the flat rows are exactly the following two disjoint types:

1. **Constant middle:** every interior entry is a common m, and the two endpoint entries are arbitrary ≥m.
2. **Alternating middle:** positions alternate m with positive excess above m. Each interior positive excess is the same h>0. Any endpoint that is on the high parity may have larger excess (≥h).

An elementary diamond with lower row A,B,C has the difference of the two orders of endpoint deletion equal to
```
2(min(A,B)−min(B,C)).
```
This is [the integer toll curl](https://github.com/eliottcassidy2000/abstract-structures/commit/fc27888cfd3a9328609eedf1a18658a537656d54). Every diamond can be embedded between a prefix from the apex and a suffix to a fixed top site, so flatness requires all curls to vanish. Conversely routes with a common endpoint differ by adjacent exchanges of opposite steps, so zero curl suffices.

On any row, no nonzero curls means all adjacent minima are the same m. Thus every entry is ≥m and no two adjacent entries are both >m. A high interior entry contributes its excess twice, at the two adjacent positions of the difference row. Let its adjacent minima be c (the second row is also curl-free). If c=0, these two equal positive neighbors cannot occur; hence there was no interior high entry, giving type 1. If c>0, every difference is positive, so m and high entries alternate, and each repeated pair has excess exactly c. An endpoint high excess need only be ≥c. In that case the whole difference row has type 1. Finally the difference of a type-1 row is again type 1 (interior zeros, endpoint excesses) until the two-entry row, where there is no curl to test. This proves the criterion from the first two rows alone.

For the alphabet {0,…,M}, type 1 contributes `(M+1)(M+2)(2M+3)/6` rows. Type 2 adds `M(M+1)(M+2)/3` for even n and `M(M+1)/2+M(M+1)^2(M+2)/12` for odd n≥5. To count, fix s=M−m and choose a positive h≤s. At even n each choice of high phase puts a high entry at one endpoint, with s−h+1 options. At odd n one phase has both endpoints low, the other both high with (s−h+1)^2 options. Sum these polynomials.

## Many independent same-endpoint swaps on actual prime data

Suppose all entries within each row of a triangle are more than M apart. A zero-curl triple must have its strict minimum in the middle. Two consecutive triples cannot both have that property. Begin at the apex and do the following:

- If its next diamond is nonzero, reserve the diamond with both orders allowed, and descend to the common vertex two rows lower.
- If its next diamond is zero and at least three levels remain, descend one step towards whichever child has a nonzero next diamond. Such a child exists by the consecutive-triple observation. Reserve that diamond.
- Finish any unused last steps by a fixed route.

This packs k≥floor((n−1)/3) diamonds along one spine. The choice of order at every reserved diamond rejoins the same spine. All resulting routes therefore have the **same single top endpoint**, and changing one order changes the total toll by more than 2M without changing any other chosen diamond. In particular the toll range is at least 2M k, and there are at least k+1 distinct tolls (switch each diamond from its cheaper to its dearer order, one at a time). No assertion that all 2^k tolls are distinct is needed.

Use the [archived simultaneous height-separation theorem for consecutive primes](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-ORANGE-DENSITY.md), with fixed 0<epsilon<1, beta=1−epsilon, M=floor((log X)^beta), and n the triangle width from that theorem, asymptotic to epsilon log log X / log log log X. For a proportion tending to one of primes in [X,2X], **two routes from the same apex to one common source** have integer tolls separated by
```
at least c_epsilon (log X)^(1−epsilon) · log log X / log log log X .
```
They have identical total toll parity. This is quantitative evidence in the actual prime tape that parity and even the choice of source do not give an integer toll estimate. This short-cone result does not bound a route in a cone of depth comparable to the wall index or settle Gilbreath.

## Why to keep six marked arcs

The [marked K₄ chart](https://github.com/eliottcassidy2000/abstract-structures/commit/0c59c9e61adfce42316ed7e0636cd5f4bceefa4e) distinguishes which input port contributed to a binary state. At an integer toll diamond the same endpoints and the same XOR cost still permit an even difference, recorded by two clipped minima and their oriented order. A flat triangle is exactly where dropping the route label is also legal for the integer cost; elsewhere the [Young order-ideal method](https://github.com/eliottcassidy2000/abstract-structures/commit/fc27888cfd3a9328609eedf1a18658a537656d54) retains the choice. The [disjoint seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/disjoint-staircase-four-color-seams.md) retains another relation: shared supports, not route cost. A shared source is compatible with very large differences between the paths.

The replay checks the classification and closed counts on 585,718 integer words, then checks the packing algorithm on 4,000 distinct-row examples. The asymptotic prime input is the archived sieve theorem, not this finite replay.

```js
const ok=(x,s)=>{if(!x)throw Error(s)};
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function tri(a){const b=[a];while(b.at(-1).length>1)b.push(D(b.at(-1)));return b;}
function cur(a,i){return Math.min(a[i],a[i+1])-Math.min(a[i+1],a[i+2]);}
function flat(a){return tri(a).every(b=>b.slice(2).every((_,i)=>cur(b,i)===0));}
function form(a){const u=Math.min(...a), z=a.map(v=>v-u);
 if(z.slice(1,-1).every(v=>v===0))return true;
 if(!z.every((v,i)=>i===0||((v===0)!==(z[i-1]===0))))return false;
 const h=z.slice(1,-1).find(v=>v>0);return h>0&&z.slice(1,-1).every(v=>v===0||v===h)&&[z[0],z.at(-1)].every(v=>v===0||v>=h);}
let tested=0;
for(let M=1;M<=4;M++)for(let n=4;n<=8;n++){let cnt=0;for(let w=0;w<(M+1)**n;w++){
 let v=w;const a=Array.from({length:n},()=>{const x=v%(M+1);v=Math.floor(v/(M+1));return x;});
 const x=flat(a);ok(x===form(a),"classification");if(x)cnt++;tested++;
 }
 const u=(M+1)*(M+2)*(2*M+3)/6+((n%2===0)?M*(M+1)*(M+2)/3:M*(M+1)/2+M*(M+1)**2*(M+2)/12);
 ok(cnt===u,"count");
}
let seed=129,greedy=0;
for(let trial=0;trial<4000;trial++){
 const n=4+trial%27, top=Array.from({length:n},()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>5;});
 const b=tri(top);if(!b.every(a=>new Set(a).size===a.length))continue;
 let i=0,t=n-1,k=0;while(t>=2){if(cur(b[t-2],i)){i++;t-=2;k++;}else if(t>=3){if(!cur(b[t-3],i))i++;ok(cur(b[t-3],i)!==0,"find swap");t--;}else break;}
 ok(k>=Math.floor((n-1)/3),"packing");greedy++;
}
console.log({tested,greedy});
```
