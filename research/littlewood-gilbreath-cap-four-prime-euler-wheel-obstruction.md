# A finite wheel rules out every cap-four full Euler window on consecutive primes

The [universal synthetic cap-four lifts](https://github.com/eliottcassidy2000/math/blob/ff6981d3de741db6e44f40286f84834d71ffc193/research/weil-gilbreath-cap-four-universal-euler-hot-lift.md) realize every Euler parity tape with small integer half-gaps. The same cap is impossible on the actual primes: **no 40 consecutive odd primes with every gap at most 8 can realize all 32 labels of the eight-lane Euler bank.** In fact at most 26 labels are possible. This is a finite wheel certificate valid at unbounded prime heights.

Use the [named Euler edge labels](https://github.com/eliottcassidy2000/math/blob/1647802ec6de000a417b488bc5701cd64509b08b/research/littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md). For primes larger than the wheel primes, the entire 40-prime interval must be an increasing subsequence of a single connected run of units in the periodic wheel: consecutive wheel units more than eight apart cannot be crossed by a step of length at most eight, even if some wheel units are composite. In each wheel run enumerate all subsequences of length 40 with steps at most eight. Translation by the wheel modulus either keeps all mod-4 prime bits or complements them together, and all named labels are even XORs, so it does not affect the labels. It is therefore enough to take each run once per period. The starts at or below the largest wheel prime are checked directly.

* Modulo 210 there is just one run long enough, with 46 units. The bank already cannot use all 32 labels; 31 is attained by four wheel subsequences.
* Modulo 2·3·5·7·11 there are two 43-unit runs and the score is at most 28.
* Modulo 2·3·5·7·11·13 the only long runs have lengths 41,41,42,42. Across all their subsequences the maximum is 26.

Attainment here means attainment on the wheel, not on consecutive primes. Unlike a prime sieve to a large $X$, the finite check excludes all starts. It is not an obstruction when even one prime gap exceeds eight; the [genuine full Euler windows](https://github.com/eliottcassidy2000/math/blob/551738f1659fcb9806286eb154a835cfae2b915b/research/littlewood-gilbreath-full-euler-cyclic-cut-hot-apex.md) do have larger gaps.

~~~js
function trial(ps){const W=ps.reduce((a,b)=>a*b,1),R=[];for(let i=1;i<W;i+=2)if(ps.every(p=>i%p))R.push(i);
function score(P){let set=new Set;for(let i=0;i<32;i++){let b=((P[i]^P[i+8])>>1)&1;for(let r=1;r<=4;r++)for(let m=8-r,j=m;;j=(j-1)&m){b^=((P[i+(r+j)%8]>>1)&1)<<r;if(!j)break}set.add(b)}return set.size}
const n=R.length,cut=R.findIndex((v,i)=>v-(i?R[i-1]:R.at(-1)-W)>8);let C=[],H={},scores={},record=[];
function work(B){H[B.length]=(H[B.length]??0)+1;for(let i=0;i+40<=B.length;i++)walk([B[i]],i,B);}
function walk(P,i,B){if(P.length===40){let d=score(P);scores[d]=(scores[d]??0)+1;if(!record.length||d>record[0])record=[d,P];return;}for(let j=i+1;j<B.length&&B[j]-B[i]<=8&&P.length+B.length-j>=40;j++)walk([...P,B[j]],j,B);}
for(let k=0;k<n;k++){const j=(cut+k)%n,x=R[j]+(cut+k>=n?W:0);if(C.length&&x-C.at(-1)>8){if(C.length>=40)work(C);C=[]}C.push(x)}if(C.length>=40)work(C);
let p0=ps.at(-1),small=[],prime=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>=2};for(let x=3;small.length<48;x+=2)if(prime(x))small.push(x);
if(small.slice(0,small.findIndex(p=>p>p0)).some((p,i)=>Math.max(...small.slice(i+1,i+40).map((q,j)=>q-small[i+j]))<=8))throw Error("small prime coverage");
return {W,H,scores,record};}
for (const wheel of [[2,3,5,7],[2,3,5,7,11],[2,3,5,7,11,13]]) {
  console.log(trial(wheel));
}
~~~
