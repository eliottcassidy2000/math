# The next prime splits the positive eight-gap wheel into antipodes

The [positive four-gap word](https://github.com/eliottcassidy2000/math/blob/ed5a6a7fcf96b11d3e2dffbef83a00a8f2ff5c00/research/heraclitus-gilbreath-positive-four-gap-exact-next-prime-phase.md) has a parity-pair sum obstruction and a worst-case next-prime cutoff of 3p−4 half-gaps. For a [positive least-period-eight high plateau](https://github.com/eliottcassidy2000/math/blob/1b8c38a891686eb7bf086cb4cbdff22e6342275b/research/gilbreath-positive-plateau-wheel-four-and-eight-period-thresholds.md), a literal antipodal pair gives the next result: **the sharp cutoff is 4p−2 half-gaps for every odd p≥11 missing from the period advance**, and the exact small-prime cutoffs for p=3,5,7 are 9,15,25. This gives an unconditional (4+o(1)) log H ceiling on this particular repeat among actual consecutive primes with half-gap cap H. It is not a cutoff on arbitrary periods or the leading-prime boundary.

## The antipodes

Up to rotation and reversal, write the eight-gap word as

    (x, x+b, x+a+b, x+a, x+2a, x+2a+b, x+a+b, x+a),

where a>0, and put L=2x+2a+b. Count increasing endpoint positions from 0, and use half-gap offsets S_i=Σ_{j<i} g_j (actual prime offsets are twice these). Over eight gaps the half-gap advance is 4L. For p not dividing L there is exactly one forbidden index f_i in each phase class i modulo 8, over an 8p window. Anchor one forbidden hit at f_0=0; other choices of starting residue rotate all hits by a multiple of eight. The exact formula is

    f_i = 8 [ −S_i/(4L) mod p ] + i.

Since S_5−S_1=2L, subtracting gives f_5−f_1=4p modulo 8p. Thus any hit-free cyclic arc sits between antipodal hits and its largest possible length between endpoints is 4p. A gap G between consecutive hits leaves G−1 allowed endpoints, hence G−2 half-gaps. For a specific word the exact avoidance cutoff is obtained by sorting the eight hits and taking the largest cyclic gap minus two.

## Equality over each prime field

Normalize L=1 modulo p by scaling x,a,b. For p≡1 mod 4 take x=1,a=3 and b=1−2x−2a. The hit vector in *phase order* is

    (0, 2p−1, 6p+12, 19, 12, 6p−1, 6p, 7).

For p≡1 mod 4 and p≥13, the interval (f_1,f_5) has no hit. For p≡3 mod 4 take x=4,a=1 and the same rule for b. The hit vector is

    (0, 8p−7, 2p+4, 3p+2, 4, 4p−7, 2p, 3p−2).

For p≡3 mod 4 and p≥11, the interval (f_5,f_1) has no hit. These vectors follow by substituting in the phase formula; all entries lie in [0,8p). CRT can make x,a,b multiples of every smaller odd prime without disrupting the prescribed residues mod p. Choose positive lifts of x,a and then a sufficiently large b to enforce b≥x+4a, the high condition at H=x+2a+b. Hence the sharpness example can meet all earlier wheel primes simultaneously. For p=3,5,7 the exhaustive replay needs only p² pairs x,a after the same normalization. This is local sharpness, not a matching lower bound for actual primes.

## Unconditional prime consequence

Take the first odd prime p not dividing L. The product of the preceding odd primes divides L≤2H. The prime number theorem for the primorial and consecutive prime ratios gives p≤(1+o(1))log H as H tends to infinity, with bounded p harmless. If the prime window starts above p, it directly satisfies the avoidance bound. If it contains p itself, at most seven gaps can precede p when 8L≥p, because a whole period advances 8L in the original prime units. For sufficiently large p the preceding odd primorial already guarantees 8L≥p, and for bounded p there are only boundedly many positive odd primes up to p. Thus the possible exception p itself adds at most an absolute constant. A window entirely below p is bounded by the same argument. This gives the claimed logarithmic ceiling at arbitrary starting height.

The phase-zero and phase-one descriptions differ from keeping only a total: it is the separation of the specifically marked pair (1,5) that forbids a longer circular gap. The [rooted-cycle observation dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) is the relevant distinction between a cycle clock and its surviving marked observation.

```js
const mod=(a,p)=>(a%p+p)%p;
function hh(p,x,a){
 const b=mod(1-2*x-2*a,p),g=[x,x+b,x+a+b,x+a,x+2*a,x+2*a+b,x+a+b,x+a], k=Array.from({length:p},(_,i)=>i).find(i=>4*i%p===1);
 let z=0;return g.map((h,i)=>{const f=8*mod(-z*k,p)+i;z=mod(z+h,p);return f;});
}
function test(p){let max=-1,out=[];for(let x=0;x<p;x++)for(let a=0;a<p;a++){
 const f=hh(p,x,a).sort((a,b)=>a-b),G=Math.max(...f.map((g,i)=>(f[i+1]??f[0]+8*p)-g));
 if(G>max){max=G;out=[];} if(G===max)out.push([x,a,f]);
}return [p,max,max/p,out.slice(0,2),out.length];}
for(const [p,G] of [[3,11],[5,17],[7,27],[11,44],[13,52],[17,68],[19,76],[23,92],[29,116],[31,124],[103,412]]){
 if(test(p)[1]!==G)throw Error('gap '+p);
 for(let x=0;x<p;x++)for(let a=0;a<p;a++){
  const f=hh(p,x,a);
  if(mod(f[5]-f[1],8*p)!==4*p)throw Error('antipodes');
 }
}
```
