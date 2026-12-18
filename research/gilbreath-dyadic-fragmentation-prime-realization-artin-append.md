# Prime realization of the extremal dyadic Gilbreath aperture

The [last-reflection fragmentation bound](https://github.com/eliottcassidy2000/abstract-structures/blob/5a616d83bda9cf663e82ab656226cf69a170d82c/abstract-concepts/gilbreath-last-reflection-superlevels-sharp-aperture-fragmentation.md) is sharp on the driver (4·2^(d−1),...,4). This note realizes that driver on a geometric prime-window pattern and computes the exact prime wheel for one more append. It does **not** assert any failure of the leading Gilbreath wall.

## Geometric inverse and prime wheel (proved)

Fix d≥1. The full gap list G_t=8·3^(d−1−t)·2^t, 0≤t<d, has right half-gap diagonal (4·2^(d−1),...,4). In fact its half-gaps decrease by ratio 2/3, so on every shorter row the differences are left minus right, dividing matching left entries by 3 at each step; the rightmost height is divided by 2 from row to row. The offset after t gaps is

    E_t = 8(3^d − 3^(d−t)·2^t),   0≤t≤d.

This is the telescoping form of the inverse Pascal construction. If p≥5, normalize about 8·3^d. The offsets are a translated and scaled initial segment of the multiplicative orbit of 2/3, all in the complement of the center. At p=3 the offsets lie in exactly two residue classes, and at p=2 they are all even. The unscaled pattern is therefore admissible at every prime.

Put A=4·2^d. After appending a label at full gap 2h, the enlarged pattern is inadmissible exactly under either of these circumstances:
1. h≡−A mod 3;
2. some prime 5≤p≤d+2 has ord_p(2/3)=p−1 and h≡A mod p.

Indeed, at p≥5 the single new offset can block admissibility only if the old offsets already occupy p−1 classes. That happens iff the orbit is primitive and the segment has at least p−1 terms. The only missing class is the center; reaching it requires E_d+2h≡8·3^d. At p=3 the old offsets are 0 and −2A, and the new offset is −2A+2h. This is an exact finite **Artin-type** read, not an assumption about the density or infinitude of such primes.

## What is realized on primes

- **Unconditional, with a free common scale and skips allowed.** The linear forms q+L E_t have distinct slopes in the variables q,L, so the system is of finite complexity. Its local factors are positive (take q≡1,L≡0 mod p for each p), and all forms are positive with q,L in a positive box. The [Green–Tao asymptotic for finite-complexity forms](https://annals.math.princeton.edu/2010/171-3/p08), completed by the [Green–Tao–Ziegler inverse theorem](https://annals.math.princeton.edu/2012/176-2/p11), supplies such prime-labelled windows for every d. Their scale-L right driver is L times the original; on its integer aperture it still has exactly 2^(d−1) bad runs. The good runs are the three integers centered on odd multiples of 4L.
- **Conditional, unscaled and consecutive.** Dickson's conjecture gives such a window at every d. For any positive append h passing the exact wheel above it gives the window *with that appended prime as its next prime*, separately for each h. First prescribe a distinct prime larger than the span to divide each skipped odd offset of the translated pattern. These primes do not divide any intended label after the congruences are imposed; elsewhere the affine progression runs through all residues except parity, which is fixed to odd. The resulting endpoint forms are admissible. This is a finite CRT guard, not an unconditional consecutive-prime construction.
- **Conditional, every prescribed safe-center or bad-run sample.** If an unscaled append is excluded, scale all the offsets including its gap by the product of the primes up to d+2. No such prime can block, and a larger prime cannot be covered by the d+2 points. The preceding CRT argument then realizes the scaled requested append as the next prime under Dickson. A safe center has exact height zero and stays safe after scaling; a bad point stays bad. This realizes the alternatives on separate translated windows, not multiple next primes from one prefix.

The prime window starts at an odd prime, not at 2. Its terminal half-height is the actual deepest half-gap-window value, not the leading apex. The artificial final comparison to 1 is simply the aperture observer used to count fragmentation. Thus even a realized bad run here is not a Gilbreath counterexample.

## Exact finite check

Through 25,000,000, there are 3,276 consecutive windows with gaps proportional by a positive integer scale to (24,16), and none of depth 3–6 for the displayed geometric family. In the unscaled depth-two pattern, the allowed positive append half-gaps inside its aperture [1,13] are precisely 1,3,4,6,7,9,10,12,13. Every one is realized by an actual next prime in this scan. For example, (17053,17077,17093,17099) has h=3 and terminal half-height 1, whereas (75109,75133,75149,75161) has h=6 and half-height 2.

```js
const N=25000000,C=new Uint8Array(N+1),P=[];
for(let p=2;p*p<=N;p++) if(!C[p]) for(let j=p*p;j<=N;j+=p) C[j]=1;
for(let j=2;j<=N;j++) if(!C[j]) P.push(j);
const counts=[], seen=new Set();
for(let d=2;d<=6;d++){
  const g=Array.from({length:d},(_,t)=>8*3**(d-1-t)*2**t);
  let n=0;
  for(let j=0;j+d<P.length;j++){
    const L=(P[j+1]-P[j])/g[0];
    if(!Number.isInteger(L)||L<1||!g.every((v,t)=>P[j+t+1]-P[j+t]===L*v)) continue;
    n++;
    if(d===2&&L===1&&j+3<P.length){const h=(P[j+3]-P[j+2])/2;if(h<=13) seen.add(h);}
  }
  counts.push(n);
}
if(counts.join()!=="3276,0,0,0,0"||[...seen].sort((a,b)=>a-b).join()!=="1,3,4,6,7,9,10,12,13")
  throw Error([counts,[...seen]]);
for(let d=1;d<=10;d++){
  const E=Array.from({length:d+1},(_,t)=>8*(3**d-3**(d-t)*2**t)), A=4*2**d;
  for(let p=2;p<=d+2;p++) if(!C[p]){
    let root=false;
    if(p>=5){
      const inv=Array.from({length:p},(_,x)=>x).find(x=>3*x%p===1), r=2*inv%p;
      let k=1,x=r;while(x!==1){x=x*r%p;k++;} root=(k===p-1&&d+1>=k);
    }
    for(let h=1;h<=A-3;h++){
      const blocked=p===3?(h+A)%p===0:root&&(h-A)%p===0;
      if(blocked!==(new Set([...E,E[d]+2*h].map(s=>s%p)).size===p)) throw Error([d,p,h]);
    }
  }
}
```
