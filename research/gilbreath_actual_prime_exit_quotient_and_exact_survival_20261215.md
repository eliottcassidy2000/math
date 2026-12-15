# At a real prime-panel exit, the quotient carries the comparison winner

An actual-prime test extending the [short monochromatic core](https://github.com/eliottcassidy2000/math/blob/ed038d60477570f9e139802b34feb366128a0802/research/gilbreath_near_logarithmic_modulus_prime_panels_20261215.md) and the [address/survival distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md). Keep the first exterior prime and the core on the **same** tape.

Let the core's half-gaps be positive multiples of M, and label the half-gap across its first exit by b; b is not divisible by M. Orient the core so that the exit is on the right. Let c_j be the rightmost height at depth j of the core *after dividing by M*. The adjoining edge is exactly h_0=b, h_(j+1)=|h_j−M c_j|. This holds through the entire available common depth. There are never ties: the core driver is a multiple of M and h_j is always congruent to ±b mod M.

## Exact comparison and exact survival threshold

Write h_j=M u_j+s_j with 0<s_j<M. If u_j≥c_j, the exterior wins, u_(j+1)=u_j−c_j and s_(j+1)=s_j. Otherwise the core wins, u_(j+1)=c_j−u_j−1 and s_(j+1)=M−s_j. Therefore the **entire winner word** is independent of b mod M within an open M-wide band; it is fixed by floor(b/M) and the core drivers. Equivalently the odd midpoint 2u_0+1 evolves under |x−2c_j|. Once the midpoint track is known, one reflection parity plus the original remainder gives the exact heights. For M=2 the remainder itself never changes; ordinary parity supplies none of the winner choices.

Let C be the maximum unscaled half-gap in the core and S_r=M Σ_(0≤j<r)c_j. All the core drivers are ≤C. The closed interval [0,C] is invariant under each fold. If the outcome h_r is >C, the tape never entered this interval and each step was ordinary subtraction of its own driver, giving the exact test
```
h_r > C  iff  b > C + S_r,
and then h_r = b − S_r.
```
Thus the sharp statistic for above-cap survival is the **exterior half-gap surplus over the full marked toll**, not just the first-exit congruence or the core span. A nonmultiple can cool at the first step and stay nonmultiple all the way; those objectives are distinct.

## Actual prime census

Sieve through 2,000,000. For each modulus 2M, take every maximal same-class run of at least five consecutive odd primes with both neighboring primes in the cutoff; score both exits. All counts use the maximal core's own cap C.

| M | Exits | b>C initially | Still >C after four folds | Still >C after all core folds |
|---:|---:|---:|---:|---:|
| 2 | 4802 | 651 | 92 | 88 |
| 3 | 4468 | 615 | 63 | 56 |
| 5 | 68 | 6 | 1 | 1 |
| 7 | 2 | 0 | 0 | 0 |

A closer matched example uses M=3. Core primes 54121, 54133, 54139, 54151, 54163 have left exterior prime 54101. Core primes 60497, 60509, 60521, 60527, 60539 have right exterior prime 60589. Oriented towards their own exits, both have the same complete core half-gap word (6,6,3,6) and normalized driver word (2,1,0,1). Both exits start above C=6 and have b≡1 mod 3. The actual tracks are 10→4→1→1→2 and 25→19→16→16→13. The same modular sign orbit can track the boundary, but it does not predict whether the core overtakes it.

The proved threshold suggests what to test analytically next: bound the joint frequency or spacing of **b>C+S_r** for actual consecutive prime exits, preferably with both sides and the full integer drivers attached. Neither tight interior packets nor an unconditional bound on the size of some nearby gap supplies this joint estimate. These finite data say nothing about where the prime-2 wall selects its ancestors.

```js
const X=2000000,Z=new Uint8Array(X+1),P=[];for(let i=2;i<=X;i++)if(!Z[i]){if(i>2)P.push(i);for(let j=i*i;j<=X;j+=i)Z[j]=1;}const res=[];for(const M of [2,3,5,7,11,13,17,19,25,27]){const N={M,panels:0,exits:0,high:0,survive4:0,surviveAll:0,loseOn4:0,firstReflection4:0,firstTie:0,byFour:[],disagree:null};const seen=new Map(),Q=2*M;for(let l=0;l<P.length;){let j=l+1;while(j<P.length&&P[j]%Q===P[l]%Q)j++;if(j-l>=5&&l>0&&j<P.length){N.panels++;const C=P.slice(l+1,j).map((v,i)=>(v-P[l+i])/2/M);for(const side of ["left","right"]){const raw=side==="right"?C:C.slice().reverse(),b=(side==="right"?P[j]-P[j-1]:P[l]-P[l-1])/2,f=b%M,B=Math.max(...raw)*M;if(!f)throw Error("not exit");let c=raw,terminal=[],h=b,S=0,track=[h],ref=0,q=Math.floor(b/M);for(let r=0;c.length;r++){const v=c.at(-1);terminal.push(v);S+=M*v;if(h<M*v&&!ref)ref=r+1;h=Math.abs(h-M*v);q=q>=v?q-v:v-q-1;if(q!==Math.floor(h/M)||(h>B)!==(b>B+S))throw Error("witness invariant");track.push(h);c=c.slice(1).map((x,i)=>Math.abs(x-c[i]));}
N.exits++;if(b>B)N.high++;if(track[4]>B)N.survive4++;if(track.at(-1)>B)N.surviveAll++;if(track[3]>B&&track[4]<=B)N.loseOn4++;if(ref&&ref<=4)N.firstReflection4++;
const k=[B,f,...terminal.slice(0,4)].join(), status=track[4]>B;let other=seen.get(k);const w={side,b,B,track:track.slice(0,5),terminal:terminal.slice(0,4),res:f,core:P.slice(l,j),outside:side==="right"?P[j]:P[l-1],status};if(other&&other.status!==status&&!N.disagree)N.disagree=[other,w];else if(!other)seen.set(k,w);
}}l=j;}res.push(N);}console.log(res);
```
