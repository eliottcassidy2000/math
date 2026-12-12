# Beyond 27, all six elliptic addition phases are usually visible

[Shannon's 27-point packet table](./shannon_paley27_elliptic_block_doubling_and_phase_addition_20261212.md) needs only two bits for any specified input pair even though its universal register has six states. At every odd extension m≥5, starting at F_243, the worst specified-pair budget rises to **three bits**. There is an exact small exceptional set: for two pure odd-subgroup inputs with the second a generator, just **43** choices of the first coordinate have any phase collision, independent of m.

## The all-depth cyclic register

Let q=3^m with m odd, E:y²=x³−x, and M=(q+1)/4. Pairing x with −x gives |E(F_q)|=q+1. It has all its two-torsion rational. In the standard two-invariant-factor description, E(F_q)=C_a×C_b, a|b, the smaller invariant factor divides q−1 by the [Weil pairing](https://arxiv.org/abs/math/0110262) (the full E[a] is rational). Since it also divides q+1, that smaller factor is exactly 2. As M is odd, the odd subgroup is **cyclic of order M**, not just an unspecified odd abelian group.

The marked automorphism tau:(x,y)->(x+1,y) has order three and satisfies 1+tau+tau²=0 as an endomorphism: compose with the nonzero, hence surjective isogeny tau−1. Choosing a cyclic generator identifies tau on the odd subgroup with multiplication by u, with u²+u+1=0 mod M. The six-phase group there is V={±1,±u,±u²}. Modulo each prime dividing M, the six values are distinct (the prime is not 2 or 3 and u is a primitive order-three root). Consequently 1−v is a unit for every v≠1 in V.

## Exactly seven collision packets and a central point

Take x,y in the pure odd subgroup. The possible output packets are the V-orbits of x+v y for v∈V. For v≠w, these collide iff x+wy=t(x+vy) for some t∈V excluding 1, i.e.
```
x = [(t v − w)/(1−t)] y.
```
The universal ratio set is computed before reducing modulo M, in the Eisenstein rationals with u²+u+1=0. Clearing denominators by 6 produces **43** points: zero and the seven six-element V-orbits with representatives
```
in actual ratio coordinates:   1, 1/2, 2, (1+2u)/3, 1+2u, 2(u−1)/3, (u−1)/2.
```
This works even for nonunit y: there are at most 43 exceptions for each fixed nonzero y, since all exceptional x must lie in the image of the same 43 ratios under multiplication by y. If y has additive order d, the exceptional points belong to its cyclic subgroup and their count is exactly the size of the reduced ratio set modulo d. No inversion of y is necessary.

For a generator y, the seven orbit packets stay distinct for every M arising at m≥5. Indeed any collision among the 43 scaled Eisenstein points would require M to divide the integer norm of their nonzero difference. The largest such norm is 576; the replay checks that none is a multiple of 61 or 547, the sizes at m=5 or 7. The next size is already 4921. Thus reduction loses no distinct ratio and no distinct collision equation at these depths. The three ratio orbits represented by 1,(1+2u)/3,1+2u have two colliding pairs each; the other four have one each. Two distinct collisions cannot share an output pair in a triple, which would require at least three pairwise collisions. At zero all six fold onto one orbit.

Accordingly the exact distribution, for fixed generator y and x ranging over the M sites, is
```
possible output packets:  1   4   5   6
number of x coordinates:  1  18  24  M−43.
```
On F243, M=61 and u can be taken as 13 or 47, giving the same V. In coordinates with y=1, x=3 produces six packets with least nonnegative representatives 4,16,11,2,8,6. At larger odd extensions the number of full-six choices grows, rather than needing a fresh search. Since a prescribed pair can never have more than six outputs, the exact worst pair-specific budget is three binary bits from F243 onward. This resolves where the 27-point compression stops.

## Replay of the universal collision geometry

```js
const V=[[1,0],[0,1],[-1,-1],[-1,0],[0,-1],[1,1]];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
const sub=([a,b],[c,d])=>[a-c,b-d], conj=([a,b])=>[a-b,-b];
const norm=a=>mul(a,conj(a))[0], S=new Map();
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(const t of V.slice(1)){
 const z=sub([1,0],t), n=norm(z);
 const scaled=mul(sub(mul(t,V[i]),V[j]),conj(z)).map(v=>6*v/n);
 if(!scaled.every(Number.isInteger))throw Error('denominator');
 const k=scaled.join(); S.set(k,(S.get(k)??0)+1);
}
const check=(x)=>{if(!x)throw Error('collision census');};
check(S.size===43 && S.get('0,0')===15);
const reps=[[[6,0],2],[[3,0],1],[[12,0],1],[[2,4],2],[[6,12],2],[[-4,4],1],[[-3,3],1]];
const used=new Set(['0,0']);
for(const [z,c] of reps)for(const t of V){
 const k=mul(t,z).join();check(!used.has(k)&&S.get(k)===c);used.add(k);
}
check(used.size===43);
let max=0;const P=[...S.keys()].map(k=>k.split(',').map(Number));
for(let i=0;i<P.length;i++)for(let j=0;j<i;j++){
 const n=norm(sub(P[i],P[j]));max=Math.max(max,n);check(n%61!==0&&n%547!==0);
}
check(max===576);
```

Three archive routes: [the higher-exponent Belyi–Keller collision tower](https://github.com/eliottcassidy2000/math/blob/4cbd8f8cba9410cfb2650a139c36b778a8cca553/01-canon/theorems/THM-3576-higher-exponent-belyi-keller-collision-tower.md) suggested classifying exact collision loci; [the shifted icosahedral 7³ rail](https://github.com/eliottcassidy2000/math/commit/26c12bd18054a9102caef2b1a39567800c6ae2a3) suggested retaining the small denominator-cleared norm; [the directed Berggren branch character](https://github.com/eliottcassidy2000/math/commit/4950589d056a64f8807774cf7da893dcafcd63a0) suggested recording the relative phase, not just the number of its outcomes.
