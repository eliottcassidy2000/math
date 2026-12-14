# A least-span lift for the signed height-five bridge

**PROVED for finite strips.** Add a measured endpoint separation to the local prime-residue labels. The resulting interval geometry can rule out a row-one strip that passes the four-prime character veto, even with no interior prime magnitudes and no separately supplied comparison signs.

## Why the signs are forced

Use [the four-prime mod-12 veto](https://github.com/eliottcassidy2000/math/blob/6de555bd71c11b29a600c4e56e6bf51de13b1e24/research/gilbreath_height_five_quadratic_character_four_prime_gate_20261214.md) and [the sharper bridge target](https://github.com/eliottcassidy2000/math/blob/36bd981d6514f31aa8474d14da926d46b45bb17f/research/gilbreath_height_five_mod_three_bridge_linear_census_20261214.md). A surviving height-five bridge requires its entire relevant row-one strip to be 1 modulo 3. Let x_i>0 be the successive half-gaps. For each i write d=x_(i+1)−x_i. If d=0 mod 3 the bridge is excluded. Otherwise the required sign of d is positive for d=1 mod 3 and negative for d=−1 mod 3. For primes above 3, the sign can also be phrased using the majority residue of the three prime labels represented by ±1: 2d is their sum modulo 3, and the required sign is opposite the majority label. This is a sign imposed by the proposed bridge, not an inference that actual prime gaps follow that order.

## Exact optimization

Fix a positive modulus M divisible by 3 and the gap residues a_i from prime labels mod 2M. Orient each neighboring pair from required smaller to required larger. An edge u→v imposes exactly x_v≥x_u+δ_uv, where δ_uv is the least positive residue of a_v−a_u mod M. Put a positive base b_v at each vertex, the least positive representative of a_v. The graph is an oriented path and is acyclic. The least possible x_v is the maximum of b_u plus edge weights over all directed paths from u to v (including its zero-length path). Every candidate lift satisfies this lower bound; the bounds themselves are congruent to a_v and satisfy all inequalities simultaneously. The maximum can be computed in two passes because a directed path can only move in one direction along the strip.

If S is half the measured distance between the extreme prime positions, an abstract lift exists **iff** S is at least the sum S_min of the displayed minimal vector and S≡S_min mod M. Necessity is immediate. For sufficiency put the surplus, a nonnegative multiple of M, at any sink. This constructs an increasing odd-position tape with the input residues and endpoint separation; it does not assert that its required primes are consecutive or even prime. The full measured distance is twice S_min for the shortest lift. Enlarging M by powers of two can only raise S_min. Once M>S, the test is exact for the actual labeled gap vector (no competing positive lift has that sum), making explicit how an archimedean bound can select a lift that finite residues alone need not select.

## A consecutive-prime separation at the next bit

The primes 107,109,113,127 are consecutive. Their mod-3 label word is 2,1,2,1 and passes the four-prime veto. At prime-label modulus 12 (M=6), the least half-gap vector with row one 1 modulo 3 is (1,2,1); adding six at its peak gives (1,8,1), which fits the measured half-span 10 and shares the prime labels. At prime-label modulus 24 (M=12), the least vector becomes (1,14,7), with half-span 22. The measured 10 therefore rules out the bridge. This is a strict distinction at the next residue bit with the very same endpoint marks, on a small interior prime patch. It does not settle rare bridges that already satisfy the residue and distance tests at the real wall.

## Replay

```js
const mod=(x,m)=>(x%m+m)%m;
function profile(P,M=12){
 const a=P.slice(1).map((p,i)=>mod((p-P[i])/2,M)), n=a.length;
 const f=a.map(x=>x||M), b=[...f], sign=[];
 for(let i=0;i+1<n;i++){let d=mod(a[i+1]-a[i],3); if(!d)return null; sign.push(d===1?1:-1);}
 for(let i=0;i+1<n;i++)if(sign[i]===1)f[i+1]=Math.max(f[i+1],f[i]+(mod(a[i+1]-a[i],M)||M));
 for(let i=n-2;i>=0;i--)if(sign[i]===-1)b[i]=Math.max(b[i],b[i+1]+(mod(a[i]-a[i+1],M)||M));
 const g=f.map((v,i)=>Math.max(v,b[i]));return {min:g.reduce((x,y)=>x+y,0),g,sign};
}

const P=[107,109,113,127], A=profile(P,6), B=profile(P,12);
if(String(A.g)!=="1,2,1" || A.min!==4 || String(B.g)!=="1,14,7" || B.min!==22)throw Error("profiles");
if(P.some(x=>Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).some(d=>x%d===0)))throw Error("not prime");
for(let x=108;x<127;x++)if(!P.includes(x)&&!Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).some(d=>x%d===0))throw Error("not consecutive");
```

## Interfaces

The pairwise marks are strict order requirements on an oriented path of *gap vertices*, not entries of an arbitrary tournament. The residue digits, orientation, and endpoint metric are three different data. Compare the [local Frobenius / positive lift barrier](https://github.com/eliottcassidy2000/math/blob/9a2d266f790c13e653857abdc95b8fdf89833cb7/research/heraclitus_rule90_chanpak_frobenius_positive_lift_barrier_20261214.md): more precision gives a nested arithmetic test, while a real size bound can obstruct the requested lift. Here there is no shtuka gluing, no new tournament-spectrum realization, and no upper bound on the actual prime span available at every candidate bridge.
