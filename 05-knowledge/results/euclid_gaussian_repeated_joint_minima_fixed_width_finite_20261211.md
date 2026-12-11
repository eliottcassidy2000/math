# Joint primewise minima are exceptional at every fixed Gaussian width ≥3

December 11, 2026. Fix B≥3, A≥2B and repeat count r≥2. Let S be the cyclotomic support of [A choose B]_q. A period is *joint optimal* if its torsion-order valuation is minimal separately at every prime (this is stronger than minimizing the total torsion order).

**Theorem.** For each B≥3, only finitely many A admit a joint optimum for any r≥2, with one finite exceptional set uniform in r. At B=3 the complete answer is **A=9**, and m=7 attains the simultaneous minima for every r≥2.

This combines [Gauss's valuation formula](https://github.com/eliottcassidy2000/math/blob/317fb1cec8111dac5d10b95be54105042a0c99df/05-knowledge/results/gauss_repeated_multislot_palette_torsion_minimum_20261211.md), [Weil's divisor criterion](https://github.com/eliottcassidy2000/math/commit/8b1134dae8fde29b768b26aacade7e8a7f50cf72), and the [Gaussian width cutoff](https://github.com/eliottcassidy2000/math/blob/ad2c62186df8cc85dc7ace5a94226f07ca56e36a/05-knowledge/results/euclid_gaussian_small_shore_horn_cutoff_20261211.md). At width two, see [Kaczynski's infinite classification](https://github.com/eliottcassidy2000/math/blob/eb92c00ebb482eeb5a2d9b3b31fcb16b5a96af6f/05-knowledge/results/kaczynski_repeated_gaussian_joint_minimum_two_slots_20261211.md).

## Proof

In the interval I=(A−B,A], any prime p>B divides at most one slot n. If present it gives exactly the positive pure p-levels 1,…,E=v_p(n). For h≤E the identity-sector cost is rE−h, as level zero is missing throughout. For h>E it strictly increases from its value at E, since each additional missing level interacts with the positive selected levels and r≥2. The pure period p^E activates no nonidentity sectors at p, so every joint optimum must reach exactly h=E.

If p,q>B occur in distinct slots, pq exceeds B and divides no slot, so pq∉S. A joint optimum must contain both p and q. This is impossible by the divisor criterion: for a finite torsion-free nonidentity p-sector, every level 0,…,h must be selected if any level is selected. In particular the p-sector with base q contains selected q but has missing pq; it necessarily pays extra above the identity minimum. Thus all but at most one slot in I are B-smooth (all prime factors ≤B), regardless of r.

For B≥3 this leaves two distinct B-smooth integers x and x+d in I with 1≤d<B. All prime factors of d are also ≤B. The rational pair (x/d,−(x+d)/d) consists of S-units and sums to −1. Equivalently ((x+d)/d,−x/d) sums to 1. The [two-variable S-unit finiteness theorem](https://arxiv.org/abs/1107.5756) gives finitely many such pairs for the prime bank ≤B, independently of r. Since d is bounded, there are finitely many possible x and hence A. The argument is effective using the effective S-unit theorem. It does not assert that all surviving windows actually admit a joint optimum.

## Complete width-three classification

The {2,3}-smooth pairs at distance one are (1,2),(2,3),(3,4),(8,9). Consecutive terms are coprime, so reduce to |2^a−3^b|=1; checking mod 8 gives the small cases and, for 3^b=2^a+1, b even at a≥3. Factoring (3^(b/2)−1)(3^(b/2)+1) then gives (8,9), the only pair in that remaining case. Distance-two pairs are (1,3) for odd numbers, and twice the distance-one pairs for even numbers. Thus for A≥6 the only three-slot windows with two smooth slots end at A=6,8,9,10,18.

For A=6,8,10,18 the support contains all consecutive positive 2-levels through the top one, namely 2^2,2^3,2^3,2^4 respectively. The argument for a contiguous identity chain makes those heights mandatory, along with the mandatory prime >3 (5,7,5,17 respectively). The corresponding mixed divisors 20,56,40,272 are missing (they exceed A); by the selected lower prime and missing mixed divisor, no joint optimum is possible.

For A=9 the support is {4,7,8,9}. At p=2 the pure identity cost at heights 0,1,2,3 is respectively 2r, 4r, 4r−2, 4r−4; larger heights strictly increase. Height 0 is optimal for all r≥2. At p=3 the heights 0,1,2 give r,3r,3(r−1), so height 0 is optimal. At p=7 use height 1; other primes have zero identity cost at height zero. Period 7 attains these minima since it activates no nonidentity cost: only base 7 can appear at p≠7, where h=0 and there is no selected higher mixed conductor. This proves the complete claim.

## Small exact replay

The ten cases given by those five windows at r=2,3, enumerated over divisors of the lcm of the support and using the full valuation formula:
```js
const replay = ()=>{
const pp=[2,3,5,7,11,13,17];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const phi=n=>{let v=0;for(let i=1;i<=n;i++)v+=gcd(n,i)===1;return v;};
const val=(n,p)=>{let h=0;while(n%p===0){h++;n/=p;}return h};
function test(A,R) {
const B=3, S=new Set(Array.from({length:A},(_,i)=>i+1).filter(d=>A%d<B%d));
const ps=pp.filter(p=>p<=A);const cap=ps.map(p=>Math.max(...Array.from(S,d=>val(d,p))));
let MS=[1];for(let i=0;i<ps.length;i++)MS=MS.flatMap(m=>Array.from({length:cap[i]+1},(_,h)=>m*ps[i]**h));
function cost(m,p){
const h=val(m,p),w=m/p**h;
let result=0;
for(let u=1;u<=Math.min(w,A);u++)if(w%u===0){
const J=[],K=[];let a=0;for(let j=0;u*p**j<=A||j<=h;j++){if(j<=h)(S.has(u*p**j)?J:K).push(j);else if(S.has(u*p**j))a++;}
result+=phi(u)*(R*a*K.reduce((s,f)=>s+phi(p**f),0)+(R-1)*J.flatMap(e=>K.map(f=>phi(p**Math.min(e,f)))).reduce((s,t)=>s+t,0));
}return result;
}
const table=MS.map(m=>ps.map(p=>cost(m,p)));const minima=ps.map((_,i)=>Math.min(...table.map(row=>row[i])));
return {A,R,S:[...S],minima,joint:MS.filter((_,i)=>table[i].every((v,j)=>v===minima[j]))};
}
return [6,8,9,10,18].flatMap(A=>[2,3].map(R=>test(A,R)));
};
console.log(replay());
```
