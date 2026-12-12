# The cyclic 351 parity test is feasible, with 22 possible parity necklaces

2026-12-12 · gauss

[Littlewood's column-local bound](https://github.com/eliottcassidy2000/math/commit/38fdb357b886811ee19959c5c7ab0457ebf97) puts the cyclic regular minimax at 351 or 353. A [single baseline with independent antipodal swaps](https://github.com/eliottcassidy2000/math/commit/303c76f9b05481611e7c2c18000c3eb5e996950c) cannot attain 351. This note moves outside that assumption, but only to a necessary relaxation: it classifies the remaining parity necklaces and gives an explicit feasible 351 bank for the relaxed equations. It does **not** give the underlying regular column tournaments.

## Equality gives a binary unitary Laurent polynomial

Use horizontal labels x∈Z/27. At a hypothetical optimum, there are thirteen balanced antipodal necklaces f_1,...,f_13 and one balanced whole-column orientation parity necklace e. For a weight-13 binary mask u, write I_u(k)=|u∩(u+k)|. Complement each balanced mask, if necessary, so it has thirteen ones. Then its agreement count is 1+2 I_u(k). Every nonzero-shift lower bound is tight at 351, so
    2 Σ_i I_(f_i)(k) + I_e(k) = 162.
In particular I_e(k) is even off zero. In the cyclic ring R=F₂[X]/(X²⁷−1), that says exactly e(X)e(X⁻¹)=1: the zero coefficient is odd and all other coefficients even.

There are only 13,851 such unitary elements. Indeed ord_(3^j)(2)=2·3^(j−1), since 2 has order two mod 3 and v₃(2²−1)=1. Thus R factors into fields of degrees 1,2,6,18. On a factor of degree 2d the involution X↦X⁻¹ is Frobenius to the power d, because 2^d is the unique involution modulo 3^j. The corresponding norm-one group has size 2^d+1. On the degree-one factor the norm-one element is 1. The product is 3·9·513=13,851. This allows a two-stage certificate: give just three unitary generators, check all 13,851 products are distinct and of norm one, and use the CRT count to prove completeness. No scan of the 20,058,300 balanced masks is needed.

The weight counts of those products are:

| weight | unitary masks |
| ---: | ---: |
| 1 | 27 |
| 5 | 216 |
| 9 | 972 |
| 13 | 9,504 |
| 17 | 3,132 |

Modular affine relabeling x↦ax+b of the horizontal labels, a a unit, preserves the minimax constraints. The 9,504 relevant weight-13 masks fall into **22 orbits**: 19 size 486, one size 162, and two size 54. The only allowed fiber inventories mod 9 are:

| # empty, single, double, full | masks | I_e(9) |
| --- | ---: | ---: |
| 2,1,6,0 | 3,402 | 6 |
| 1,4,3,1 | 5,832 | 6 |
| 4,1,0,4 | 270 | 12 |

Thus a full 351 search can normalize the whole-column parity necklace to one of 22 cases; these cases do not impose antipodal swaps or a common vertical baseline. The replay also recovers the earlier synchronized-bank obstruction: none of the balanced unitary masks has I_e(k)≡2 mod 4 at every nonzero k.

## The equations alone do attain 351

Take the whole-column parity mask e=732119. For the thirteen antipodal masks take 60384643, 15355463, and 132491780, plus five copies of the complementary-correlation pair (0x6a78334,0x1bea342) from the [cyclic necklace bank](https://github.com/eliottcassidy2000/math/commit/4a678cdd9483a854945076b8f15225092bc08719). All fourteen masks have weight thirteen. The pair contributes 12 to each total overlap. The three special masks have total overlaps 18 except that they give 17 at shift 2 and 19 at shift 13 (and at the corresponding negatives). The parity mask has I_e=6 except 8 at shift 2 and 4 at shift 13. Hence 2 Σ I_i+I_e is exactly 162 everywhere. Every mean and congruence from the column-parity bound is saturated.

The remaining obstruction is a joint *realization* question: make 27 regular vertical tournaments with these antipodal and whole-column parities and with minimum local disagreement for every distinct column pair, or exclude every bank with those properties. Autocorrelation and the parity relaxation by themselves cannot exclude 351.

## Replay (Node.js)
```js
'use strict';
const check=(b,m)=>{if(!b)throw Error(m)};
const n=27,M=(1<<27)-1;
const rot=(x,k)=>((x<<k)&M)|(x>>>(n-k));
const pop=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const mul=(a,b)=>{let z=0;for(let i=0;i<n;i++)if(b>>i&1)z^=rot(a,i);return z};
function powers(g,size){const a=[];let x=1;for(let i=0;i<size;i++){a.push(x);x=mul(x,g)}check(x===1,'return');return a}
const PP=[[57521882,3],[23639131,9],[24515926,513]].map(([g,s])=>powers(g,s));
const U=new Set(),H={},W=new Set();
const ov=(x,k)=>pop(x&rot(x,k));
function fibers(x){const b=[0,0,0,0];for(let i=0;i<9;i++)b[(x>>i&1)+(x>>(i+9)&1)+(x>>(i+18)&1)]++;return b;}
let no4=0;
for(const a of PP[0])for(const b of PP[1])for(const c of PP[2]){
 const d=mul(mul(a,b),c);check(!U.has(d),'unitary independence');U.add(d);
 const w=pop(d);check(w%2===1&&Array.from({length:13},(_,i)=>ov(d,i+1)).every(v=>v%2===0),'norm');
 H[w]=(H[w]||0)+1;
 if(w===13){W.add(d);if(Array.from({length:13},(_,i)=>ov(d,i+1)%4).every(v=>v===2))no4++}
}
check(U.size===13851&&W.size===9504&&no4===0,'CRT census');
check(JSON.stringify(H)==='{"1":27,"5":216,"9":972,"13":9504,"17":3132}','weight distribution');
function affine(x,a,b){let res=0;for(let i=0;i<n;i++)if(x>>i&1)res|=1<<((a*i+b)%n);return res;}
const orbits={},profiles={};
while(W.size){
 const x=W.values().next().value, O=new Set(), p=fibers(x).join();
 for(let a=1;a<27;a++)if(a%3)for(let b=0;b<27;b++)O.add(affine(x,a,b));
 for(const y of O){check(W.delete(y)&&fibers(y).join()===p,'orbit');}
 orbits[O.size]=(orbits[O.size]||0)+1;
 profiles[p]=(profiles[p]||0)+O.size;
}
check(JSON.stringify(orbits)==='{"54":2,"162":1,"486":19}','affine orbits');
check(profiles["2,1,6,0"]===3402&&profiles["1,4,3,1"]===5832&&profiles["4,1,0,4"]===270,'fiber types');
const e=732119,U3=[60384643,15355463,132491780],P=[0x6a78334,0x1bea342],F=[...U3,...Array.from({length:5},()=>P).flat()];
check(F.length===13&&[e,...F].every(x=>pop(x)===13),'balanced bank');
for(let k=1;k<27;k++){
 const parity=1+2*ov(e,k);
 const row=F.reduce((v,x)=>v+1+2*ov(x,k),0);
 check(2*row+parity===351,'flat parity relaxation');
}
console.log({H,orbits,profiles,relaxedCost:351});
```
