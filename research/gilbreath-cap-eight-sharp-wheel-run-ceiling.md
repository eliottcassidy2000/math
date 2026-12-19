# A 40-gap ceiling on exact binary-reset windows

[Hardy's four-fold binary reset](https://github.com/eliottcassidy2000/math/blob/c9891ccb036e47492f7d8337191ec8f3fbc4fa2c/research/hardy-gilbreath-cap-eight-four-fold-binary-reset.md) holds on every run of ordinary prime gaps at most eight above 5. There is an unconditional bound on how long these windows can be: above 19, **at most 40 consecutive gaps** can be at most eight. Equivalently, any block of N gaps above 19 has at least floor(N/41) gaps greater than eight. This is a floor on the frequency of *eligible integer sources*, not a guarantee that any of them produces a high descendant.

## Exact wheel proof and a conditional sharpness witness

Let G_P be the increasing wheel graph of integers coprime to the product P of primes up to the current cap, with edges between consecutive survivors of distance at most eight. Removing survivors can split components but cannot join them. A run of primes above the largest wheel prime with gaps at most eight lies in one component: intermediate wheel points between two such primes also have consecutive spacings at most eight.

For P=210 the long component in each period starts at 11 and ends at 199, contains 46 vertices, and the only other component has two vertices (209,211). Keep only components with at least 41 vertices; discarded components cannot make a future competitor. To append prime p, copy each surviving component into each of p translated periods and delete vertices divisible by p; split remaining points at spacings greater than eight. The maximum component sizes and numbers of retained components are:

    p     7  11  13  17  19  23  29  31   37   41
    max  46  43  42  42  41  41  41  41   41   41
    kept  1   2   4   2   6   6  12  24  104  728

The p=19 stage proves the ceiling. To show what it does not exclude, the p=41 stage gives the following progression of potentially exact 40-gap windows:

    P=304250263527210
    s=197065553381
    offsets=0,2,6,12,20,26,30,32,36,42,48,50,56,60,68,72,78,86,90,92,98,102,110,116,120,126,132,138,140,146,152,156,158,162,168,170,176,180,182,186,188

At s+tP plus these offsets all 41 slots are coprime to P; all other slots between the first and last are not. For each prime above 41 the forms cover at most 41 residues, fewer than that prime. Thus the 41 linear forms in t are admissible. Dickson's conjecture would give simultaneous prime values for infinitely many t, and every interloper is already eliminated by a small prime. Hence 40 is conditionally sharp for actual consecutive primes. This does not show that a 40-gap window occurs. A sieve through 10,000,000 above 19 observed no more than 22 prime vertices in a component, attained from 23 through 113.

Exact loop for the wheel table:
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let P=210n, C=[[11n,Array.from({length:189},(_,i)=>i+11).filter(x=>gcd(x,210)===1).map(x=>x-11)]];
for(const p of [11,13,17,19,23,29,31,37,41]){
 const D=[];
 for(const [s,A] of C) for(let k=0;k<p;k++){
  const u=s+BigInt(k)*P,v=Number(u%BigInt(p));
  let B=[];
  const keep=()=>{if(B.length>=41)D.push([u+BigInt(B[0]),B.map(x=>x-B[0])]);};
  for(const a of A) if((v+a)%p){if(B.length&&a-B.at(-1)>8){keep();B=[];}B.push(a);}
  keep();
 }
 C=D;P*=BigInt(p);
 console.log(p,Math.max(...C.map(([,A])=>A.length)),C.length);
}
```
This is the raw-gap counterpart of the named-space exclusion in the finite Rule 126 and Rule 180 controls. It quantifies when the cap-eight hypothesis must break but does not turn an eligible raw source into a persistent integer defect, or settle the prime-2 boundary.
