# Full phase coverage and gap gcd two force the mass ideal

Let R be any commutative coefficient ring, with p-periodic masses m_j. Write x_0=0, x_1=1, x_(j+1)=(2−λm_j)x_j−x_(j−1) in R[λ]. Include 0 and the right endpoint in the mark bank. Suppose **every phase modulo p is marked**, and let g>0 be the gcd of the repeat gaps measured in periods, as in [mixed-phase compression](https://github.com/eliottcassidy2000/math/blob/62e48b632317004453aa213d0bed2028979b681b/research/cauchy-tournament-clock-mixed-phase-dark-pole-compression.md).

When g=2, the mark ideal is exactly
```
R[λ]                                  if p is even or any mark is odd;
(2−λm_1, …, 2−λm_p)                   otherwise.
```
In particular over the reals with positive masses, a dark pole in this case exists only for odd p, all marks even and all p masses identical. It then equals 2/m_1. This extends the three-phase obstruction to every period, and states the full congruence test even in characteristic two, rather than identifying just the reduced real vanishing set.

## All phases force the oscillation polynomial into the ideal

Let I be the original mark ideal and work modulo it. Every state (x_a,x_(a+1)) is unimodular, because the recurrence transports (0,1) by determinant-one matrices. Let D be the determinant of the state at a and the state at a+p; it is independent of a, since the two states evolve by the same recurrence. Write τ for the common trace of the period matrices and S_h for the Chebyshev recurrence S_0=0, S_1=1, S_(h+1)=τS_h−S_(h−1).

If a and a+hp are marked, their determinant is zero. Cayley–Hamilton expresses it as S_h(τ)D. The polynomials of all positive gap indices generate (S_g) over the integers: modulo S_v, the companion matrix's v-th power is −S_(v−1) times the identity with scalar a unit by the determinant. This reduces S_u to a unit times S_(u−v), and Euclid finishes. Consequently S_g(τ)D=0.

At a phase representative a, x_a=0 and x_(a+1) is a unit. The last identity then implies S_g(τ)x_(a+p)=0. The period recurrence propagates annihilation from a and a+p to every position in that phase, backward as well as forward. All phases occur, so it reaches x_1=1 and proves S_g(τ)=0 modulo I. This argument needs no reducedness or eigenvector choices.

## Gcd two: alternating zeros or the unit ideal

Here S_2(τ)=τ. The period transfer squared is −Id modulo I. Thus every mark forces its entire residue modulo 2p to vanish. The zero residues include at least p distinct sites on the 2p-cycle. If any two are adjacent, unimodularity implies 1 belongs to I. Otherwise they form a maximum independent set on an even cycle, and the only such sets alternate. Since 0 is marked, all even residues vanish. If p is even, these cannot hit all p phases, and if any mark is odd the same contradiction occurs.

When p is odd and all marks are even, the odd state coordinate is a unit wherever its neighboring even coordinate vanishes. The recurrence at every odd index now forces 2−λm_j=0. Odd indices cover all p mass classes, giving containment of the proposed coefficient ideal in I. In the other direction those coefficient equations make the recurrence x_(j+1)=−x_(j−1), so all even marks vanish. Hence the ideals are equal.

The comparison with [the ideal-preserving synthetic mark](https://github.com/eliottcassidy2000/math/blob/59d18c8a54561daf12bb14e405ed93fd0d72c401/research/littlewood-tournament-clock-one-synthetic-phase-zero-mark.md) is exact: the synthetic check can be dropped for this classification because every surviving mark ideal is explicitly computed. No reconstruction of a global shtuka is asserted.

## Modular replay

Tests 430,560 evaluations, including composite moduli and characteristic two, with 4,812 common-zero hits.
```js
let seed=5573;
const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;};
const gcd=(x,y)=>y?gcd(y,x%y):x;
let tests=0,hits=0;
for(let p=1;p<=9;p++)for(let q=2;q<=24;q++)for(let k=0;k<160;k++){
 const mod=x=>(x%q+q)%q, m=Array.from({length:p},()=>rnd(q)),a=[0];
 const even=(p&1)&&k%3===0;if(k%5===0)m.fill(m[0]);
 for(let j=1;j<p;j++){let t=j+p*rnd(6);if(even&&t%2)t+=p;a.push(t);}
 const S=new Set(a);let g=0;
 for(let j=0;j<p;j++)if(rnd(2)||j===p-1){const h=2+rnd(5)*2;
  S.add(a[j]+h*p);g=gcd(g,h);}
 if(g!==2)S.add(2*p);
 const max=Math.max(...S),evenOnly=[...S].every(s=>s%2===0);
 for(let x=0;x<q;x++){
  let u=0,v=1,pass=true;
  for(let j=1;j<=max;j++){if(S.has(j)&&v!==0){pass=false;break;}
   [u,v]=[v,mod((2-x*m[(j-1)%p])*v-u)];
  }
  const expected=(p&1)&&evenOnly&&m.every(s=>mod(2-x*s)===0);
  if(pass!==Boolean(expected))throw Error(JSON.stringify({p,q,m,x,S:[...S]}));
  tests++;hits+=+pass;
 }
}
console.log({tests,hits});
```
