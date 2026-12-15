# A mixed signed rail has an odd root triangle at Ogg prime 11

In the [affine signed-rail chart](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/research/fermat-mixed-signed-table-rails-affine-crt-cylinders.md), let 4h_(i+1)=3h_i+(ε_i−ε_(i+1))/2 and use the full square test f(h)=1+2Mh−h² from the [offset sieve](https://github.com/eliottcassidy2000/math/blob/4eddda5375d4a48eedb312faa3fa6fa26fc236c4/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md). This is distinct from imposing a common sign for the separate equation x²=2ε.

**FINITE-EXACT obstruction.** At the actual rung M=16, take the seven marks +−−++−−. The integral rail itself has a nonempty starting cylinder, h_0≡2949 mod 4096. Nevertheless **already the three full square tests at phases 0,3,6 have no simultaneous integer solution**. The obstruction is at 11²; every pair of the selected tests separately admits a starting residue mod 11 (even a nonzero-square pair, as seen below).

## The three-edge certificate

Express all three polynomials in h_0 modulo 11 using the prescribed affine steps (4 is invertible). The root pairs are
```
phase 0: {3,7},    phase 3: {3,9},    phase 6: {7,9}.
```
Every root occurs exactly twice, but the leading coefficient of each quadratic is minus a square. Their product is therefore **minus a square polynomial**. Since −1 is a nonsquare mod 11, a simultaneous square residue must be at 3,7, or 9. At these inputs the phase (0,3,6) values are respectively (0,0,3), (0,6,0), (10,0,0). Only h_0≡3 remains when a zero test is allowed. Mod 121 its phase-0 zero must lift to 102, whereas its phase-3 zero must lift to 36. Both are necessary: a square divisible by 11 must be divisible by 121. No common lift exists.

For the nonzero-square pair checks each of the three phase pairs admits a nonzero-square witness modulo 11; the replay checks the pair-existence claim independently of the certificate. These are local nonzero-square witnesses, so each pair lifts by Hensel at 11.

## Why the centered fixed-sign rail cannot produce this failure

The [fixed-dilation square sieve](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/research/fermat-marked-multi-step-rail-square-sieve.md) uses root edges from α/s^i to β/s^i for s=3/4 and αβ=−1. When the roots split and ℓ≡3 mod 4, the common ratio β/α=−1/α² has odd quadratic character (value −1), so every edge joins opposite quadratic-character classes and every cycle is even. The same conclusion about the absence of an odd cycle holds for nonsplit roots in characteristic ℓ≡3 mod 4: any overlap requires β/α∈F_ℓ, and conjugation then inverts that ratio, forcing it to be −1 for distinct roots, an even-order step. These statements exclude the repeated-root, bad-denominator cases. The mixed affine shifts genuinely break this bipartite incidence constraint; merely iterating the centered 3/4 slope cannot reproduce the triangle at 11. The prime number 11 is the same label as in the [Petersen/Ogg torsion atlas](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md), but its role here is a local quadratic-character obstruction, not reduction of the level-11 curve or a statement about Ogg membership.

```js
const E=[1,-1,-1,1,1,-1,-1], I=[0,3,6];
const md=(x,p)=>(x%p+p)%p;
function values(x,p){
 const u=p===11?3:91,R=[];
 for(let i=0;i<E.length;i++){
  R.push(md(1+32*x-x*x,p));
  if(i+1<E.length)x=md(u*(3*x+(E[i]-E[i+1])/2),p);
 }
 return R;
}
function roots(p,i){return Array.from({length:p},(_,h)=>h).filter(h=>!values(h,p)[i]);}
if(I.map(i=>roots(11,i).join()).join('|')!=='3,7|3,9|7,9')throw Error('triangle');
if(I.map(i=>roots(121,i).join()).join('|')!=='51,102|9,36|42,106')throw Error('lifts');
function sq(p){return new Set(Array.from({length:p},(_,x)=>x*x%p));}
for(const p of [11,121]){
 const S=sq(p), A=Array.from({length:p},(_,h)=>h).filter(h=>I.every(i=>S.has(values(h,p)[i])));
 if(A.join()!==(p===11?'3':''))throw Error('simultaneous');
}
for(const [i,j] of [[0,3],[0,6],[3,6]]){
 const S=sq(11);S.delete(0);
 if(!Array.from({length:11},(_,h)=>values(h,11)).some(v=>S.has(v[i])&&S.has(v[j])))
  throw Error('pair');
}
const G=[];
for(let h=0;h<4096;h++){
 let x=h,k=0;
 while(k<6){
  const a=3*x+(E[k]-E[k+1])/2;if(a%4)break;
  x=a/4;k++;
 }
 if(k===6)G.push(h);
}
if(G.join()!=='2949')throw Error('guard');
```
