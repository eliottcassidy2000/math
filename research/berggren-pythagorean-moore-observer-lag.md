# The Berggren orbit moves before its Pythagorean Moore readout

On the complementary Berggren chart, a parameter of 3-adic valuation s starts to move at modulus 3^(2s+1), but its signed Pythagorean jump on the folded Moore clock first moves at **3^(3s+1)**. At modulus 27, the Berggren rail already has 3-cycles while this Pythagorean read is still constant. At modulus 81, a 9-cycle projects three-to-one onto the elliptic 3-torsion-coset cycle.

This compares [Hadamard's all-depth complementary-chart cycle law](https://github.com/eliottcassidy2000/math/commit/7a319832f8dfa757e392d13a91759ebcbcdd9da9) with the [Pythagorean jump law](https://github.com/eliottcassidy2000/math/blob/0ebadd95aac5b87376a61e3b18d3eb02e2c54663/research/collatz-moore-clock-pythagorean-jump-law.md). It is a projection with an exact loss, not a conjugacy between the two clocks.

## One extra valuation factor

Take a nonzero parameter y with s=v₃(y)≥1. The complementary Berggren step is g(y)=y/(1+2y), with g^t(y)=y/(1+2ty). The Pythagorean hypotenuse-to-unit-leg ratio is R(y)=(1+y²)/(1−y²). Let J_h(y) be its clockwise jump on the mod-3^h Moore clock: in formulas, 4^J_h(y)=R(y)² mod 3^h and J_h(y) is defined mod 3^(h−1).

For any nonzero integer t, put z=g^t(y). The denominator 1+2ty is a unit, so

    v₃(z−y) = 2s+v₃(t),         v₃(z+y) = s.

Both denominators in R are units. Subtracting R(y) from R(z) gives 2(z²−y²)/((1−z²)(1−y²)), whose valuation is exactly 3s+v₃(t). Squaring the ratio R(z)/R(y) does not change that valuation, because R(z)/R(y)≡1 mod 3. Comparison with v₃(4^d−1)=1+v₃(d) gives

    v₃(J_h(z)−J_h(y)), truncated at h−1
      = min(h−1, 3s−1+v₃(t)).

This also compares any two points on the same Berggren orbit, by starting at the earlier point (valuation remains s). Hence the Berggren period at precision h is 3^max(0,h−2s), the period of its J_h-word is 3^max(0,h−3s), and the latter runs through **all** positions congruent to J_h(y) modulo 3^min(h−1,3s−1). Indeed distinct positions before the first return are distinct by the valuation formula and there are exactly enough of them to fill that congruence class. Once both clocks move, every observed position has exactly 3^s preimages in its marked Berggren orbit.

## Why the sign mark matters

At the first moving precision of J, write y=3^s u. Expansion of the squared ratio gives R(z)²/R(y)² ≡ 1−16ty³ mod 3^(3s+1), and therefore

    (J(z)−J(y))/3^(3s−1) ≡ −t u³ mod 3.

This is an oriented digit; the two unit signs give opposite 3-cycles. In fact J_h(−y)=J_h(y), but g^t(−y)=−g^(−t)(y), so opposite starting parameters have identical initial readouts and exactly reversed observed walks. There is no single unsigned successor on J-values that represents both of these marked moves when the read is nonconstant.

For y=3, modulus 27 reads the constant 3 while the parameter itself cycles. Modulo 81 the observed word is **21→12→3→21**. In the [cyclic elliptic realization](https://github.com/eliottcassidy2000/math/blob/0ebadd95aac5b87376a61e3b18d3eb02e2c54663/research/collatz-moore-clock-pythagorean-jump-law.md), this is the coset 3P+E(F₂₇)[3] with translation by −9P; the negative initial parameter gives the same coset with translation by +9P. This is a marked multiplication-table comparison, not an explanation of the forward Collatz excursion.

## Replay

The replay tests all times in the actual complementary orbit at precisions 2 through 6, for every nonzero parameter divisible by 3.

```js
function check(){
 const mod=(x,m)=>(x%m+m)%m;
 function v(x){if(!x)return Infinity;let a=0;while(x%3===0){a++;x/=3;}return a;}
 let pairs=0,walks=[];
 for(let h=2;h<=6;h++){
  const m=3**h,N=m/3,Z=new Map;let r=1;
  for(let a=0;a<N;a++,r=4*r%m)Z.set(r,a);
  const inv=Array(m).fill(0);inv[1]=1;
  // Invert each unit by Euler's theorem (works for prime-power moduli).
  function pow(a,b){let z=1;while(b){if(b&1)z=z*a%m;a=a*a%m;b>>=1;}return z;}
  for(let a=2;a<m;a++)if(a%3)inv[a]=pow(a,2*N-1);
  function J(y){
   const t=(1+y*y)*inv[mod(1-y*y,m)]%m;
   return Z.get(t*t%m);
  }
  for(let y=3;y<m;y+=3){
   const s=v(y),A=J(y),P=3**Math.max(0,h-2*s),Q=3**Math.max(0,h-3*s);
   if(Q===Infinity||P===Infinity)throw Error("bad period");
   if(y===3&&[3,4,5].includes(h)){
    walks.push([m,Array.from({length:Q},(_,t)=>J(y*inv[mod(1+2*t*y,m)]%m))]);
   }
   for(let t=0;t<P;t++){
    const z=y*inv[mod(1+2*t*y,m)]%m;
    const D=mod(J(z)-A,N), target=Math.min(h-1,3*s-1+v(t));
    if(Math.min(h-1,v(D))!==target)throw Error(JSON.stringify({m,y,t,D,target}));
    if(h>3*s&&mod(D/3**(3*s-1)+t*(y/3**s)**3,3)!==0)throw Error("signed leading digit");
    pairs++;
   }
  }
 }
 if(JSON.stringify(walks.slice(0,2))!=="[[27,[3]],[81,[21,12,3]]]")throw Error("walk");
 return {pairs,walks};
}
console.log(check());
```
