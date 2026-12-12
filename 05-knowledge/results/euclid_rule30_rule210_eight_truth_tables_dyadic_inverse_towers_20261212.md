# Eight nearly permutative rules, two periodic inverse laws

An elementary binary rule permutative in its left input has form

    F(x)_i=x_(i−1) XOR g(x_i,x_(i+1)).

Consider the eight tables g where the right input matters for exactly one choice of the middle bit. This family has eight truth tables for a specific, stated reason; it is not an identification with eight tournament tilings. Bit-complement conjugacy interchanges the two middle-bit rows of g and reverses their input order, while complementing just the output toggles all entries of g. The two operations partition the eight Wolfram numbers into

    {30,120,135,225},      {45,75,180,210}.

They preserve one-step fiber counts up to complementing output labels. Only conjugacy, not arbitrary output complement, is being used to compare inverse dynamics through many layers. The two representatives behave differently: [Rule 30 has no consecutive forced period doubles](https://github.com/eliottcassidy2000/math/blob/a6e445930e03604812227e3cddc254715500b3fe/05-knowledge/results/euclid_rule30_periodic_inverse_towers_reset_fork_wave_20261212.md), but Rule 210 has a sharp two-double burst and an exact long-term dyadic period law.

## Rule 210: alternating zeros expose an additive rule

Take g(a,b)=(1−a)b, the Wolfram Rule 210 table. On the four two-bit states, the right-to-left inverse maps are

    f0=(0,2,1,1),      f1=(2,0,3,3).

A 1 followed by either symbol collapses the possible states to at most two. Thus the cyclic pair argument from [the Rule 30 signed tiling dictionary](https://github.com/eliottcassidy2000/math/blob/fa5219b95dd43de475a06a5c0001e83ee49b6bfc/05-knowledge/results/euclid_rule30_ring_inverse_signed_tilings_exact_fibers_20261212.md) applies to mixed rows. The only nonconstant closed pair paths alternate between pairs 01 and 02 (state indices in each pair). A block b0 takes 01 to 02 and back to 01, with sign (−1)^b. The remaining closed pair path is an all-zero loop at pair 12. The all-zero return map has one fixed state and a 2-cycle.

Consequently every odd ring is bijective. On a ring of length 2m, a nonzero mixed output is exceptional exactly when all its ones lie on one parity class. Odd weight then gives no one-period predecessor, and even weight gives two. The zero row has three predecessors. Thus the labeled counts are exactly 2^m missing, 2^m−2 double, and one triple.

For the depth result, write a parity-aligned input as x_(2j)=0, x_(2j+1)=z_j. Direct substitution gives

    F(x)_(2j+1)=0,      F(x)_(2j)=z_j XOR z_(j−1).

A shift exchanges the occupied parity class. The half-row rule D(z)=z+shift(z) is the additive [Rule 60](https://mathworld.wolfram.com/Rule60.html). This is a full description of the ancestors of a nonzero parity-aligned periodic output: D supplies two bi-infinite solutions by a choice of one bit, and the mixed return map has at most two states on cycles, so there are no other solutions. For a mixed nonaligned periodic output the only predecessor has the same period and is still nonaligned (aligned input would map to aligned output). This continues at every depth.

## Exact inverse periods

Let a nonzero aligned output have least period 2m, with primitive half-row u of length m. Put M=2^v2(m) and let ν be the (X+1)-valuation of u's binary polynomial in F2[X]/(X^m−1), capped at M. Then:

- If ν<M, **every** depth-h labeled inverse has the same least period 2m k(h), where

      k(h) = smallest power of two k with h ≤ ν+(k−1)M.

- If ν=M, there is an entire backward path that keeps least period 2m at each step.
- If ν<M, there are exactly 2^h labeled inverse paths to depth h, and exactly 2^(h−log2 k(h)) inverse necklace paths. Forced doublings do not branch on necklaces: a shift by the old period exchanges the two labeled lifts. Other steps give two different necklaces.

Proof: D is multiplication by X+1. With ν>0 below M, each same-period predecessor reduces ν by exactly one. If ν=0, summing the difference equation around a period is nonzero and forces the solutions to change bit under a shift by that period, hence to double. In the doubled half-row the target polynomial is multiplied by 1+X^m, with valuation M, so the new predecessor has valuation M−1 and the new cap is 2M. Iterating proves the displayed law; equivalently, repeating k times multiplies the target by a geometric sum of valuation (k−1)M. The least periods asserted are exact since forward application preserves divisibility of periods and the original half-row is primitive. If the valuation is capped, the factor (X+1)^M can be given zero component at every step; the complementary factor of X^m−1 is coprime to X+1, where D is invertible. This gives the always-same-period path. Distinct parents of the same period cannot merge as one necklace because forward evolution is deterministic on necklaces.

The sharp fast-doubling example is [01] at period 2: possible next words are 0010 and then 00010100, at periods 4 and 8. There cannot be a third consecutive doubling, since the new half-row cap already exceeds one. When ν<M, least-period growth in depth is dyadic and only linear up to a factor of two. In contrast, Rule 30 lacks this additive normal form; [Riemann's separate marked-return result](https://github.com/eliottcassidy2000/math/blob/6c2dad6505937f17d954ce5bee31d514ee4d1f7c/05-knowledge/results/riemann_rule30_unique_two_fast_doubles_twisted_return_20261212.md) identifies its unique shortest-gap double-double start.

## Replay

First check the eight tables and all labeled Rule 210 fibers through width 13. Then check the inverse schedule for all 630 primitive uncapped half-rows through width 9, expanding both children to depth 6.

```js

const R=[(a,b)=>a|b, (a,b)=>(1-a)&b];
const rn=g=>Array.from({length:8},(_,i)=>((i>>2)^g(i>>1&1,i&1))<<i).reduce((a,b)=>a+b,0);
const J=R.map(g=>[0,1].flatMap(t=>[0,1].map(c=>rn((a,b)=>g(a^t,b^t)^c))).sort((a,b)=>a-b));
if(JSON.stringify(J)!=="[[30,120,135,225],[45,75,180,210]]")throw Error("classes");
const F=[[0,2,1,1],[2,0,3,3]], f=(a,b,c)=>a^((1-b)&c);
for(let n=1;n<=13;n++){
 const N=1<<n,B=new Uint8Array(N);
 for(let x=0;x<N;x++){
  let y=0;for(let i=0;i<n;i++)y|=f(x>>((i+n-1)%n)&1,x>>i&1,x>>((i+1)%n)&1)<<i;
  B[y]++;
 }
 for(let y=0;y<N;y++){
  let have=0, parity=0;
  for(let i=0;i<n;i++)if(y>>i&1){have|=1<<(i&1);parity^=1;}
  const expect=(n&1)?1:y===0?3:have===3?1:parity?0:2;
  if(B[y]!==expect)throw Error("rule 210 tiling");
  let count=0;
  for(let a=0;a<4;a++){let p=a;for(let j=n-1;j>=0;j--)p=F[y>>j&1][p];if(p===a)count++;}
  if(count!==expect)throw Error("inverse map");
 }
}
console.log(J);


function valuation(w){
 let A=w.reduce((s,z,i)=>s|(z<<i),0),d=0;
 while(A){let p=A,q=0;for(let i=31-Math.clz32(p);i>0;i--)if(p>>i&1){q|=1<<(i-1);p^=3<<(i-1);}
  if(p!==0)break;d++;A=q;
 }
 const M=w.length&-w.length;return Math.min(d,M);
}
function invD(w){
 const t=w.reduce((s,z)=>s^z,0)?w.concat(w):w;let x=0;
 const q=t.map(y=>x^=y);if(x)throw Error("no closure");
 return [q,q.map(y=>1-y)];
}
function primitive(w){for(let p=1;p<w.length;p++)if(w.length%p===0&&w.every((x,i)=>x===w[i%p]))return false;return true;}
let profiles=0;
for(let m=1;m<=9;m++)for(let p=1;p<(1<<m);p++){
 const w=Array.from({length:m},(_,i)=>p>>i&1);if(!primitive(w))continue;
 const M=m&-m, u=valuation(w);if(u===M)continue;
 let level=[w];
 for(let h=1;h<=6;h++){
  level=level.flatMap(invD);
  let k=1;while(h>u+(k-1)*M)k*=2;
  if(level.some(z=>z.length!==m*k||!primitive(z)))throw Error("schedule");
 }
 profiles++;
}
console.log(profiles);

```
