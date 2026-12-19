# Rule 126 crossing triples, counted by lag and earlier address

2026-12-19. For the fixed public single-cell seed only. This answers the counting question following the [global four-hit exclusion](https://github.com/eliottcassidy2000/math/blob/386e91ec541faba014b3564cd70c266033b764b7/research/fermat-rule126-global-fixed-column-four-progression-obstruction.md). It is not a Rule 30 or Gilbreath proof.

Count positive columns x with live times t₀,t₀+h,t₀+2h, where t₀ is in the preceding dyadic block and the last two are in the block [L,2L−1], L=2^m. Each contributing chain is counted once per column and first time. The previous result shows these exhaust the triples crossing any reset. The exact count is the number of choices

    ceil((h−1)/2) ≤ u ≤ min(h−1,L−1−h),
    ε ∈ {0,1},  0 ≤ 2s+ε ≤ 2u+1−h,

satisfying all three masks

    s is a submask of u;
    s+floor((h+ε)/2) is a submask of u+h;
    (h−1−u) & (s+floor((L−h+ε)/2)) = 0.

The earlier reset address is retained exactly as h−1−u. The corresponding column is x=L−1−u+2s+ε, and the first time is L−1−(h−1−u). In particular:

* The count at any fixed lag h stabilizes once L≥2h.
* In the central lag h=L/2 with L≥4 the count is exactly 2·3^(m−2).
* The largest possible crossing lag is floor((2L−1)/3), attained in every block L≥2.

**Derivation.** In a block of size B, at backward offset a=B·2−1−t, the right-lobe rule from the [domino factorization](https://github.com/eliottcassidy2000/math/blob/4f89d723af2c0f4973e2b7d87807706725ab80c0/research/rule126-domino-pascal-exact-single-seed-and-fixed-columns.md) says a positive column is lit iff a≤x≤2B−1−a and a & floor((x−a)/2)=0. This uses the Pascal row index B−1−a; the formula also holds on the full reset row. Put d=L−1−u for the offset of the middle time and write x=d+2s+ε. The offsets of the last and earlier times are d−h and h−1−u respectively. The earlier lobe's upper edge is the strongest upper bound on x and becomes 2s+ε≤2u+1−h. Its lower edge is automatic since the earlier offset does not exceed d. The requirement that the last offset is nonnegative gives u≤L−1−h, and that the earlier offset is nonnegative gives u≤h−1. The remaining range bounds follow: h−1−u≤floor((h−1)/2)<L/2, and x≥d≥max(h,L−h). The first two masks complement the offsets d and d−h within m bits; the third is direct substitution into the earlier block's Pascal test. All three offsets, columns and times are uniquely recovered.

For stabilization, the cap L−1−h is redundant once L≥2h. The earlier offset is <L/2, and on doubling L the third mask's other operand changes by L/2, leaving its low bits unchanged. The two submask tests do not mention L. For h=L/2=H even, u runs H/2,…,H−1. Both choices of ε permit s≤u−H/2. All three masks reduce to s being a submask of u−H/2: the middle bit H/2 is already set in u, and the same bit in the third operand H/2+s is absent from the earlier offset. Summing 2^(popcount(u−H/2)) and then the two parities gives the stated count.

For the maximal lag, combining the lower and upper bounds on u gives 3h≤2L−1. At h=floor((2L−1)/3), choose u=L−1−h and s=ε=0. The first two masks pass (u+h=L−1). If L=3k+1, then h=2k, the earlier offset is k−1, and the remaining operand is (k+1)/2. Here k=(4^r−1)/3 has alternating one bits starting in bit zero. Removing bit zero leaves only positive even bit indices; adding one and shifting right leaves only bit zero and odd indices. If L=3k+2, then h=2k+1, and the remaining operands are k and floor(k/2). Here k=2·(4^r−1)/3 has alternating bits starting at bit one (or k=0), so they are disjoint. This completes the witness in all blocks, including L=2.

**Replay:** 502 block/lag counts checked against literal Rule 126 rows through time 511. No modular prediction or assumption on real primes is used.

```js
(() => {
function bylag(L,h) {
 let total=0;
 for(let u=Math.ceil((h-1)/2);u<=Math.min(h-1,L-1-h);u++)
 for(let e=0;e<2;e++)
 for(let s=0;2*s+e<=2*u+1-h;s++)
 if (!(s&~u) && !((s+((h+e)>>1))&~(u+h)) &&
     !((h-1-u)&(s+((L-h+e)>>1)))) total++;
 return total;
}
const lim=512, mid=BigInt(lim), seed=1n<<mid;
let y=seed, cells=[];
for(let t=0;t<lim;t++){
 cells.push(y);
 y=((y<<1n)|y|(y>>1n))^((y<<1n)&y&(y>>1n));
}
let tests=0;
for(let L=2;2*L<=lim;L*=2){
 const got=Array(L).fill(0);
 for(let x=L/2;x<L;x++){
  const bit=seed<<BigInt(x);
  for(let t=L/2;t<L;t++)if(cells[t]&bit)
  for(let h=L-t;t+2*h<2*L;h++)
    if((cells[t+h]&bit)&&(cells[t+2*h]&bit))got[h]++;
 }
 for(let h=1;h<L;h++){
   const v=bylag(L,h); if(v!==got[h])throw Error([L,h,v,got[h]]);
   if(h<=L/2&&bylag(2*L,h)!==v)throw Error("stabilization");
   tests++;
 }
 if(L>=4&&got[L/2]!==2*3**(Math.log2(L)-2))throw Error("central lag");
}
return tests;
})();
```
