# Erdős #25: group the numerators before paying the denominator bill

[Riemann's harmonic dilation discount](riemann_erdos25_rational_frames_harmonic_dilation_discount_20261211.md) charges v/H_v for each rational phase. If many numerators share a denominator, a fractional packing lets them pay once against the **union of their centered banks**. The improvement can be an unbounded factor, even with distinct moduli throughout the example.

## Grouping and the fractional certificate

Partition the rules into countably many groups, each with one denominator v and an allowed set S of reduced numerators 0≤u<v. For v=1 use S={0}. A row is v n≡u mod m, with (m,v)=1, and is active after a finite threshold at least m. Within one group, let V be the union of unactivated hits in the original n-coordinate. Let M be the centered union of multiples of **all** its moduli, forgetting which numerator each belonged to, and δ=μ(M). For each r in 1,…,v use the residue set E_r=r(−S) in Z/v. Define the weighted fractional packing
    β_v(S)=max Σ_(r=1)^v w_r/r
    subject to w_r≥0, and Σ_(r:z∈E_r) w_r≤1 for every residue z.
Each E_r is a set, not a multiset, even if r is not a unit. A single multiplier works, so β≥1; each individual w_r≤1, so β≤H_v. A singleton reduced numerator has β=H_v, recovering Riemann's bound.

**Theorem.** If Σ_groups (v/β_v(S)) δ<∞, the activated union has logarithmic density μ of its full unactivated union, also localized to every fixed residue class with ambient normalization.

For any hit n≤X, choose a witnessing numerator and write y=vn−u. This map is injective into positive integers, since 0≤u<v, and each y belongs to M and lies in −S mod v. Also 1/n≤v/y. Multiply each y by r with weight w_r. A product z can have at most one representation for each fixed r (division recovers y); the residue constraint ensures its **total** weight is at most one. Every product belongs to M and is at most v²X. The centered harmonic bound from the [countable-frame proof](shannon_erdos25_countable_rational_frames_activation_20261211.md) gives
    Σ_activated n≤X 1/n ≤ (v/β_v(S)) H_(v²X) δ.          (1)
Unlike multiplying each numerator separately, overlap is paid only in the common M. This is valid for unrestricted finite activations above m.

A fixed group is a finite collection of numerators, so has the known exact logarithmic limit μ(V), also inside every fixed residue class. In particular (1) also gives μ(V)≤(v/β)δ by taking the limit. For the infinite tail restrict to groups with bill below 1. Any such group contributing by X must have a modulus m≤X, so δ≥1/X and v/H_v≤v/β<X. For X≥4 this implies v<X², and H_(v²X)≤1+5 log X. The normalized harmonic mass and the Haar mass of the tail are therefore both driven to zero by its summable bills. Finite-head approximation proves the assertion, jointly for every fixed cylinder. This is a sufficient criterion for [Erdős #25](https://www.erdosproblems.com/25), not a solution of that problem.

## Fractionality is real, and grouping can save a polynomial factor

For v=7 and S={1,2}, the nonzero multipliers form two 3-cycles of residue contact, on {1,2,4} and {3,5,6}. The first optimum uses multiplier 1 alone; in the second, weight 1/2 on all three beats the best integral choice by 1/60. Multiplier 7 is disjoint from both. Thus the grouped fractional weight is 1+7/20+1/7 versus integral 1+1/3+1/7.

For any large prime v and R=floor(v^(1/4)), choose S in the units so rS for 1≤r≤R are pairwise disjoint. Greedily delete the ratios r/r′ with distinct r,r′ after every choice. The conflict graph has degree at most R(R−1), so |S|≥(v−1)/(R(R−1)+1)≫√v. Then β≥H_R ≍log v, though the group can have polynomially many numerators. This establishes a strong shared discount without requiring the primes in the individual centered banks to coincide.

For a strict separating example, choose rapidly increasing primes v_i, and distinct primes q_i of size i² v_i/log(v_i), different from all v_j. This can be done in order by taking each v_i large enough that q_i exceeds all previous primes but is smaller than v_i; use Bertrand and also require the reciprocals of excluded primes to sum finitely. Choose S_i by the preceding greedy rule. Partition the remaining primes into disjoint reciprocal-divergent infinite sets indexed by (i,u) with u∈S_i, for instance by repeatedly assigning finite prime blocks of reciprocal sum at least one to each index. Use moduli q_i ℓ for ℓ in that index's bank. They are all distinct. Each numerator's centered Haar width, and the width of the combined centered bank, is exactly 1/q_i: divisibility by at least one ℓ has Haar probability one, independently of divisibility by q_i. Thus the grouped bill is O(1/i²), whereas the sum of the separate discounted bills is bounded below by a constant times Σ_i |S_i|/i² and diverges. The sum of reciprocal row moduli also diverges. All choices are compatible with activation at each modulus or with arbitrary later finite activations.

Replay: 107 finite-horizon controls, exact fractional separation at v=7, and six greedy denominator packs up to v=10,007. The finite harmonic check is numerical; the product weights and residue capacity checks are exact integers.

<details><summary>Node.js replay</summary>

```js
const assert=require("node:assert/strict");
function pack(v,R){const used=new Set,S=[];for(let u=1;u<v;u++){const E=Array.from({length:R},(_,i)=>((i+1)*u)%v);if(E.every(x=>!used.has(x))){S.push(u);E.forEach(x=>used.add(x));}}return S;}
const packs=[17,53,101,257,1009,10007].map(v=>{const R=Math.floor(v**.25),S=pack(v,R);assert.ok(S.length>=Math.ceil((v-1)/(R*(R-1)+1)));return [v,R,S.length];});
const ww=[2,0,1,0,1,1,2],scale=420;
const target=(w)=>w.reduce((a,b,i)=>a+b*scale/(i+1),0);
const load=(v,S,w)=>Array.from({length:v},(_,a)=>w.reduce((s,h,i)=>s+h*+S.some(u=>(i+1)*u%v===a),0));
assert.ok(load(7,[1,2],ww).every(x=>x<=2));
let best=0;for(let mask=0;mask<128;mask++){const w=ww.map((_,j)=>(mask>>j)&1);if(load(7,[1,2],w).every(x=>x<=1))best=Math.max(best,2*target(w));}
assert.equal(target(ww)-best,14);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const harmonic=n=>Array.from({length:n},(_,i)=>1/(i+1)).reduce((a,b)=>a+b,0);
let checks=0;
for(let v=2;v<=15;v++)for(let z=0;z<9;z++){
 const units=Array.from({length:v-1},(_,i)=>i+1).filter(u=>gcd(u,v)===1);
 const S=units.filter(u=>(u*19+z*11)%7<4);
 if(!S.length)continue;
 const rows=new Map(S.map(u=>[u,Array.from({length:9},(_,i)=>i+2).filter(m=>gcd(m,v)===1&&(m*17+u*11+z*23)%19<4)]));
 const all=[...new Set(Array.from(rows.values()).flat())];if(!all.length)continue;
 const L=all.reduce((a,b)=>a*b/gcd(a,b),1);
 const width=Array.from({length:L},(_,i)=>+all.some(m=>(i+1)%m===0)).reduce((a,b)=>a+b,0)/L;
 const used=new Set,w=[];for(let r=1;r<=v;r++){const rs=S.map(u=>r*u%v);const use=rs.every(x=>!used.has(x));w.push(+use);if(use)rs.forEach(x=>used.add(x));}
 const W=w.reduce((a,b,i)=>a+b/(i+1),0), X=25+z;
 let mass=0;const images=new Set;
 for(let n=1;n<=X;n++){
  let hit=false;
  for(const u of S){const y=v*n-u;if(rows.get(u).some(m=>m<=n&&y%m===0)){
   hit=true;for(let r=1;r<=v;r++)if(w[r-1]){assert.ok(!images.has(r*y));images.add(r*y);assert.ok(all.some(m=>r*y%m===0));}
  }}
  if(hit)mass+=1/n;
 }
 assert.ok(mass<=v/W*harmonic(v*v*X)*width+1e-10);checks++;
}
console.log({packs,checks});
```
</details>
