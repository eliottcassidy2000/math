# Exact noisy distance for shared-parent sparse delay clocks

The [shared-parent gcd filtration](https://github.com/eliottcassidy2000/math/blob/c82ddd6dd0ecab74cf7e5d40b151d2312060eb66/research/fermat-sparse-delay-shared-parent-gcd-filtration.md) gives branch recovery from a trusted current value and one delayed read. What if **no current report is trusted**, and every time is potentially noisy? At common precision K there is an exact placement law: the worst pair agrees on one populated delay residue class, not the many classes possible for independent monomials.

Let p be odd, u∈Z_p^× and
```
F(u)=c_0 u^a + ∑_i p^(w_i) c_i u^(b_i),
```
with unit c_i, positive exponents, 0<w_1<…<w_s, p not dividing a, and p not dividing any b_i−a. The clock is r∈1+pZ_p, r≠1; write d=v_p(r−1). Observations are F(r^l u), l any integer.

On an exact current fiber F(v)=F(u), label the branches by the Teichmüller ratio ζ of their residues, with ζ^a=1. Let j be the first index for which ζ^(b_j)≠1. If there is no j, the two parents are exact rotations v=ζu and all delays tie. Otherwise the difference after any nonzero lag l has **exact** valuation

    w_j + d + v_p(l).

In particular at common precision K the current and first-delay observations distinguish the full branch quotient by the subgroup of size gcd(p−1,a,{b_i : w_i+d<K}). No arbitrary or adaptive lag bank at that precision can distinguish more branches on the same current fiber. In a known residue branch, the current value already determines u to precision K.

## Why there is no cancellation

The derivative reduces to a c_0 u^(a−1), a unit; on every residue ball it is an isometry onto the corresponding output ball by the [simple-root Hensel property](https://stacks.math.columbia.edu/tag/04GM). All earlier exponents preserve ζ, while the first breaking term has valuation w_j in F(ζu)−F(u); hence v−ζu has valuation exactly w_j. Subtract r^(la) times the current equality from the delayed difference. The term i is now

    p^(w_i)c_i r^(la)(r^(l(b_i−a))−1)(v^(b_i)−u^(b_i)).

The clock factor has valuation d+v_p(l) for every i by the near-one binomial valuation identity. In the first breaking term the final factor is a unit. The earlier final factors have valuation at least w_j, and later coefficient weights exceed w_j. This leaves a unique lowest valuation. For observations available only mod p^K, if two current values agree, adjust one parent within its own residue ball by a multiple of p^K to make them exactly equal; the adjusted parent changes no observation mod p^K. Thus the exact-fiber lower and upper bounds are also operational at finite precision.

## Untrusted anchor and exact distance

Fix K≥1 and define the message space as the possible parent units modulo p^K, identified when **all** delay reports agree at that precision. This quotient is necessary if some roots of unity are still invisible. For each nonidentical Teichmüller ratio ζ with ζ^a=1 and a first breaking coefficient, call w(ζ) the weight of that coefficient. Set

    w_* = max { w(ζ) : w(ζ)+d<K },    h=K−d−w_*.

If the set is empty, any one report alone distinguishes the quotient classes at precision K. Otherwise for a nonempty fixed list of N delays l_i, including repetitions or negative delays, the exact minimum Hamming distance between distinct classes is

    N − max_c #{ i : l_i≡c mod p^h }.

To prove the upper bound on agreements, start with any pair of inequivalent parent units whose reports agree somewhere, and anchor there at l_0. Replace the pair by r^(l_0)u,r^(l_0)v. Hensel adjustment within p^K turns agreement at that anchor into exact equality without changing **any** delayed read at precision K. Two such units in the same residue ball would have been identical mod p^K. So a nontrivial ζ remains, and it must be visible at K, or the pair would agree at all delays. The valuation law now shows that the original pair agrees exactly at l≡l_0 mod p^(K−d−w(ζ)). This is contained in one class modulo p^h. For sharpness choose a ζ attaining w_* and put an exact current-fiber pair at any desired anchor by multiplying both inputs by r^(−l_0). The agreement class is exactly the selected class mod p^h. A pair with no agreeing report gives distance N and does not affect the claimed minimum.

Best free placement balances loads modulo p^h, so its distance is N−ceil(N/p^h). Correcting f wrong reports and q erasures therefore requires this expression to be ≥2f+q+1. This is a fixed placement result for whole-report errors; it does not assume the reports are statistically independent or claim optimal adaptive report count.

## Unequal precision: branch collisions and digit truncation are different

For a fixed bank of reports (l_i,K_i), let M=max K_i, and now identify parents if they agree on **all** delays at precision M. Define w_* using M in place of K. Let n_< be the number of reports below M. If there is a visible nontrivial branch, define h_i=max(0,K_i−d−w_*) and C=max_c #{i : l_i≡c mod p^(h_i)}. With no visible branch put C=0. The exact distance is

    D = N − max(n_<, C).

For the upper bound on agreement count, anchor at a report of largest agreeing precision K0. Translate and Hensel-adjust within p^K0. If the residues are the same or the aligned two branches are invisible at precision M, either K0<M or the original parents would be equivalent. At most n_< reports can then agree. Otherwise, for each agreeing report K_i≤K0 the adjustment preserves its value, and the exact-fiber law forces its delay into the prescribed prefix ball centered on the anchor, with an exponent at least h_i. For attainability of n_< when M≥2, take parents in the same residue ball separated by exactly p^(M−1); unit derivative makes their difference have that valuation at **every** lag. If M=1, n_<=0 and gives no additional restriction. To attain C, place an exact fiber pair of weight w_* at a center maximizing the overlap. An integer representative for the center suffices since all depths are finite.

If offsets are free, the minimum possible C is ceil(∑_i p^(−h_i)). The average occupancy of the prefix balls gives the lower bound. To attain it, pack the balls in that many layers, each covering the p-adic line with capacity one. Work largest-first: at each depth every earlier ball occupies a whole number of current slots, so total capacity guarantees an unused slot of the current size in some layer until all balls fit. Consequently upgrading only low-depth branch observations cannot fix a shortage of reports at maximal precision, and upgrading only a few maximum-precision observations cannot remove a concentrated branch collision. These are separate bottlenecks.

## Six parent branches, two different repair depths

At p=7 take F(u)=u^6+7²u²+7⁴u³ and r=8. The six branches of every current fiber all tie through digit three. One delayed read separates them into three antipodal pairs at digit four; digit six distinguishes all six. Within a pair every possible delay, even chosen adaptively, still ties through digit five. At digit six the noisiest surviving pair agrees on one class mod 7: four distinct delay classes suffice to correct one wrong whole report, without a trusted time zero. At digit seven the agreement classes instead live mod 49. The replay below checks the exact pairwise valuations on 49 current fibers; translating the anchor gives the noisy-distance test. Thus independent-coordinate Smith costs and shared-parent branch costs answer different questions.

```js
const p=7n, K=6, M=p**BigInt(K);
const mv=(x,m)=>((x%m)+m)%m;
const F=u=>u**6n+49n*u*u+2401n*u**3n;
const power=(a,b,m)=>{let w=1n;while(b){if(b&1n)w=w*a%m;a=a*a%m;b>>=1n;}return w;};
for(let j=0n;j<49n;j++){
 const target=1n+7n*j;let roots=[1n,2n,3n,4n,5n,6n],m=p;
 while(m<M){
  roots=roots.map(u=>{for(let d=0n;d<p;d++)if(mv(F(u+d*m)-target,m*p)===0n)return u+d*m;throw Error("no lift");});
  m*=p;
 }
 for(let k=1;k<=K;k++){
  const mod=p**BigInt(k);
  const n=new Set(roots.map(u=>String(mv(F(8n*u),mod)))).size;
  if(n!==(k<=3?1:k<=5?3:6))throw Error("wrong split");
 }
 for(let i=0;i<6;i++)for(let h=i+1;h<6;h++){
  const u=roots[i],v=roots[h],a=i+h===5?5:3;
  for(let l=-16;l<=16;l++){
   const e=BigInt(l)+6n*p**5n, x=power(8n,e,M);
   if(mv(F(x*u)-F(x*v),p**BigInt(a))!==0n)throw Error("adaptive lower bound");
   if(l===1&&mv(F(x*u)-F(x*v),p**BigInt(a+1))===0n)throw Error("upper bound");
  }
 }
}
console.log("49 fibers, 24,255 delayed pair checks.");
```
