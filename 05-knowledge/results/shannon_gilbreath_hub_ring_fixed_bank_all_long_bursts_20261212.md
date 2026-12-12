
# Exact fixed-bank budget for every long burst in a hub ring

This extends [the eight-hub first-jump result](https://github.com/eliottcassidy2000/math/commit/57c65e99234410d7bdea57105e7e7ccbaa8c0b4f), in the same linear readout model. There are B≥2 bundles of m≥2 columns each, lane length L=Bm, and literal length 4L. Columns in bundle a have indices a mod B. Each column has two antipodal pairs, based at its two representatives modulo 2L. To read a pair costs two probes. After a burst, a bundle contributes the minimum surviving complete-pair count across its columns; total distance is their sum.

**Theorem.** For a burst of length L+r, 0≤r<B, set g=B−r. For every 1≤d≤g, the minimum fixed-bank probe count at guaranteed distance d is exactly

    4m ceil(Bd/g).

For d>g no bank works. With B=8,m=4,d=3 and lengths 32–37 the budgets are **48, 64, 64, 80, 96, 128**; at length 38 distance three is impossible.

## Upper bound

Every column loses at least one pair, with exactly r consecutive residues of bundles having one doubly hit column. A full bundle (both pairs in all columns) contributes one exactly outside those r residues. Take k₀=ceil(Bd/g) full bundles, distributed by the cyclic indicator floor((a+1)k₀/B)−floor(ak₀/B). Every cyclic interval of g bundle residues has at least floor(gk₀/B)≥d. Full read has distance g.

## Lower bound: combine the paired starts with the all-start mean

Count pairs, discarding incomplete pairs and bundles already missing a column. Suppose the bank has k full bundles and h partial bundles, each partial with z_a<m double-read columns. Its pair cost is m(2k+h)+Z, where Z=Σz_a. Pair a burst starting at t with one starting at t+L, modulo 2L. They kill the same r bundle residues. A surviving full bundle supplies two contributions across these starts. A partial bundle supplies at most one: any single-read column has its unique selected pair hit by at least one of the two bursts. Thus each surviving g-residue interval must contain weight at least 2d, with weight 2 for full and 1 for partial. Averaging over residues gives 2k+h≥ceil(2Bd/g)≥2k₀−1.

If cost is less than 2mk₀ pairs, it follows that 2k+h=2k₀−1 and Z≤m−1. Write N=k₀−k, so h=2N−1. When N=1, there is one partial bundle. Some g-residue interval contains fewer than d full bundles: the mean is gk/B<d. On that interval the lone partial contributes at most one across paired starts, where at least two additional contributions are required.

For N≥2, use the all-start mean. A partial has m−z_a weak columns. Their selected physical points all lie in one residue modulo B on the circle of length 2L. A burst can avoid them only in their unique gap of length > L, if it exists. The other span is at least B(m−z_a−1), so the successful start interval before excluding double hits has length at most B(z_a+1)−r=Bz_a+g. Removing the r killed start residues leaves at most g(z_a+1) starts. Thus the mean distance over all 2L starts is at most

    (g/B) [k + (h+Z)/(2m)]
    ≤ (g/B) [k₀ − N + (2N+m−2)/(2m)]
    ≤ (g/B)(k₀−1) < d.

The penultimate inequality reduces to (m−2)+2(N−2)(m−1)≥0. This rules out the last cheaper profile. The paired-start constraint by itself need not see the failure; it identifies the near-integer profile, and the all-start mean then eliminates it.

## Equality and the one-column boundary

For m≥3, *every* optimum consists only of full bundles. At pair cost 2mk₀, the paired-start bound leaves W=2k+h equal to 2k₀−1 or 2k₀. In the odd case Z≤m. If N≥2 the mean is again at most (g/B)(k₀−1), since m≥3, and N=1 has only one partial. In the even case Z=0; when N≥2 the normalized mean is at most k₀−N+N/m≤k₀−1. When N=1 the two partials are all-weak. At any deficient residue the needed contribution occurs on all 2m phases, but each of the two partials can cover at most one, since each of their survival intervals has length at most g≤B. This also explains why sampling one phase can mistake a partial bank for a minimum bank.

At m=1 the exact optimum is instead 2 ceil(2Bd/g) physical probes. The surviving g consecutive positions on the circle of length 2B have different bundle residues, so the distance is the number of selected pairs there. Averaging gives the lower bound; a balanced mechanical word on that circle attains it. For B=3,r=1,d=1, three pairs suffice instead of four. The change is a real within-bundle constraint.

## Sharp extra price of allowing a partial bundle

For every m≥2, **any successful bank with a usable partial bundle costs at least m extra pairs** above T=2mk₀. If k₀<B, equality is attained by adding one all-weak bundle to a minimum full bank. This counts partial bundles that are present, not necessarily indispensable.

Use [the residuewise credit bound](https://github.com/eliottcassidy2000/math/commit/d8215718a0f0d158cddacc1be1ef35306a58994d): each g-window needs 2md credit, a full bundle has credit 2m, a partial with z double reads has credit z+1≤m. Write W for total credit and P for the number of partial bundles; pair cost is W+(m−1)P and W≥T−2m+1. Suppose P≥1 and cost≤T+m−1. Then P≤3 when m≥3 and P≤4 when m=2.

If the full bundles already suffice, adding any partial costs at least m. Otherwise call a surviving window deficient when it has fewer than d full bundles. For P≤2, every deficient window needs both partials at credit m and is short by exactly one full bundle. Replacing either partial by a full therefore produces a successful full bank; the original costs at least T+2m−2≥T+m. For P=3 the cost bound leaves at most k₀−2 full bundles. If the sum of some two partial credits is below 2m, the third is present in every deficient window. All such windows lack only one full bundle since 3m<4m. Promoting the third would give a full bank with at most k₀−1 bundles, impossible. Thus all three partials have credit m. Their total credit and W≥T−2m+1 force exactly k₀−2 full bundles. The cost is then T+2m−3, which already exceeds the allowed budget for m≥3.

If m=2 and P=4, W=T−3, so the four positive partial credits in {1,2} sum to 5 (use W≡1 mod 4). Again a single partial, the one with credit 2, is present in every deficient window and its promotion would contradict optimality of k₀.

The remaining case is m=2 with three credit-2 partials. Each has one weak point x_i=a_i+B k_i on the circle of length 4B; a_i is the bundle residue and k_i is its weak-point phase mod 4. If a deficient window with exactly two partials fails to occur for even one of the three possible pairs, the omitted partial is present in every deficient window, giving the same impossible promotion. So all three pairs must occur. For a fixed start residue s, lift its surviving bundle window to [s−g,s−1]. Let a'_i be the lift of a_i inside that window. A surviving partial has its weak point avoided on exactly two consecutive start phases j on the circle of length four, beginning at k_i+(a_i−a'_i)/B. This follows directly from 1≤s−a'_i≤g: the avoidance condition is 1≤t−x_i≤B+g on the circle of length 4B. With only those two partials live, the two phase intervals must be opposite, so their starting phases differ by 2 mod 4.

Order the three partial bundle residues cyclically. In each pair-only window the two partials occur in their cyclic order with the third excluded. The three oriented phase differences sum to −1 mod 4: the k_i differences telescope and the lifts cross the cyclic cut once. But if all pairs are opposite the sum is 3·2≡2 mod 4. This contradiction rules out every bank of cost ≤T+1 for m=2. In particular, **all optima are full for m=2 as well**. This is a phase constraint beyond the residuewise average: the local complementary choices cannot coexist around a cycle.

## Replay

This enumerates 3,069,248 physical banks on small rings, counting one bank again for each burst length. Missing-column banks are safely omitted because that bundle contributes identically zero. Pair counts are doubled to obtain literal site counts.

```js

function check(B,m){
 const L=B*m,N=4*L,Q=2*L; let checked=0;
 for(let r=0;r<B;r++){
   const masks=Array.from({length:B},(_,a)=>Array.from({length:3**m},(_,w)=>{
     let z=w,picks=[],cost=0;
     for(let j=0;j<m;j++){let d=z%3;z=Math.floor(z/3);picks.push(d+1);cost+=d===2?2:1}
     const good=Array.from({length:Q},(_,t)=>picks.every((d,j)=>[0,1].some(x=>(d>>(x)&1)&&((a+B*j+L*x-t+Q)%Q)>=L+r)));
     return {cost,good};
   }));
   const scores=new Uint8Array(Q), g=B-r;
   const best=Array(g+1).fill(Infinity), part=Array(g+1).fill(Infinity);best[0]=0;
   const zero={cost:0,good:Array(Q).fill(false)};
   function rec(a,cost,partial){
     if(a===B){let d=Math.min(...scores);for(let i=1;i<=d;i++){best[i]=Math.min(best[i],cost);if(partial)part[i]=Math.min(part[i],cost)}checked++;return}
     for(const b of [zero,...masks[a]]){for(let i=0;i<Q;i++)scores[i]+=b.good[i];rec(a+1,cost+b.cost,partial||(b.cost>0&&b.cost<2*m));for(let i=0;i<Q;i++)scores[i]-=b.good[i]}
   }
   rec(0,0,false);
   for(let d=1;d<=g;d++){const f=Math.ceil(B*d/g);if(best[d]!==2*m*f||part[d]<best[d]+m||(f<B&&part[d]!==best[d]+m))throw Error([B,m,r,d,best[d],part[d]]);}
 }
 return checked;
}
console.log([[2,2],[2,3],[3,2],[3,3],[4,2],[4,3],[5,2]].reduce((s,a)=>s+check(...a),0));

```
