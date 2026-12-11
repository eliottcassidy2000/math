# Coupled odd coordinates exclude the 89-prime bank for Erdős #9

**Finite exact obstruction.** Take all odd primes at which 2 has order at most 47 and also all seven prime divisors of the first six Fermat numbers. This is a 64-prime bank. No assignment of one residue per prime screens every exponent pair. The previous [order-44 obstruction](erdos9_order44_odd_coordinate_obstruction_erdos_20261211.md) did not extend past order 45 by summing independent prime-coordinate budgets. Here we keep the joint residue grid at 3 and 5, with the actual mixed constraints at 7. The final sections extend the obstruction through order 59, with 89 primes in total. This does not prove or refute [Erdős #9](https://conjectures.io/problems/erdos9-erdos-9).

As before, a target at prime q screens (k,k+d) if 2^k(1+2^d) equals that target mod q. The seven seed primes are the Fermat factors. Use difference pairs (1,3) and (0,d) for d in {2,4,8,16,32,64}; for all of these differences no added prime can have 1+2^d=0 mod q. For positive powers of two d a canceling prime has order exactly 2d, which is either among the seed orders or exceeds 47. For d=0,1,3 this follows from the literal values 2,3,9. Therefore each added prime excludes at most one k-class modulo its order.

## A relaxed grid that still keeps the relevant joint obstruction

Fix the dyadic coordinate k mod 64. Drop an added prime from consideration if its specified progression has a different dyadic projection. Call the others active. We first choose mod 27, 25 and 7, then restore the larger odd coordinates by the increasing-prime peel. For each p>=11 the sum of 1/p^v_p(T) over all added primes with largest odd order factor p is <1 (the replay checks this). After the smaller coordinates are set, those forbidden classes therefore cannot cover the p-coordinate.

For the first three coordinates, consider a grid of nine mod-9 rows and five mod-5 columns. The following are optimistic allowances for **covering** the grid, not an assertion that the given primes realize every allowance.

- **At 3:** active primes 7, 13, 241 can each eliminate a whole mod-3 block of three mod-9 rows, and active primes 73, 19, 37, 109 can each eliminate one mod-9 row. The remaining order-27 prime 262657 forbids at most one of the three depth-three lifts of a surviving mod-9 residue; it cannot eliminate that entire row.
- **At 5:** the active primes among 31, 11, 41, 61681 each forbid one column globally. Let their number be f. Allow both primes 151 and 331 regardless of whether their dyadic projections match; each forbids a column only on a single mod-3 block. Allow both new order-45 primes 631 and 23311 regardless of projection; each forbids a column only on a single mod-9 row. Primes 601 and 1801 of order 25 each exclude only one fine lift, so if a mod-5 column is still available after the rest of the grid restrictions, they cannot fill all five lifts.
- **At 7:** the possible pure-7 contributors after fixing the dyadic residue are 127, 43, 29, 113 (four). The other four are 337 and 5419, each requiring a specified mod-3 block, and 71 and 122921, each requiring a specified mod-5 column. If fewer than seven of these eight primes are dyad-active, some 7-residue always survives. Otherwise, a grid cell can be fully forbidden by the 7-coordinate only if at least three of the four mixed requirements hold. On the 3-by-5 coarse grid this is at most **two cells**. Indeed the two row requirements either coincide or occupy distinct rows, and the two column requirements do likewise. If both pairs are distinct no cell satisfies three requirements; if at least one pair coincides, at most two cells do. So an optimistic allowance for all 7-obstructions is two extra column bans, each local to a single mod-3 block.

When the optimistic grid is not fully covered, take a surviving grid cell. It admits a mod-27 lift avoiding 262657 and a mod-25 lift avoiding both primes of order 25. These independent choices do not affect the 7-test, which reads only the mod-3 block and mod-5 column; choose a surviving mod-7 residue there. Restore all larger coordinates by the peel. CRT yields an actual shift k of the prescribed dyadic class evading all added primes. The fine lifts are chosen **after** the surviving coarse cell, not by dropping their forbidden classes outright.

## Finite capacity check and the seed

Suppose a active mod-3 terms and b active mod-9 terms are available. Optimistically remove a entire blocks and let r=3−a. In each remaining block i let g_i be the number of block-local column bans allocated to it, with sum g_i<=2, or <=4 if the seven-prime gate opens. If f+g_i>=5, all three rows there can be removed. Otherwise removing one row of that block costs at least 5−f−g_i of the two last row-local bans. Choose the block allocation, spend these last two bans in increasing order of price, and then give the b individual row terms every remaining advantage. A dyadic cell is called bad when the optimum could remove all 3r rows. This calculation forgets odd offsets but retains the two dyadic patterns induced by **one fixed target** at each added prime.

Every added order has dyadic part dividing 8, so there are 16 marked dyadic cells across two difference rows. A cell represents one eighth of one shift row. The following exact replay gives:
- For (1,3), at most 7 bad cells **outside** one pair of adjacent mod-4 classes, class 0 on d=1 and class 1 on d=3. A common rotation gives the same bound for any two such adjacent classes. Without this exclusion the upper bound is at most 7+4=11.
- For (0,d) in the order d=2,4,8,16,32,64, the maximum bad counts are 8,8,9,8,9,8.

If the seed target at 3 is nonzero, it hits neither d=1 nor d=3. At 5 a nonzero target hits exactly two adjacent mod-4 classes (four cells total), and the remaining five seed primes jointly cover at most two cells' worth: at each prime 3 and 9 lie in different cosets of the group generated by 2, as in the [earlier two-row calculation](erdos9_two_difference_coset_capacity_erdos_20261211.md). Thus at most 7+4+2=13 cells' worth is covered by the relaxed bad set plus the seed. If the target at 5 is zero, the 11+2 bound gives the same conclusion.

If the target at 3 is zero, use the earliest nonzero target among the first five seed primes, of order 2^m with 2<=m<=5, and test d=0 and d=2^(m−1). By the geometric inverse-order sum and cancellation at the m-th prime on the second row, the seed covers at most 2^(1−m)+2^(−m) <= 3/4 across the two rows, or six cells' worth. If all first five are zero and both top targets nonzero, test d=0,32: the seed covers at most 2/64 and zero. Otherwise test d=0,64: each seed width is at most 1/64. In every case the bad bound is <=9 cells, and the seed covers at most six cells' worth. This leaves an actual dyadic shift untouched by the seed and outside a bad cell. Its odd completion gives the uncovered pair.

## Exact replay

Run this standalone JavaScript. It constructs the bank by trial division of 2^t−1, checks the unused higher-prime budgets, and uses paired dyadic masks throughout. Each four-bit counter stores how many of the retained primes are active at that marked dyadic class. The labels “certain” and “possible” in the code refer to the **relaxed bad-mask test**, not actual covering.

```javascript
"use strict";
const check=(z)=>{if(!z)throw Error("certificate mismatch");};
function factors(n) {
  const out=[];
  for(let p=2n;p*p<=n;p+=p===2n?1n:2n) if(n%p===0n) {
    out.push(Number(p)); do n/=p; while(n%p===0n);
  }
  if(n>1n) out.push(Number(n));
  return out;
}
const orders=new Map();
for(let t=1;t<=47;t++) for(const q of factors((1n<<BigInt(t))-1n))
  if(!orders.has(q)) orders.set(q,t);
check(orders.size===62);
const seed=new Set([3,5,17,257,65537,641,6700417]);
const groups=[[7,13,241],[73,19,37,109],[31,11,41,61681],
              [127,43,337,29,113,71,122921,5419]];
const omitted=new Map([[262657,27],[601,25],[1801,25],
                       [151,15],[331,30],[631,45],[23311,45]]);
for(const [q,t] of omitted) check(orders.get(q)===t);
const upper=new Map();
for(const [q,t] of orders) {
  if(seed.has(q)||omitted.has(q)||groups.flat().includes(q)) continue;
  const p=factors(BigInt(t)).at(-1);
  check(p>=11);
  let b=p; while(t%(b*p)===0)b*=p;
  if(!upper.has(p)) upper.set(p,[]);
  upper.get(p).push(b);
}
for(const a of upper.values()){
  const den=Math.max(...a); check(a.reduce((s,b)=>s+den/b,0)<den);
}
function options(q,ds) {
  const T=orders.get(q),a=T&-T,p=BigInt(q), map=new Map();
  const C=ds.map(d=>(1n+(1n<<BigInt(d)))%p);
  check(C.every(Boolean)&&a<=8);
  for(let k=0,x=1n;k<T;k++,x=2n*x%p) for(let j=0;j<2;j++) {
    const target=x*C[j]%p; let bits=map.get(target)??0;
    for(let i=k%a;i<8;i+=a)bits|=1<<(8*j+i);
    map.set(target,bits);
  }
  // An unused target gives the zero mask, dominated by any listed mask.
  return [...new Set(map.values())].map(mask=>{
    let v=0n;
    for(let i=0;i<16;i++)if((mask>>>i)&1)v|=1n<<BigInt(4*i);
    return v;
  });
}
function vectors(qs,ds) {
  let A=new Set([0n]);
  for(const q of qs) {
    const B=new Set(), C=options(q,ds);
    for(const a of A)for(const c of C)B.add(a+c);
    A=B;
  }
  return [...A].map(v=>Uint8Array.from({length:16},
                               (_,i)=>Number((v>>BigInt(4*i))&15n)));
}
function buy(r,f,g) {
  let best=0;
  function rec(i,left,covered,needs) {
    if(i===r){
      let e=2;
      for(const n of needs.sort((a,b)=>a-b)){
        let take=Math.min(3,Math.floor(e/n));
        covered+=take; e-=n*take;
      }
      best=Math.max(best,covered); return;
    }
    for(let k=0;k<=left;k++) {
      let d=5-f-k;
      rec(i+1,left-k,covered+(d<=0?3:0),d<=0?needs:[...needs,d]);
    }
  }
  rec(0,g,0,[]);return best;
}
function pop(x){let n=0; for(;x;x&=x-1)++n;return n;}
const cap=Array.from({length:4},(_,r)=>Array.from({length:5},(_,f)=>[buy(r,f,2),buy(r,f,4)]));
function bound(ds,ban) {
  const [A,B,F,V]=groups.map(g=>vectors(g,ds));
  const severe=[...new Set(V.map(c=>c.reduce((m,v,i)=>m|((v>=7?1:0)<<i),0)))];
  const atlas=new Set(), rule=new Uint8Array(80);
  for(const a of A)for(const b of B){
    for(let i=0;i<16;i++)for(let f=0;f<5;f++){
      const r=3-a[i], demand=3*r-b[i], [lo,hi]=cap[r][f];
      rule[5*i+f]=lo>=demand?2:hi>=demand?1:0;
    }
    for(const f of F){
      let certain=0, possible=0;
      for(let i=0;i<16;i++){
        const v=rule[5*i+f[i]];
        if(v===2)certain|=1<<i;
        if(v===1)possible|=1<<i;
      }
      atlas.add((certain|(possible<<16))>>>0);
    }
  }
  let best=0;
  for(const v of atlas)for(const s of severe)
    best=Math.max(best,pop(((v&65535)|((v>>>16)&s))&~ban));
  return best;
}
const ans=[bound([1,3],0x2211),
     ...[2,4,8,16,32,64].map(d=>bound([0,d],0))];
check(ans.join(",")==="7,8,8,9,8,9,8");
console.log(ans);
```

## Extension through order 55

The same test excludes all **82** primes in the union of the seed and the order-at-most-55 bank. The additional primes are accounted for as follows.

1. The two order-48 primes 97 and 673 introduce a new dyadic projection at depth 4. For each fixed target, each can hit at most one of the 16 fine dyadic cells on each difference row. Together they affect at most four of the 32 fine cells, i.e. two cells' worth in the original units. Mark all those cells bad without making any assumptions about their odd projections.
2. The new order-49 prime 4432676798593 prohibits only one fine lift above a surviving mod-7 class. The two new order-50 primes 251 and 4051 add only two prohibitions of mod-25 lifts. Counting 601 and 1801 too gives at most four, still fewer than five lifts. The order-54 prime 87211 adds one prohibition of a mod-27 lift. Counting 262657 too gives at most two, still fewer than the three lifts. These new prohibitions are lifted independently: after choosing a surviving mod-9 by mod-5 grid cell, choose a surviving mod-7 class as before, then any acceptable fine lifts at 3, 5, and 7. Mixed visits with a dyadic condition or with a smaller coordinate only reduce the number of prohibitions.
3. All other new primes have largest odd order factor >=11. Their combined budgets with the prior bank still satisfy the same strict inequality at every largest prime. This is checked by changing 47 to 55 and the checked order-bank size to 80 in the replay, and adding the six primes in points 1–2 with the given orders to its omitted map. The original 16-cell atlas is unchanged; the two extra marked cells from point 1 are paid separately.

There is one seed detail needed to preserve strict room. If the target at 3 is nonzero, the 13 cells' worth bound for the combined old bad set and seed rises to at most 15 after the two added cells' worth. If the target at 3 is zero and the earliest nonzero target has order 4, use (0,2). Its old bad bound is 8. The seed bound improves from 6 to **5** cells' worth because 17 cannot serve both rows: 2 is in the subgroup generated by 2 but 5 is not (5^8=-1 mod 17). Thus 8+5+2=15. When the earliest nonzero target has order >=8, the seed covers at most three cells' worth, so 9+3+2<16; the cases with all five earliest targets zero cost even less. No added prime cancels on a tested difference. Hence all assignments still leave an actual untouched dyadic class and an odd completion.

The following small independent assertion checks the order enumeration and higher-prime budget at this extension threshold. It does not presume a list of Mersenne factors.

```javascript
"use strict";
const check=(z)=>{if(!z)throw Error("certificate mismatch");};
function factors(n) {
  const out=[];
  for(let p=2n;p*p<=n;p+=p===2n?1n:2n) if(n%p===0n) {
    out.push(Number(p)); do n/=p; while(n%p===0n);
  }
  if(n>1n) out.push(Number(n));
  return out;
}
const orders=new Map();
for(let t=1;t<=55;t++) for(const q of factors((1n<<BigInt(t))-1n))
  if(!orders.has(q)) orders.set(q,t);
check(orders.size===80);
const seed=new Set([3,5,17,257,65537,641,6700417]);
const groups=[[7,13,241],[73,19,37,109],[31,11,41,61681],
              [127,43,337,29,113,71,122921,5419]];
const omitted=new Map([[262657,27],[601,25],[1801,25],
                       [151,15],[331,30],[631,45],[23311,45],[97,48],[673,48],[4432676798593,49],[251,50],[4051,50],[87211,54]]);
for(const [q,t] of omitted) check(orders.get(q)===t);
const upper=new Map();
for(const [q,t] of orders) {
  if(seed.has(q)||omitted.has(q)||groups.flat().includes(q)) continue;
  const p=factors(BigInt(t)).at(-1);
  check(p>=11);
  let b=p; while(t%(b*p)===0)b*=p;
  if(!upper.has(p)) upper.set(p,[]);
  upper.get(p).push(b);
}
for(const a of upper.values()){
  const den=Math.max(...a); check(a.reduce((s,b)=>s+den/b,0)<den);
}
console.log(orders.size); // 80, before the two top seed primes
```

## Extension through order 59 by paired loss accounting

The order-56 prime 15790321 can be excluded by marking its entire dyadic projection bad, at most one original mod-8 cell in each row. The remaining six new primes of orders 57, 58, 59 join the groups at largest prime >=11, whose budgets are still strict. The order enumeration now has 87 primes plus the two top seed primes of order 64. The following paired improvements keep the new losses strictly below one full pair of rows.

- On (1,3), prime 673 cannot be active in both rows: the coefficients 3 and 9 are in different cosets of the subgroup generated by 2. Therefore the two order-48 primes together affect at most **three fine cells**, or 3/2 original cells, rather than two. Prime 15790321 has the same coset separation for 3 and 9, so it adds at most one original cell across the pair. The previous order-47 combined bound 13 rises to at most 15.5, not 16.
- On (0,2) the coefficients are 2 and 5. All three added exceptions 97, 673, 15790321 see different cosets. Each order-48 prime adds at most half a cell, and the order-56 prime adds at most one. Including the seed saving at 17, the total is at most 8+5+2=15.
- For an earliest nonzero seed of order at least 8, use the original (0,d) table with the actual bound 2^(1−m)+2^(−m) for the seed at level m. The largest subtotal before the new primes is 11 original cells (d=4); the other early levels cost 9+1.5 and 8+0.75. Both cases where all five first targets vanish cost less than 11 as well. In these cases the two order-48 primes and the order-56 prime contribute at most four original cells even without any coset savings.

Thus the order-59 bank is excluded. Replacing 55 by 59, 80 by 87, and adding 15790321 with order 56 to the omitted map checks all other order budgets. The coset exclusions follow from the indicated powers not equaling one, checked below. There is no claim at order 60, where two new screens couple the 3 and 5 coordinates on dyadic mod-4 classes.

```javascript
"use strict";
const check=(z)=>{if(!z)throw Error("certificate mismatch");};
function factors(n) {
  const out=[];
  for(let p=2n;p*p<=n;p+=p===2n?1n:2n) if(n%p===0n) {
    out.push(Number(p)); do n/=p; while(n%p===0n);
  }
  if(n>1n) out.push(Number(n));
  return out;
}
const orders=new Map();
for(let t=1;t<=59;t++) for(const q of factors((1n<<BigInt(t))-1n))
  if(!orders.has(q)) orders.set(q,t);
check(orders.size===87);
const seed=new Set([3,5,17,257,65537,641,6700417]);
const groups=[[7,13,241],[73,19,37,109],[31,11,41,61681],
              [127,43,337,29,113,71,122921,5419]];
const omitted=new Map([[262657,27],[601,25],[1801,25],
                       [151,15],[331,30],[631,45],[23311,45],[97,48],[673,48],[4432676798593,49],[251,50],[4051,50],[87211,54],[15790321,56]]);
for(const [q,t] of omitted) check(orders.get(q)===t);
const upper=new Map();
for(const [q,t] of orders) {
  if(seed.has(q)||omitted.has(q)||groups.flat().includes(q)) continue;
  const p=factors(BigInt(t)).at(-1);
  check(p>=11);
  let b=p; while(t%(b*p)===0)b*=p;
  if(!upper.has(p)) upper.set(p,[]);
  upper.get(p).push(b);
}
for(const a of upper.values()){
  const den=Math.max(...a); check(a.reduce((s,b)=>s+den/b,0)<den);
}
for(const [q,c] of [[673,3],[97,5],[673,5],[15790321,3],[15790321,5]])check(BigInt(c)**BigInt(orders.get(q)) % BigInt(q)!==1n);
check(5n**8n%17n===16n);
console.log(orders.size); // 87, before the two top seed primes
```
