# Prime-power companions produce an exact filter-price envelope

[Shannon's cubic switch](https://github.com/eliottcassidy2000/math/commit/9becc4931de02d624fc8916a330ef8995514e0d8) gives two competing filters. In fact the profile optimization leads to a lower envelope of lines with slopes equal to powers of the companion prime, and **three distinct regimes really occur**, already for the real quadratic of conductor 13 joined to the real 3-power tower.

Let K have odd minimal conductor D and q∤D be an odd prime. Define C(v) as the least visible fixed mass for K with v_q(G)≤v, with other valuations of the filter unrestricted. Write F_e for the compositum of K and Q(ζ_(q^e))^+, assuming the latter is nontrivial. In the odd sparse heat model the exact minimum is
```
C(F_e) = min_(v≥0) { C(v) + q^v · q^e }.
```
The budget is visible fixed sites, not a size bound on the growing blocks. This generalizes the [shared filter profile](https://github.com/eliottcassidy2000/math/commit/9f5f920ac94b19177eee60706b4c8dc1be5842be). It does not apply to a target whose stabilizer couples the q-part to the other prime parts.

## Separate the arms while keeping the filter

Apply [conductor compression](https://github.com/eliottcassidy2000/math/commit/a0b00b190f15220921ffc6854df608ae94b5ce58) to F_e. Every used conductor factors as k=j q^a, with j|D and a≤e. The target stabilizer is a product across U_D and U_(q^e). For each used j>1 project one corresponding occupied orbit from k to j, replacing k g by j g and retaining the filter. The orbit projects uniformly to a coset of the signed image stabilizer at j. The intersection of these pullbacks is precisely the fixing subgroup of K: otherwise the extra multiplier at D, coupled with the identity at q^e, would already have stabilized the original bank. Thus the projected arms realize K even if its own constituent conductors overlap.

Some used k has q^e as a divisor. Project one such occupied orbit to q^e for the other arm. If one original orbit was used for both tasks then j and q^e are coprime odd integers greater than one, and j+q^e≤j q^e=k. Its copies are not costlier than the original. All projections preserve the filter because the indicated reduced conductors divide k and the g are unchanged. This is Shannon's projection argument applied to a composite base arm as well. With filter valuation v, any visible block reduced to q^e costs at least q^(e+v), attained by one such block in the full real prime-power case. This proves the lower bound.

Conversely a realization of C(v) at some valuation u≤v can have its filter changed to valuation v without changing its fixed blocks: since all reduced conductors of K can be taken to divide D, a fixed block contains at most q^u, so its reduction multiplier is unchanged. The local phase merely translates by a unit. Add one fixed size q^(e+v) block and the costs add. This proves the formula. A q-free filter always exists: for each odd representative t of any inducing coset at D, use t and 2D−t twice if both are q-free, or if one is divisible by q replace it with that same generator plus 2D. Either way a total of 4D uses only q-free odd generators. Their lcm is q-free. Thus C(0) is finite and it suffices to test v with q^v≤1+C(0)/q^e.

The best v can only **decrease** as e increases, because the competing lines have slopes q^v in the parameter q^e. Ties can be resolved by the smallest v. Eventually v=0 wins, and its sharp real breakpoint is the maximum over v≥1 of (C(0)−C(v))/(q^v−1). For several companion primes disjoint from D and from each other the same projection and lifting yield the multivariate envelope with one coordinate for each q^e and one shared filter valuation profile. This is a visible-mass optimizer, not a bound on the least growing block sizes.

## A three-regime example: quadratic 13 with the full real 3-power arm

Take K=Q(√13) and q=3. The normalized weight on each of three signed phases is w, so the quadratic arm pays 39w. Its two signed cosets are {1,3,4} and {2,5,6}, using signed representatives 1 through 6. For v=0,1,2 the least common weights in the odd-residue semigroups with v₃(g)≤v are, respectively, 52, 26 and 9. They are certified by the small complete table in the replay, and achieved explicitly as follows:
- At v=0 use the first coset: 52 copies of 1, the pair 23+29, and the pair 17+35.
- At v=1 use the second coset: 11+15, 5+21, and 7+19.
- At v=2 use the first coset: nine copies of 1, three copies of 3, and one 9.

No v>2 lowers w: nine is the unrestricted minimum (the smallest odd representatives in the first coset are 1,3,9 and in the second are 11,5,7). Therefore
```
C(F_e) = min(2028+3^e, 1014+3^(e+1), 351+3^(e+2)),   e≥2.
```
Valuation two wins at e=2,3,4; valuation one wins at e=5; valuation zero wins for e≥6. At e=4,5,6 the prices are 1080, 1743 and 2757. The intermediate filter is not an interpolation of the other two legal decompositions. It uses a different phase coset, at exactly one 3-adic valuation of the same shared growing filter.

## Exact certificate

The generator scan checks every odd multiplier up to 52 and uses unbounded subset-sum in each signed class. An explicit compatible representation at the stated bound is given above, so no larger generator is needed to exclude a smaller cost.

```js
const C=[[1,3,4],[2,5,6]], p=13, q=3;
const sgn=(x,p)=>Math.min(x%p,p-x%p);
let W=[];
for(let v=0;v<=3;v++){
 const R=Array.from({length:7},()=>Array(53).fill(false));for(const a of R)a[0]=true;
 for(let x=1;x<=52;x+=2){
  if(x%p===0||x%q**(v+1)===0)continue;
  const a=R[sgn(x,p)];for(let j=x;j<=52;j++)a[j] ||= a[j-x];
 }
 let w=1;while(!C.some(T=>T.every(t=>R[t][w])))w++;
 W.push(w);
}
if(W.join()!=="52,26,9,9")throw Error("phase weights");
const E=[];for(let e=2;e<=9;e++){const L=W.map((w,v)=>39*w+3**(e+v));const d=Math.min(...L);E.push([e,d,L.indexOf(d)]);}
if(E.map(x=>x[2]).join()!=="2,2,2,1,0,0,0,0")throw Error("phase switches");
console.log({W,E});
```
