# Three adaptive reads at distinct addresses: seven bits is the limit

The [fixed distinct-address limit](gilbreath-guarded-mask-three-read-obstruction-and-modulus-thresholds.md) had no three-read bank from six bits on. Feedback changes the answer: with one adversarial wrong result, and three pairwise distinct **addresses along each branch**, widths six and seven are possible but width eight is not, for any modulus. In the same address bank the exact minima for widths 3 through 7 are
```
k                3     4     5     6      7
adaptive q      13    17    67    223    431
fixed q         34    43   113   none   none
```
Guards are allowed to depend on all previous responses.

## Two necessary checks before any branching

The first address must be globally injective on masks. Otherwise two masks share a first honest result, and two remaining queries cannot separate them with one lie still allowed. In particular it has full guard and is one of the last three active addresses.

After any first honest result for mask x, the second query must have a **singleton fiber at x**. Otherwise an alternative mask y can spend its one lie on the first report and give the same honest second result. On the last query x can mimic y using its still-unspent lie. Any guard omitting a bit, or address clipping a bit, has no singleton fibers at all.

At k=8 the last active address (the multiple-of-four factors) and the first active address (the 2 mod 4 factors) both have a nonsingleton fiber at the same mask. Choose precisely factors at increasing-factor indices t=2,3. In the last row its pair product equals that of t=1,6 by 8·12=4·24; in the first it equals t=1,8 by 6·10=2·30. Thus only the middle row could be the first read, and this common mask has no allowed singleton second read. For k≥9 even a globally injective first row is impossible. This argument holds with integer outputs before reduction.

## Upper certificates

If two distinct active addresses f,g are each globally injective, use them for the first two reads. An answer outside either image identifies a spent lie and leaves the other honest read. If the two answers agree after decoding, the mask is known. If they disagree they identify at most two possible masks, both of which have spent their lie. Choose a bit where they differ and read its singleton guard at the third active address; it sees every bit and its selected factor is not 1 modulo the witnessing q. This produces the upper bounds at k=3,5,6,7.

At four bits and q=17 the first address 15 is injective. If its answer is outside its image, both remaining reports are clean, and the full rows 13,14 jointly separate all masks. Otherwise call its decoded mask x. For the second report use whichever of full rows 13,14 has a singleton fiber at x; direct enumeration finds one at every x. If the second report matches x there is no rival. Otherwise the candidates are x and the indicated second-row fiber; every candidate has already spent its lie. Those fibers have size at most two. The remaining full address has pairwise distinct singleton factors, none equal to 1, and no pair of factors has product 1 mod 17. Therefore a guard on any two bits reads their four values injectively. Choose at most two bits which separate the at most three candidates: one separates a first pair, and another separates the possible remaining alias. The resulting third address is distinct from both earlier ones.

## Reproducible lower check

For each k from 3 through 7 scan 2^k+1≤q below the reported threshold (smaller moduli and q=2^k cannot give the first read). For each of the three full rows record the fiber size of each mask. Reject any globally injective first row if some mask has no singleton in either remaining row. This necessary test rejects every lower modulus; the upper certificates above attain the first survivors.
```js
function necessary(k,q){
 const n=1<<k;
 const rows=[4*k-3,4*k-2,4*k-1].map(s=>{
  const v=Array(n).fill(1),f=new Map();
  for(let x=1;x<n;x++){
   const t=x&-x,j=31-Math.clz32(t);
   v[x]=v[x^t]*(s+1-4*j)%q;
  }
  for(const y of v)f.set(y,(f.get(y)||0)+1);
  return {s,v,f};
 });
 return rows.filter(r=>r.f.size===n && r.v.every((_,x)=>
  rows.some(w=>w!==r&&w.f.get(w.v[x])===1))).map(r=>r.s);
}
for(const [k,Q] of [[3,13],[4,17],[5,67],[6,223],[7,431]]){
 for(let q=(1<<k)+1;q<Q;q++)if(necessary(k,q).length)throw Error([k,q]);
 if(!necessary(k,Q).length)throw Error([k,Q]);
}
```
This supplies a fixed-vs-feedback separation for the distinct-address constraint, not a statement about actual prime masks.
