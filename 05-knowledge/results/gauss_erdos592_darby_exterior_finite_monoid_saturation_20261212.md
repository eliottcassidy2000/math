# Finite commutative monoid and saturating exterior readers fail on Darby's actual host

Follow-up to [Shannon's ordered finite-group exterior fingerprints](https://github.com/eliottcassidy2000/math/commit/38f42c3fa3f9ef79c0c837d7ac7987e1198ff2cc) and the [seven-batch ordinal lift](https://github.com/eliottcassidy2000/math/blob/cb7ad4bf7ffc8e8e7a044a51265447bc3c187b0a/research/erdos592-darby-interior-palette-ordinal-lift.md) on Γ₁ and G_(ω³) in [Darby's paper](https://doi.org/10.1006/jctb.1999.1903).

**Theorem.** A finite palette reading the exact numeric labels and marks of the three complete interior words and the six exterior words evaluated in *any fixed finite commutative monoid* still produces a monochromatic triangle on the actual ordinal host. It may simultaneously read ordered exterior products in arbitrary fixed finite groups and the counts of ordinary marks, triangle marks, and boxes, clipped at arbitrary finite cutoffs depending on the three interior words. More generally an arbitrary finite monoid works in place of the commutative monoid whenever it has an ideal that is a group and a fixed finite complete-block program has image in that ideal and can be realized with arbitrarily large selector labels. A persistently reachable absorbing reset is the simplest noncommutative example of the latter. A program that reaches the ideal only by using small absolute selector labels is not sufficient. A practical sufficient test is that its powers within each ω² block are already in their eventual periodic ranges, so sufficiently large selections with the same residues give the same monoid values.

## Force each exterior word into its stable part

For a commutative monoid write U,T,B for the mark images and restrict to the submonoid they generate. Choose positive exponents r_U,r_T,r_B so that each corresponding power is idempotent and lies in the periodic part of its cyclic submonoid. Set e=U^(r_U)T^(r_T)B^(r_B). It is idempotent. Each element eU,eT,eB is invertible within eM (whose identity is e): for instance (eU)^r_U=e since e already contains the idempotent U^(r_U). Hence eM is a finite group. The map m↦em is a monoid homomorphism to it. If an exterior word has at least r_U,r_T,r_B occurrences of its marks, it contains their product e as a commutative factor, so multiplying the word's monoid value by e does not change it. In particular a single sufficiently large complete spare block, or several blocks, puts its value in eM. This includes saturation genuinely unavailable to a group-only read, such as a Boolean indicator that a mark has appeared.

The noncommutative version uses the same mechanism abstractly. If K is a two-sided ideal which is a group with identity e, then em and me are in K and em=(em)e=e(me)=me, so m↦em is again a homomorphism. Any product containing a factor in K lies in K, where the projection is the identity. No other finite monoid is claimed to have this property; checking that the group ideal is reachable by legal spare blocks is necessary in this argument. Using direct products combines any fixed finite collection of group and monoid effects.

## Retain the entire interior conflict while saturating the exterior

Use Shannon's programmed group lift with the projection above (also keeping any requested ordered group readings via direct product). In the seven-batch schedule every one of the six exterior runs of each of AB, AC and BC contains at least one programmable wildcard batch. The two A exteriors, four explicit B wildcard batches, and seven C batches have slots for complete spare blocks. In particular a spare may follow the closing of B's active block in its penultimate batch; this is outside its exact itinerary. The replay checks the projection pattern independently, including when q=0.

In each wildcard slot first put enough complete blocks to meet all saturation thresholds needed for the three pairs being constructed, and put a complete-block word with image in K if using the general monoid. Keep the block's designated congruences for Shannon's projected group as needed, or record its chosen group value and compensate by a subsequent spare program. In the group lift, spare programs can have any value in the mark-generated subgroup. This freedom therefore compensates the extra block while preserving the exact target fingerprint of that batch. Concretely, before the top selector one fixes the number of required extra blocks, the power-residue choices for their marks, and a compensation program. The actual labels can then all be chosen arbitrarily large in those residue classes, as in Shannon's countdown. Extra terminal blocks come in neutral packets. Lower bounds on counts depend on the three chosen interior observations and are just three finite numbers for each pair; increasing the number of preprogrammed blocks never changes any prescribed interior mark or box separator. Every programmed group tuple is then an **actual** monoid tuple by the stable-part argument, not just an image of it.

After preparing the slots, the exterior algebra values are the same fixed tuple for AB, AC and BC. The clipped counts are their respective prescribed caps, hence depend only on their own interior word type. Thus all three effective colors now depend only on their E(s,j) interior type. For p>q and k≥1 on the allowed arithmetic subprogression of Shannon's argument, the triangle reads E(p,k), E(q,p−q), E(q,p−q). If S_s is the set of its colors as j varies, avoiding a monochromatic triangle demands S_q not be contained in S_p for every q<p. Infinitely many s and only finitely many subsets give a contradiction.

## Joint read with exact numeric interior labels and type-adaptive cutoffs

The same-day [Riemann exact-label extension](https://github.com/eliottcassidy2000/math/commit/9fe7e4d5e2067ca3b1f8d0c6717961eeded1142a) makes the following extra combination possible. Fix the finite shift graph for the palette size and restrict its parameters to multiples of the order L of the projected ordinary mark. It uses only finitely many E(s,j) types. Before thinning numeric labels, take the maximum of all shape-dependent exterior cutoffs over these finitely many types, separately for each count, and use the preceding saturation for every potentially needed witness. Each possible type now has prescribed capped reads and the same projected exterior tuple, irrespective of the actual interior coordinates. Thus it defines an ordinary finite coloring of increasing tuples of interior coordinates on the positive multiples of L; assign a default color to tuples not realized by an edge.

Ramsey thinning simultaneously homogenizes the finitely many arities. The active block's selector starting the right interior run must be congruent to its length modulo L, but both possible lengths, p and p+k, are multiples of L. Therefore it too can be chosen from the thinned alphabet, high enough above all already chosen labels. All other numeric constraints are in exterior positions or impose just a finite lower bound. Replaying the winning shift seam now yields a genuine monochromatic triangle with all those exact interior labels and type-adaptive clipped exterior counts. Cutoffs depending on the actual numeric interior labels instead of their fixed marked type are not included.

This rules out bounded commutative counters, including adaptive clipping thresholds indexed by exact interior **word shape**, and the stated class of persistently reachable noncommutative reset automata. Uncapped exact exterior lengths, arbitrary ordered finite monoids without a reachable group ideal, numerical labels, and unrestricted colorings are not resolved here.

```js
const ok=x=>{if(!x)throw Error("failure")};
let runs=0, powers=0;
for(let q=0;q<8;q++)for(let p=q+1;p<=9;p++)for(let k=1;k<=9;k++){
 const d=p-q,F=(v,m,n=1)=>Array.from({length:n},()=>[v,m]);
 const w=[...F("a","W"),...F("b","W"),...F("a","u",k),...F("b","W"),
 ...F("c","W"),...F("b","u",d),...F("c","W"),...F("b","u",q),...F("b","t"),...F("b","u",q),...F("c","W"),...F("b","u",d),...F("c","W"),
 ...F("a","u",d),...F("c","W"),...F("a","u",q),...F("a","t"),...F("a","u",q),...F("c","W"),...F("a","u",d),...F("c","W"),
 ...F("b","W"),...F("a","u",k),...F("b","W"),...F("a","W")];
 for(const [a,b] of ["ab","ac","bc"]){
  const h=[];for(const [x,m] of w)if(x===a||x===b){
   if(h.at(-1)?.[0]===x)h.at(-1)[1]+=m;else h.push([x,m]);
  }
  ok(h.length===9);
  for(let i of [0,1,3,5,7,8]){ok(h[i][1].includes("W"));runs++;}
  for(let i of [2,4,6])ok(!h[i][1].includes("W"));
 }
}
// A commutative example that cannot be expressed by a group read:
// saturated counters with an independent periodic component.
for(let cap=1;cap<=6;cap++)for(let period=1;period<=6;period++){
 const val=x=>[Math.min(cap,x),x%period].join(",");
 const B=3*cap*period;
 for(let a=0;a<=B;a++)for(let b=0;b<=B;b++){
  if(a>=cap)ok(val(a)===val(a+period));
  if(a>=cap||b>=cap)ok(val(a+b)===val(a+b+period));
  powers++;
 }
}
console.log({runs,powers});
```
