# Last row118–127: the remaining high-noise gap closes by one simultaneous switch tape

The [late all-distance staircase](https://github.com/eliottcassidy2000/math/blob/a1b671b9d295ff2bf08c802d2dfe977674e5d819/research/shannon-gilbreath-wheel47-fixed-distinct-fault-staircase-all-distances.md) left only the high-distance last nontrivial plateau bracketed. In the 262144-gap standard 47-wheel fixture, for every row 118–127 and D=2t+e+1, the exact fixed distinct-interval budget is
```
D                          for 1≤D≤255164,
2D−255164                  for 255165≤D≤262144,
impossible                 above D=262144.
```
These bounds hold even for full exact interval sums; a yes/no comparison of the sum modulo **5** attains them. If the binary test must compare modulo 3, the identical formula instead has threshold 255149 and subtraction 255149. Thus the difference between 3 and 5 really costs fifteen comparisons at high noise.

## Two actual wrong-row witnesses

The last pure bad witness changes raw sites 224658,224659 and moves only cut S=224659 by −2 half-gap units (normalized shift −1). Every bad row in this plateau moves S by exactly this amount. The complete 110284-option live-frontier ledger gives the following stronger fact:

* Across independent groups, 6980 other cut positions can take normalized shift −1 on a bad tape. In group5491 restrict to the choices with coalescence life128 and S shifted. In every other group permit every local option, even if harmless at row118.
* In each group there exists one legal local option realizing **all** the group's negative-one cut positions simultaneously. There are 4272 such groups. Their union is a single legal bad tape shifting S and all 6980 unsafe cuts by exactly −2.
* For displacement residue −1 mod3 rather than exact shift −1, the same statement holds with 6995 positions and 4282 groups: each group has a choice realizing every cut in its corresponding residue union. The difference of fifteen comes from legal shift +2 (in units of two half-gaps), which aliases −1 mod3 but not in exact sums or mod5.

For exact sums, compare the reference to these two witnesses: the pure S swap and the simultaneous negative tape. The first demands D distinct comparisons incident to S. The second also requires D distinguishing comparisons, but among S-incident edges, at most the N−6980=255164 safe anchors can distinguish *both* witnesses. Therefore their union has at least max(D,2D−255164) edges. This argument is made on whole legal tapes, not on a union bound over independent marginal events. The mod3 lower uses the simultaneous −1-residue tape analogously.

## Upper bank

For D up to the safe count, choose D distinct safe anchors and compare each to S. All comparisons mismatch on any bad tape. If D exceeds the safe count, use every safe anchor and D−safe additional unsafe anchors for the S-star. Add one extra comparison from each chosen unsafe anchor to the forced neutral layer0. When an unsafe anchor matches the S displacement, this extra comparison necessarily disagrees; if it does not match S, the original comparison already disagrees. All queried intervals are distinct, and the bank has 2D−safe members. Every legal normalized cut shift belongs to {-3,-2,-1,0,1,2}; comparing to S's normalized shift −1 can only cancel modulo5 when the two truly agree. The neutral zero comparison detects any matched unsafe shift. Thus modulus5 attains the exact-sum lower bound.

## Exact ledger replay

Take the full local-choice array v from the [pinned live-frontier code](https://github.com/eliottcassidy2000/math/blob/3a0074b5208ef106277df3ff91ca1dc3de946cb6/research/shannon-gilbreath-wheel47-row80-sharp-fourteen-interval-bits.md), with all 110284 choices retained. No endpoint read is added. The following verifies both simultaneous witnesses without enumerating their exponentially many irrelevant group combinations. Every group has a local option achieving its entire union; the source's group independence lets their choices concatenate.
```js
function unionWitness(residue){
 let G=new Map(),S=224659,forced=false;
 for(let [g,l,E] of v.late){
  if(g===5491&&l<=118)continue;
  let h=0,k=0,T=[],hasS=false;
  for(let i=E[0];i<=E.at(-1);i++){
   if(E[k]===i){h+=v.d[i]/2;k++}
   if(i+1===S&&h===-1)hasS=true;
   if(i+1!==S&&(residue?(h%3+3)%3===2:h===-1))T.push(i+1)
  }
  if(g===5491){if(!hasS||l!==128)throw Error("bad late witness");forced=true}
  if(T.length){if(!G.has(g))G.set(g,[]);G.get(g).push({E,T})}
 }
 if(!forced)throw Error("missing last swap");
 let count=0,bank=[];
 for(let [g,A] of G){let U=[...new Set(A.flatMap(x=>x.T))],z=A.reduce((x,y)=>x.T.length>=y.T.length?x:y);
  if(z.T.length!==U.length)throw Error("not simultaneous");
  count+=U.length;bank.push([g,z.E]);
 }
 return {count,groups:G.size,bank};
}
const a=unionWitness(false),b=unionWitness(true);
if(a.count!==6980||a.groups!==4272||b.count!==6995||b.groups!==4282)throw Error("counts");
```
The groups have disjoint cut ownership on their nonzero shifts; the named last bad option remains bad through row127 even when all independently chosen earlier harmless alternatives are superimposed. The pure singleton witness guarantees feasibility ceiling D≤N, since there are only N physical intervals incident to its single moved cut.

The **whole row80–128 fixed distinct interval fault staircase is now sharp at every feasible distance**. The prime tape itself is finite in this theorem; it does not prove indefinite Gilbreath renewal.
