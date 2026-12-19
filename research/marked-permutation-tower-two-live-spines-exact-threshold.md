# Two live carry spines first coexist at seven half-rungs

In the [one-tag arity-list model](https://github.com/eliottcassidy2000/math/blob/75228ab2d0fa048207cc09d9dcc746c738a99ab9/research/marked-permutation-tower-one-tag-padding-gaps.md), fix a strict round h ≥ 2. A live spine is one merger at round h, not a second description of an identical merger. Write M=2^(h−1). One live spine first occurs at 2M leaves, a genuinely ternary one at 3M, but **two live spines require 7M**, not 4M, 5M or 6M. At equality their initial multiset is unique. This yields an exact all-size counting formula in terms of a small-support conflict relation.

## A round-h merger has an initial signature

Let t be its originating arity list (weight w(t), the product of its arities), and a ≥ 2 the first-round multiplicity of t. The signature is:

- exactly a copies of t at the initial stage;
- exactly one initial copy of each (2^j,a,t) for 0 ≤ j ≤ h−2, where 2^j here denotes a string of j entries equal to 2.

The suffix argument of the [binary-after-one-step theorem](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md) gives necessity. For sufficiency, (a,t) can be produced only from t and at most once; its parked copy therefore survives until this production. Repeat for each longer type along the spine. No unspecified multiplicity can trigger any earlier arrival on the named spine. It accounts for exactly a·w(t)·M leaves.

Distinct signatures are compatible iff their prescribed types are disjoint. A common origin would have to carry two different multiplicities (same origin and multiplicity define the same signature). An origin parked by another signature would need multiplicities ≥2 and 1 simultaneously. If two lists of parked types overlap, their heads (a,t) lie on the same leading-2 chain. If the heads are equal the signatures coincide. Otherwise the later head on that chain lies in the earlier parked list, starts with 2, and its immediate suffix, the later origin, also lies in the earlier parked list. This is the same conflict. Consequently the leaf costs of any compatible signatures add.

## The sharp two-spine floor

In units of M, each cost is an integer at least 2. Cost 2 forces (a,t)=(2,∅), and cost 3 forces (3,∅). They conflict. Cost 4 is (4,∅) or (2,(2)); the binary cost-2 spine conflicts with both, via its origin or its first parked type respectively. Cost 5 forces (5,∅) and also conflicts with cost 2. Thus no total ≤6 is possible, even with extra unused leaves. At total 7 the pair of costs 2 and 5 fails, and the costs 3 and 4 are compatible only for the ternary singleton origin paired with the binary size-two origin. These two disjoint signatures with no padding prove existence and uniqueness. The first instance, h=2, is three singleton types, two types (2), one (3), and one (2,2), for 14 leaves.

## General census

Let x be a formal leaf marker and y mark the number of live spines. For a weight budget B, keep signatures of cost ≤B. Give each a vertex s and join two vertices when they prescribe a common type. Write C_s for its prescribed type set, and d_s=a·w(t)·M. Let P(x)=∏_(u type)(1−x^w(u))⁻¹ be the unrestricted inventory product. Modulo x^(B+1) the bivariate counting series is

    P(x) · Σ_(I independent) (y−1)^|I| · x^(Σ_(s∈I)d_s)
                                     · ∏_(s∈I) ∏_(u∈C_s)(1−x^w(u)) .

Indeed, expand y^r=(1+(y−1))^r for an inventory with r live spines. A selected compatible family fixes its disjoint prescribed multiplicities, and cancels exactly their unrestricted factors. Substituting y=0 counts inventories whose round h is empty. In particular the single-spine sum counts inventories with a nonempty round h exactly up to 7M−1, and overcounts by exactly one at 7M. The height-exact count is the nonempty-round-h count minus the nonempty-round-(h+1) count.

This follows the same bookkeeping distinction as the [Rule 30 marked-source packet](https://github.com/eliottcassidy2000/math/blob/face65c72845094add3e95f3cf2c2433f49dbf15/research/rule30-run-end-early-slab-fixed-time-dyadic-rim-packet.md): named ancestry matters before projecting to a count. The signatures are exact here because each type has a unique productive suffix. Rule 30 has interfering source rows and does not inherit that property. The conclusion concerns marked permutation towers, not general automorphism towers or Rule 30's center.

## Replay

Exhaustive through 23 leaves, 22,554 multisets; the one pair at the first threshold is reproduced by simultaneous arity-list updates.

```js
const B=23, types=Array.from({length:B+1},()=>[]);types[1]=[""];
for(let n=2;n<=B;n++)for(let a=2;a<=n;a++)if(n%a===0)for(const t of types[n/a])types[n].push(a+":"+t);
const weights=types.flatMap((ts,n)=>ts.map(t=>[n,t]));
function rounds(xs){const R=[];for(;;){const C=new Map;for(const s of xs)C.set(s,(C.get(s)||0)+1);
 if(C.size===xs.length)return R;
 R.push(xs.length-C.size===0?0:[...C.values()].filter(c=>c>1).length);
 xs=Array.from(C,([s,c])=>c>1?c+":"+s:s);
}}
let checks=0;const first={}, census={};
function enumerate(left,i,xs,n){if(!left){const R=rounds(xs);checks++;
 for(let h=2;h<=R.length;h++)if(R[h-1]>1){
 if(n<7*2**(h-1))throw Error([n,h,xs]);
 if(first[h]===undefined)first[h]=[n,xs.slice()];
 if(n===7*2**(h-1))census[h]=(census[h]||0)+1;
 }return;}
 for(let j=i;j<weights.length&&weights[j][0]<=left;j++){const [w,t]=weights[j];xs.push(t);enumerate(left-w,j,xs,n);xs.pop();}}
for(let n=1;n<=B;n++)enumerate(n,0,[],n);
if(census[2]!==1)throw Error("witness");
console.log({checks,first,census});
```
