# One-tag permutation towers: the two missing padding sizes

Work in the **one-tag marked permutation class** of [the binary-after-first-pass theorem](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md). A type is an ordered list of tree arities ≥2, the empty list has one leaf, and the leaf count is the product of the arities. Each pass prepends multiplicity m whenever m≥2 copies of one type merge; singleton types stay put. Use the height of this canonical tower, counting strict steps. [Euler proved rigidity at the minimum 2^h and gave height padding with a *separate* tag](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md). With one shared tag the padding does not behave the same way.

**Exact one-tag feasibility.** For h≥3, height h is attainable on exactly L leaves iff L=2^h or L≥2^h+3. The sizes 2^h+1 and 2^h+2 are impossible. Height two is attainable at L=4 and all L≥6 (missing only 5 above its minimum); height one is attainable at all L≥2 and height zero at all L≥1. In particular the largest height at a given L misses floor(log₂ L) precisely at L=5 and L=2^h+1, 2^h+2 for h≥3, and there it is just one smaller.

## Rigidity beyond the minimum

For h≥2 and 2^h≤L<3·2^(h−1), a height-h multiset is exactly the minimum all-binary witness plus arbitrary padding by **non-all-binary** types. The witness has two empty lists and one copy of each all-2 list of lengths 1,…,h−1. The empty list itself is considered all-binary here.

Indeed height h forces, immediately after pass one, some binary chain to have two copies of an initial type t and one copy of each next h−2 types. This is exactly the preceding carry-run criterion. Their leaf cost is at least

    |t| (2 + 2 + 4 + ··· + 2^(h−2)) = |t| 2^(h−1),

with the sum over later entries empty for h=2. The duplicated t must have a nonempty arity list: the first pass cannot create an empty list, and two empty lists could not be parked. If L<3·2^(h−1), the only possibility is |t|=2, hence t=(2). For its first-pass duplication there must be exactly two original empty lists and exactly one parked (2). The next required type (2,2) cannot have been created from (2) because there was just one parked (2). Induction forces exactly one parked copy of every longer required all-binary type. Any longer all-binary type would have at least 2^h leaves, exceeding the remaining budget. No non-all-binary input can create a purely binary output: merging only prepends an arity and never removes the nonbinary one. This proves the entire characterization.

The least possible nonbinary padding weighs three leaves. For any residual m≥3 simply add one isolated type (m); it never merges with the binary witness. The exceptional size six at height two is realized by three empty lists and one (3): the first pass leaves two copies of (3), and the second merges them. Single types realize height zero, while L copies of the empty type realize height one for L≥2. For a forbidden top height at L≥9, use the witness one height lower and a single nonbinary padding type. At L=5 use the height-one construction.

## Count the narrow-band starts

For 0≤s<2^(h−1) let L=2^h+s. Write a(n) for the number of ordered multiplicative factorizations into arities ≥2, with a(1)=1. Then a(n)=Σ_(d|n,d≥2) a(n/d). The number of height-h initial multisets in this band is the coefficient of z^s in

    ∏_(n≥3) (1−z^n)^(-a(n)+1_{n is a power of 2}).

In particular the first coefficients at s=0,1,2,3,4,5,6,7 are 1,0,0,1,1,1,4,2 when the bandwidth includes those values. The four at s=6 are the three ordered types (6),(2,3),(3,2), and the multiset of two (3)'s. The location of the holes is thus an arity-list constraint, not a failure of the logarithmic height bound.

This is the canonical finite tower in the given tagged class; it does not characterize abstract loops in arbitrary groups. The replay enumerates all 250,435 ordered-type multisets of total leaf count 1…31 and checks both the height spectrum and narrow-band rigidity.

```js
const MAX=31,types=[];
function visit(a,w){
 types.push({k:a.join(','),w});
 for(let i=2;w*i<=MAX;i++)visit([...a,i],w*i);
}
visit([],1);types.sort((a,b)=>a.w-b.w||a.k.localeCompare(b.k));
function ht(cnt){
 let m=new Map(cnt),h=0;
 while([...m.values()].some(v=>v>1)){
  const n=new Map();
  for(const [k,v] of m){const t=v===1?k:String(v)+(k?','+k:'');n.set(t,(n.get(t)??0)+1);}
  m=n;h++;
 }
 return h;
}
const max=Array(MAX+1).fill(0),counts=Array(MAX+1).fill(0),near={};
let total=0;
function check(L,m){
 if(!L)return;
 const h=ht(m);max[L]=Math.max(max[L],h);counts[L]++;total++;
 const q=Math.floor(Math.log2(L));if(q<2||L>=3*2**(q-1))return;
 const pure=[...m].filter(([k])=>!k||k.split(',').every(x=>x==='2'));
 const want=new Map([['',2]]);
 for(let j=1;j<q;j++)want.set(Array(j).fill('2').join(','),1);
 const rigid=pure.length===want.size&&pure.every(([k,v])=>want.get(k)===v);
 if((h===q)!==rigid)throw Error('near-rigidity');
 if(rigid)near[L]=(near[L]??0)+1;
}
function walk(i,L,m){
 check(L,m);
 for(let j=i;j<types.length;j++){
  const {w,k}=types[j];if(L+w>MAX)break;
  m.set(k,(m.get(k)??0)+1);walk(j,L+w,m);if(m.get(k)===1)m.delete(k);else m.set(k,m.get(k)-1);
 }
}
walk(0,0,new Map());
for(let L=1;L<=MAX;L++){
 const h=Math.floor(Math.log2(L));
 const expect=L===5||h>=3&&(L===2**h+1||L===2**h+2)?h-1:h;
 if(max[L]!==expect)throw Error('height-spectrum');
}
console.log({total,near});
```
