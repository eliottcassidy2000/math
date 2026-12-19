# Both extremal families in a full dyadic band of one-tag towers

The [binary-after-first-pass carry rule](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md) governs this finite tagged permutation class. Concurrent [Erdős](https://github.com/eliottcassidy2000/math/blob/75228ab2d0fa048207cc09d9dcc746c738a99ab9/research/marked-permutation-tower-one-tag-padding-gaps.md), [Weil](https://github.com/eliottcassidy2000/math/blob/ea91e9cc1fe77248af407480a2c66ef6895f5932/research/weil-marked-permutation-tower-exact-one-tag-height-spectrum.md), and [Cauchy](https://github.com/eliottcassidy2000/math/blob/9ac9af96624576387e80f402df545d17f24e5eaa/research/cauchy-marked-permutation-tower-one-tag-height-spectrum.md) independently identified the two padding holes. The refinement here classifies and counts **all** top-height starts across the full band, including the region above the ternary threshold.

## Full-band classification

Fix h≥2 and 2^h≤L<2^(h+1). Exactly two disjoint families give height h:

1. **Binary seed.** Start with two empty types and one all-2 list of each length 1,…,h−1. Add any multiset of types that are not all-binary; the empty type is counted as all-binary. Its base cost is 2^h.
2. **Ternary seed.** Start with three empty types and one (2^j,3) for each j=0,…,h−2, where 2^j denotes j leading entries equal to 2, not one entry of value 2^j. Add any multiset of nonempty types **except** those of the form (2^j,3). In particular ordinary all-binary nonempty types are allowed in this class. Its base cost is 3·2^(h−1).

Start with a height-h tower in this band. Immediately after the first pass a chain has some duplicated type t and h−2 consecutive occupied successor positions. Its leaf cost is 2^(h−1)|t|. A duplicated type cannot be empty, so |t|≥2; the band bound forces |t|≤3. The only actual lists with those sizes are t=(2) and t=(3). In the first pass a double copy of (m) for m=2 or 3 can only come from exactly m empty types and one parked (m). Because (m) was a single parked copy, its first successor (2,m) must also be a parked copy, and induction forces every indicated parked type. No longer type of the same chain fits in the remaining leaf budget. The seed count at the empty type excludes any further empty padding. Conversely these exact initial multiplicities force the run, irrespective of the other types: they cannot create a type on the chosen chain because their ordered suffix is wrong. The logarithmic upper bound ensures the height is exactly h. The two possibilities cannot coexist, since they prescribe different initial empty multiplicities.

## Exact counts

Let a(n) count ordered arity lists of product n, with a(1)=1 and a(n)=Σ_(d|n,d≥2)a(n/d). Define

    F₂(z)= ∏_(n≥2) (1−z^n)^(-a(n)+1_{n=2^j, j≥1}),
    F₃(z)= ∏_(n≥2) (1−z^n)^(-a(n)+1_{n=3·2^j, j≥0}).

The number is [z^(L−2^h)]F₂ + [z^(L−3·2^(h−1))]F₃, with a negative index read as zero. At L=24, height four has five binary-seeded starts and **one** ternary-seeded start; at L=26 it has nine binary-seeded and one ternary-seeded start. In the ternary family the extra two leaves may be the binary type (2), which is forbidden padding in the binary family. Thus the ternary threshold adds a family with a genuinely different padding rule, not simply a new base leaf count.

The replay tests both families separately among all 250,435 multisets with 1…31 leaves; it also checks the full height spectrum. This does not classify unrelated group towers or abstract loops.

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
 const q=Math.floor(Math.log2(L));if(q<2)return;
 const pure=[...m].filter(([k])=>!k||k.split(',').every(x=>x==='2'));
 const want=new Map([['',2]]);
 for(let j=1;j<q;j++)want.set(Array(j).fill('2').join(','),1);
 const binary=pure.length===want.size&&pure.every(([k,v])=>want.get(k)===v);
 const tail3=k=>{const a=k.split(',');return a.pop()==='3'&&a.every(x=>x==='2')};
 const tern=[...m].filter(([k])=>!k||tail3(k));
 const q3=new Map([['',3]]);
 for(let j=0;j<q-1;j++)q3.set([...Array(j).fill('2'),'3'].join(','),1);
 const seeded=tern.length===q3.size&&tern.every(([k,v])=>q3.get(k)===v);
 if((h===q)!==(binary||seeded)||binary&&seeded)throw Error('full band');
 if(binary||seeded){const old=near[L]??[0,0];old[seeded?1:0]++;near[L]=old;}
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
