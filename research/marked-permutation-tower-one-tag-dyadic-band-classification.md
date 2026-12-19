# Exact one-tag tower heights and the two carry chains in a dyadic band

Consider the full automorphism tower in the [one-tag marked permutation class](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md). A type is an ordered arity list, its leaf count is the product of those arities, and an empty list is one leaf. Equal types merge in parallel. Fix h≥1 and a leaf budget 2^h≤L<2^(h+1). The [minimum-size rigidity result](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md) extends to an exact classification on this whole band, including the upper subband beyond the [independent one-tag padding census](https://github.com/eliottcassidy2000/math/blob/75228ab2d0fa048207cc09d9dcc746c738a99ab9/research/marked-permutation-tower-one-tag-padding-gaps.md).

**A height-h tower is precisely one of two disjoint families.** Choose q=2 or 3, take q initial singleton types, and park one copy of each of

    (q), (2,q), …, (2 repeated h−2 times, q).

For h=1 the parked list is empty. This uses q·2^(h−1) leaves. Any remaining leaves are an arbitrary multiset of types other than singleton or one of these parked types. No extra leaf tag is needed in this description.

## Why there are no other chains

Follow a last-step merger backwards, choosing an incoming type created at the immediately preceding step. Such a type is necessary or the merger could already have occurred. After the first step every merger is binary. Thus the first ancestor created on that path has size at most L/2^(h−1)<4, and at least 2. A creation of size 2 or 3 can only merge, respectively, two or three initial singleton types.

Each type is produced by a merger at most once. This follows by induction on arity length: it has one possible source, a merge of its unique suffix, and a fixed multiplicity for that merge. A suffix can have its initial group consumed once and can receive at most one newly produced copy; it can therefore merge at most once. In particular, when a type on the chosen path is produced at step j, its second copy at step j+1 cannot also have been produced earlier or at step j. It must be a single initial parked copy. If there were two parked copies they would already have been consumed on the first step. This forces exactly the chain above. Conversely the specified initial counts make that chain active for h steps, and no extra types can inject another copy into it from a different suffix. The leaf bound rules out h+1. The families are disjoint because their singleton counts differ.

## Exact one-tag height spectrum

At height zero one may start with a single full block; at height one use all L singleton types. For h≥2, any L≥2^h+3 is realized by the q=2 chain plus a single extra type (L−2^h), whose only arity is at least 3. The small exceptions are completely determined by the dyadic classification:

- L=2^h works with the binary chain.
- L=2^h+1 never has height h for h≥2. A spare singleton would spoil the only affordable initial chain.
- L=2^h+2 has height h only for h=2, where the three-singleton start and one parked (3) use six leaves. For h≥3 the ternary start is still too expensive, and the only extra one-tag type of size two is the already parked (2).

Thus a single tag attains every other admissible height. The missing heights are always the putative maximum at their given L.

## Counting every maximizer in the dyadic band

Let f(m) count ordered factorizations of m into factors ≥2, with f(1)=1. For each q define F_q to consist of the singleton and the named parked types in the display. The number of height-h starting multisets at L is

    Σ_(q∈{2,3}) [x^(L−q·2^(h−1))] ∏_(m≥1)(1−x^m)^(−f(m)+# {t∈F_q : size(t)=m}),

where a negative extraction index contributes zero. This is an ordinary colored-partition inventory; the forbidden colors are particular ordered arity lists, not all types of their sizes. For example at L=12 the two maximizers come from binary padding and the unpadded ternary chain, while at L=14 there are five. This is a classification within the marked centerless class, not a statement about arbitrary automorphism towers.

## Replay

Exhaustive parallel carrying compares the criterion on 8,564 starting multisets through L=20.

```js
const W=20,T=[];
function types(w,a=[]){
 if(w===1){T.push([a.join(","),a.reduce((s,x)=>s*x,1)]);return;}
 for(let j=2;j<=w;j++)if(w%j===0)types(w/j,[...a,j]);
}
for(let b=1;b<=W;b++)types(b);
T.sort((a,b)=>a[1]-b[1]);
function height(M){let ans=0;
 for(;;){let hit=false;const Q=new Map();
  for(const [u,k] of M){const v=k===1?u:k+(u?","+u:"");Q.set(v,(Q.get(v)??0)+1);hit||=k>1;}
  if(!hit)return ans;M=Q;ans++;
 }
}
function predicted(M,h){
 for(const q of [2,3]){
  if(M.get("")!==q)continue;let v=String(q),ok=true;
  for(let j=1;j<h;j++){if(M.get(v)!==1){ok=false;break;}v="2,"+v;}
  if(ok)return true;
 }
 return false;
}
let checks=0, result=[];
for(let L=2;L<=W;L++){
 const h=Math.floor(Math.log2(L));let n=0;
 const rec=(remaining,idx,M)=>{
  if(!remaining){const a=height(M)===h,b=predicted(M,h);if(a!==b)throw Error([L,[...M],a,b]);checks++;n+=a;return;}
  for(let i=idx;i<T.length;i++){const [a,w]=T[i];if(w>remaining)break;
   M.set(a,(M.get(a)??0)+1);rec(remaining-w,i,M);
   let c=M.get(a)-1;if(c)M.set(a,c);else M.delete(a);
  }
 };rec(L,0,new Map());result.push([L,h,n]);
}
console.log(checks,result);
```
