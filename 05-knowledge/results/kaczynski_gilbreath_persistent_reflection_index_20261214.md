# A cap-free persistent index for every Gilbreath cooling deadline

[The capped first-entry index](https://github.com/eliottcassidy2000/abstract-structures/commit/b8365b7af4891787c687674515f726f3f05da958) avoids enumerating reflected branches, but its bound is linear in the maximum driver. The exact inverse has a shared substring representation that removes the cap cost too. No assumption on primes or periodicity is used.

**Theorem.** Let c_1,…,c_n be nonnegative integer drivers, acting by x↦|x−c_i|. Let the terminal target have an indexed binary word of length M≥1, meaning all heights ≥M fail. Set L=M+Σc_i. Starting from that word, an exact persistent index for every suffix uses O(n log²(L+1)) additional storage and operations on O(log(L+1))-bit integers. At any suffix, membership, interval count, parity-restricted interval count, or select by rank takes O(log(L+1)) operations on such integers. In particular binary, singleton and target-interval queries remain polynomial in the binary-encoded driver input even if the number of successful-height intervals is exponential.

## The exact gluing law

If W is the suffix acceptance word, pad W with zeros beyond its stored length. The word for prepending driver c is
```
reverse(W[1:c+1]) || W.
```
For x<c the new accepted bit is the old bit at c−x, taking values c,…,1 in that order. For x≥c it is the old bit at x−c, starting at zero. No bit at the seam is duplicated, and the length increases by c. This formula implicitly stores the entire preimage, including nonlinear excursions; it does not approximate it by a cap or an interval. The same substring law holds for any terminal label alphabet with a distinguished default outside the stored word.

## Persistent implementation and how much is read

Treat the word as a height-balanced binary concatenation tree with subtree lengths. Split a balanced rope at an integer index by following one root-to-leaf path and rejoining the off-path subtrees. Concatenation uses the usual AVL height-aware join: descend the taller spine and rebalance by local rotations. Both the height and join cost are O(log L); a split is bounded conservatively by O(log² L). A shared reversal flag represents a reversed view by exchanging its children and reversing each child on access. It introduces only a constant cost per visited node. Root persistence is by path copying; a copied substring and the original suffix may share subtrees. A large zero pad is built in O(log² L) from reusable length-2^j zero words, each obtained by gluing two references to the previous one. Two splits, padding, reversal and an outer join implement each tick; storing all the roots indexes all suffixes.

Store the two counts of ones at even and odd *relative* indices at every node. Concatenation swaps the right child's rails iff the left length is odd, and reversal swaps the rails iff the total length is even. These identities are the two marked boundary tests. A prefix count or a select follows one balanced-tree path and uses the aggregate of each skipped subtree. Interval count subtracts two prefix counts; unfiltered count adds the rails. Query heights above the stored length have zero acceptance. A given single interval target can be built in O(log² M) using the same doubling construction for constant runs.

The [sharp ternary fragmentation](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard_gilbreath_exact_cooling_deadline_20261213.md) with h hot drivers has 2^(h−1) isolated accepted even starts. The index stores them with only polynomially many records. The replay below checks membership and both parity ranks for 102,769 starts on 1,500 test instances, select on all successes, and the ternary counts through 160 hot drivers using exact integers. This removes the representation bottleneck for querying an actual finite prime diagonal. It does not bound any prime deadline.

Three archive draws informed the encoding: [path reversal in the tournament transfer matrix](https://github.com/eliottcassidy2000/math/commit/ac3461fc9d470e8a628fe6df7b1b1e48e8c4cebd), [the compressed lonely-runner witness count](https://github.com/eliottcassidy2000/math/commit/6be4defb76e819171919798775453b67e6a6acb5), and [coordinate orbits of marked Lattès blowup forests](https://github.com/eliottcassidy2000/math/commit/50f80899e1f98d1e8f4edecbceec512943d2c909). The common useful move is to keep the named gluing seam, then count or query without expanding all branches; only the explicit reflection law proves the algorithm here.

### Exact JavaScript replay

```js
const bit = v => ({len:1n,h:1,a:[BigInt(v),0n],v});
const ZERO=bit(0), ONE=bit(1);
const h=x=>x?.h??0, L=x=>x?.len??0n; 
function node(l,r){if(!l)return r;if(!r)return l;const q=Number(l.len&1n);return {l,r,len:l.len+r.len,h:1+Math.max(l.h,r.h),a:[l.a[0]+r.a[q],l.a[1]+r.a[1-q]]};}
function rev(x){if(!x?.l)return x;return {...x,rev:!x.rev,a:x.len%2n?x.a:[x.a[1],x.a[0]]};}
function kids(x){return x.rev?[rev(x.r),rev(x.l)]:[x.l,x.r];}
function bal(l,r){
 if(h(l)>h(r)+1){let [a,b]=kids(l);if(h(a)>=h(b))return node(a,node(b,r));let [c,d]=kids(b);return node(node(a,c),node(d,r));}
 if(h(r)>h(l)+1){let [a,b]=kids(r);if(h(b)>=h(a))return node(node(l,a),b);let [c,d]=kids(a);return node(node(l,c),node(d,b));}
 return node(l,r);
}
function join(l,r){if(!l||!r)return l??r;if(h(l)>h(r)+1){let [a,b]=kids(l);return bal(a,join(b,r));}if(h(r)>h(l)+1){let [a,b]=kids(r);return bal(join(l,a),b);}return node(l,r);}
function split(x,n){if(n<=0n)return [null,x];if(n>=L(x))return [x,null];let [a,b]=kids(x);if(n<L(a)){let [c,d]=split(a,n);return [c,join(d,b)];}let [c,d]=split(b,n-L(a));return [join(a,c),d];}
function zeros(n){let p=ZERO,out=null;while(n){if(n&1n)out=join(out,p);n>>=1n;if(n)p=node(p,p);}return out;}
function from(s){let x=null;for(const c of s)x=join(x,c==='1'?ONE:ZERO);return x;}
function pull(x,c){if(c===0n)return x;const rest=split(x,1n)[1];let [p]=split(rest,c);p=join(p,zeros(c-L(p)));return join(rev(p),x);}
function prefix(x,n,rail){if(n<=0n||!x)return 0n;if(n>=L(x))return x.a[rail];let [l,r]=kids(x);return prefix(l,n,rail)+prefix(r,n-L(l),rail^Number(L(l)&1n));}
function get(x,i){return i>=0n&&i<L(x)&&prefix(x,i+1n,Number(i&1n))>prefix(x,i,Number(i&1n));}
function select(x,k,rail){if(k<0n||k>=x.a[rail])throw Error('rank');if(!x.l)return 0n;let [l,r]=kids(x);if(k<l.a[rail])return select(l,k,rail);return L(l)+select(r,k-l.a[rail],rail^Number(L(l)&1n));}
function check(){let seed=20261214;const rng=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;};let tests=0;for(let it=0;it<1500;it++){let w=Array.from({length:1+rng(8)},()=>rng(27)), t=Array.from({length:1+rng(15)},()=>rng(5)<2?'1':'0').join(''), root=from(t);for(let j=w.length-1;j>=0;j--)root=pull(root,BigInt(w[j]));let seen=[[],[]];for(let x=0;x<Number(L(root))+2;x++){let y=x;for(let c of w)y=Math.abs(y-c);let hit=t[y]==='1';if(get(root,BigInt(x))!==hit)throw Error('membership');if(hit)seen[x&1].push(x);for(let rail=0;rail<2;rail++)if(prefix(root,BigInt(x+1),rail)!==BigInt(seen[rail].length))throw Error('rank');tests++;}for(let r=0;r<2;r++)for(let j=0;j<seen[r].length;j++)if(select(root,BigInt(j),r)!==BigInt(seen[r][j]))throw Error('select');}
 for(let n=1;n<=160;n++){let x=ONE,c=2n;for(let j=0;j<n;j++,c*=3n)x=pull(x,c);if(x.a[0]!==2n**BigInt(n-1)||x.a[1]!==0n)throw Error('ternary');}
 return tests;}
console.log(check());
```
