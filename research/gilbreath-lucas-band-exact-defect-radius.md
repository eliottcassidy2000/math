# How many cap-three marks must change to flip a Gilbreath apex?

Start with the [cap-three interval polynomial](https://github.com/eliottcassidy2000/math/commit/9a52b512f075feb833733ab4338f4708ae21315d), the [fixed-length Lucas band](https://github.com/eliottcassidy2000/math/commit/c8275767cd0f4728c4504ca8832efb25c0b3f489), and the [atlas cut-path decoder](https://github.com/eliottcassidy2000/abstract-structures/commit/3c339a07f5077d0805ba841336bb4e11ed93fc5a). The general cut path prices completions. A fixed-length Lucas band admits a shorter exact expression: a cheapest bad perturbation can be specified by just **two endpoints**, plus the cold marks they enclose.

## The exact radius from a fully specified row

Let n be the width, a the interval length, and m=n−a. Write z_i=1 for an extreme mark and z_i=0 for a cold mark. The high bit H(z) is the XOR of the length-a interval products starting at submasks of m. Work from a fixed baseline z and vary the marks by flips, keeping top parity and the cap-three alphabet. For each hull [i,j] define
```
U(i,j) = {i,j} ∪ {cold positions in [i,j]}.
lo     = max(0, j−a+1, previous_cold_before_i + 1).
hi     = min(m, i, next_cold_after_j − a).
```
Use boundary sentinels −1 and n for the external cold positions. Say the hull is active when there are an odd number of submasks of m in [lo,hi].

**Theorem.** The minimum number of flips that changes the apex high bit is the minimum cardinality of U(i,j) over active hulls. Flipping all marks in any minimizing U(i,j) attains the minimum. With nonnegative site prices, minimize the sum of its prices and then its cardinality to break ties. If a mark is immutable, take its price infinite.

Expand H(z+u)−H(z) over F₂. The coefficient of a nonempty product indexed by T counts intervals that contain T and have no unflipped cold mark inside. In particular all cold marks between min T and max T must lie in T. Removing warm interior indexes does not change that coefficient: it changes neither the hull nor the required cold sites. Thus every nonzero coefficient has a representative U(i,j) of at most its price and size. The allowed interval starts are exactly [lo,hi] above. Any output-changing set contains a nonzero coefficient, giving the lower bound. At a minimizing set no proper subset can have a nonzero coefficient of smaller price or equal price and smaller size. Evaluating on its indicator therefore toggles the bit. The same reasoning works even when some prices vanish.

One can test the start parity without listing any submasks. If m>0, let b be its least set bit. In sorted order the submasks pair as (s,s+b) for base submasks s without bit b. The parity of submasks ≤x is one exactly when floor(x/b)·b is a submask of m that does not contain bit b. Negative x gives zero; m=0 gives a single start at zero. Two prefix reads give each interval parity. With prefix counts or weights, the exact nearest perturbation therefore takes O(n²) word operations and O(n) auxiliary space, independent of the number of surviving Lucas starts.

## The prime corner at 63,645: six certified cold marks must fail

Use the [42-site certified cap row](https://github.com/eliottcassidy2000/math/commit/94fdb09c94fdb822ae50484e40dddde28283ba80) with its four intervals of length 36 starting at 0,2,4,6. Each odd cap-one site is a pinned cold mark. The intervals contain respectively **8, 7, 7, 6** such marks. Thus if any five of those cap-one certificates are discarded, the apex is still zero for every completion respecting the remaining caps, fixed parity, and the overall cap-three alphabet. Six is sharp **within this relaxed box**: release sites 6 through 11 and set every assignable mark extreme. Sites 1 and 4 stay pinned cold. Only the interval starting at 6 survives, so the relaxed apex becomes 2.

There is no claim these six changes can come from changing actual primes or earlier rows. This is a quantified safety margin for the local prime certificate. The known all-depth problem is distinct from finite certificates (compare the [large finite verification](https://arxiv.org/abs/2510.06688)); it still requires control of the true cap and cold marks at arbitrarily large heights.

## Replay

For 3,586 complete mark words and interval lengths of widths at most eight, compare the endpoint rule with exhaustive flipping. The prime-row check audits the four protected counts.
```js
function pref(m,x){
 if(x<0)return 0;if(!m)return 1;
 const l=m&-m, b=x&-l;
 return +((b&l)===0&&(b&~m)===0);
}
const range=(m,l,r)=>l<=r?(pref(m,r)^pref(m, l-1)):0;
function high(n,a,z){let out=0;const m=n-a,mask=(1<<a)-1;
 for(let s=m;;s=(s-1)&m){const b=mask<<s;out^=+((z&b)===b);if(!s)break;}return out;}
function near(n,a,z){
 const m=n-a, L=Array(n),R=Array(n), B=[0], bit=i=>z>>i&1;
 let q=-1;for(let i=0;i<n;i++){L[i]=q;if(!bit(i))q=i;B.push(B[i]+1-bit(i));}
 q=n;for(let i=n-1;i>=0;i--){R[i]=q;if(!bit(i))q=i;}
 let best=n+1,h=0;for(let i=0;i<n;i++)for(let j=i;j<n;j++){
  if(!range(m,Math.max(0,j-a+1,L[i]+1),Math.min(m,i,R[j]-a)))continue;
  const score=B[j+1]-B[i]+bit(i)+(i===j?0:bit(j));
  if(score>=best)continue;best=score;h=(1<<i)|(1<<j);
  for(let x=i+1;x<j;x++)if(!bit(x))h|=1<<x;
 }return [best,h];
}
function brute(n,a,z){const y=high(n,a,z);let best=n+1;
 for(let t=1;t<(1<<n);t++)if(high(n,a,z^t)!==y){let b=0;for(let q=t;q;q&=q-1)b++;best=Math.min(best,b);}
 return best;
}
let tests=0;
for(let n=1;n<=8;n++)for(let a=1;a<=n;a++)for(let z=0;z<(1<<n);z++){
 const [d,t]=near(n,a,z);
 if(d!==brute(n,a,z)||high(n,a,z^t)===high(n,a,z))throw Error([n,a,z,d,t]);
 tests++;
}
if(tests!==3586)throw Error(tests);
const cap=[0,1,0,0,1,0,1,1,1,1,1,1,3,3,3,3,3,3,3,3,3,2,2,2,2,2,2,3,2,2,3,2,3,3,3,3,2,2,2,2,2,3];
const gs=[0,2,4,6].map(s=>cap.slice(s,s+36).filter(x=>x===1).length);
if(gs.join()!=='8,7,7,6')throw Error(gs);
console.log(tests,gs);
```
