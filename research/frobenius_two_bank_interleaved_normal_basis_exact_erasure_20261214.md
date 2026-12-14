# Two interleaved normal-basis palettes, with exact erasure price in twice-odd degree

Use the [fixed-subfield trace criterion](https://github.com/eliottcassidy2000/math/blob/71b32b5e4fae96cc431c6ec61c697ab6a3bf08d6/research/frobenius_equivariant_marked_bank_obstruction_and_exact_palettes_20261214.md) and [Hardy's twice-odd minimum and full-palette erasure firewall](https://github.com/eliottcassidy2000/math/blob/fd0ccc08e1193d2383c414d51cdf3f7376010935/research/hardy_frobenius_two_bank_exact_twice_odd_palette_and_erasure_20261214.md). Work with two banks swapped by Frobenius φ, nonzero marks, and possibly a fresh equivariant decoder after a known deletion. The three nonzero labels in F₄ are compulsory; robust below always means robust to a single erased label outside this compulsory set.

**Results.** In every even degree e=2d the palette size 2^(d+1)−1 is sufficient without erasure. Size 2^(d+2)−5 is sufficient with the above erasure guarantee. The erasure size is **exact** when d is odd and also in degree four. The general even-degree numbers are upper bounds, not minimum claims. Neither result implements a directed tournament automorphism or a global absolute shtuka.

## 1. A single construction for all even degrees

In a Frobenius-rotated normal basis of F_(2^e), let E be the span of the even positions and O the span of the odd positions. Put S={1}∪E^×∪O^×. The two subspaces are swapped and complementary. The sum of the normal basis is nonzero and φ-fixed, hence is 1; thus 1 is in neither E nor O. The size is 2^(d+1)−1.

In every even subfield degree k|e the fixed vectors are k-periodic in this basis. Their even and odd parts separately stay k-periodic, giving complementary k/2-dimensional subspaces. When k≥4 a vector on either axis splits into two nonzero points of its own axis, while an off-axis vector splits into one of each. Zero uses two copies of 1. The k=2 restriction is precisely F₄^×. In every odd subfield degree k|e, use the 2k-periodic vectors. The k-shift exchanges their even and odd subspaces, so the trace 1+φ^k is injective on the k-dimensional even part and maps it onto the k-dimensional fixed subfield. Nonzero targets have nonzero preimages there and zero again uses the mark 1. This checks all fixed-subfield tests.

## 2. A second copy meeting only in the three compulsory marks

Write t=φ². Acting on E, t is a d-cycle and its module is F₂[t]/(t^d−1); the same holds on O. Choose B(t) in F₂[t] so that on each irreducible factor of t^d−1 one has B(t)≠0 and
```
B(t) ≠ (1+t)/sqrt(t).
```
Here the square root is in the finite residue field of that factor. This is possible by CRT: at t=1 the second forbidden value is again 0, and every other factor has at least four elements in its field. Repeated factors require only that these values be avoided modulo the distinct factors. Set T=1+t+φ B(t). It commutes with φ. Under the normal basis φ is the regular cyclic shift, so on any root λ of X^e−1, this polynomial in φ takes value 1+λ²+λ B(λ²)≠0. Thus T is invertible, including when roots are repeated, and T sends each fixed-subfield space to itself. T(1)=1 and T(S) passes exactly the same linear sum/trace tests as S.

The E and O components of T on E are (1+t)x and φB(t)x respectively. The second is injective, so T(E)∩E={0}. The first has a one-dimensional kernel (constant coordinates on the d-cycle), so T(E)∩O is the line through the sum of odd basis positions. By symmetry T(O)∩O={0} and T(O)∩E is the line through the sum of even positions. These two sums are swapped by φ, fixed by φ², and add to 1. Therefore S∩T(S)=F₄^× exactly. Any erasure outside F₄ touches at most one copy. In fact its entire Frobenius orbit is in at most one copy, and the other remains a valid stable palette. The union has 2(2^(d+1)−1)−3=2^(d+2)−5 labels.

## 3. Matching lower bound in twice-odd degree

Let d be odd and q=2^d. A nonzero target in F_q is fixed by φ^d, which swaps the two banks, so its two marks must form an unordered conjugate pair with the corresponding relative trace. Distinct pairs in any one trace fiber are disjoint. For each of the q−2 targets other than 0 and 1 there must be **two different pairs**: no label in those fibers is in F₄ and a lone pair fails if either label is erased. Target 1 already needs the two protected F₄ labels in its trace fiber. Target 0 needs at least its fixed mark 1. Different trace fibers are disjoint. The total is at least 4(q−2)+2+1=4q−5, matching the construction. In degree four, there must be a degree-four orbit (otherwise all marks lie in F₄); deleting one member requires dropping its four-member orbit, and the residual palette needs at least seven labels by the exact degree-four two-bank bound. Thus at least eleven, also attained.

## Finite replay

The following finds a B directly for even degrees 2–16 and checks the palette sizes, precise core intersection, and every proper and full subfield test. Its search is just a convenient small test, not needed for the general CRT proof. For example the exact robust sizes in degrees 2,4,6,10,14 are 3,11,27,123,507, while 59 in degree eight is only a certified upper bound.

```js

function model(e){
 let n=1<<e, mask=n-1, rot=(x,k=1)=>((x<<k)&mask)|(x>>(e-k));
 let E=Array.from({length:n},(_,x)=>x).filter(x=>!(x&0xaaaaaaaa));
 let U=new Set([mask,...E.slice(1),...E.slice(1).map(x=>rot(x))]);
 const check = S=>{
  if(!S.has(mask)||[...S].some(x=>!S.has(rot(x))))return false;
  for(let k=1;k<=e;k++)if(e%k===0){
    const V=[...S].filter(x=>rot(x,k===e?0:k)===x), W=new Set();
    if(k%2){for(let x of S)if(rot(x,(2*k)%e)===x)W.add(x^rot(x,k));}
    else for(let x of V)for(let y of V)W.add(x^y);
    if(W.size!==1<<k)return false;
  }
  return true;
 };
 for(let b=1;b<1<<(e/2);b++){
   const T=x=>{let z=x^rot(x,2%e);for(let j=0;j<e/2;j++)if(b>>j&1)z^=rot(x,2*j+1);return z;};
   if(new Set(E.map(x=>T(x)&0xaaaaaaaa)).size!==E.length)continue;
   if(new Set(Array.from({length:n},(_,x)=>T(x))).size!==n)continue;
   let V=new Set([...U].map(T)), I=[...U].filter(x=>V.has(x)), W=new Set([...U,...V]);
   if(I.length!==3||!check(U)||!check(V))throw [e,b,I];
   return {e,b,size:U.size,union:W.size};
 }
 throw e;
}

console.log([2,4,6,8,10,12,14,16].map(model));
```
