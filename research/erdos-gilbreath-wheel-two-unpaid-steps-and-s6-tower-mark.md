# The prime wheel pays zero twice; the S₆ tower is a different lift

The [wheel-front witness](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-WHEEL-FRONTS.md) at 18,540,463 has a second unpaid extension. Along its actual nested prime blocks the number of omitted odd 3-units goes **2 → 6 → 11**, while the apex remains **3 → 3 → 3**. The two available one-prime extensions after that both pay. This is a local two-step obstruction, not indefinite nonpayment or an equivalence with group towers.

## The actual block and an exact continuation test

The eight primes of the middle block are
```
18540463, 18540479, 18540481, 18540491, 18540493,
18540497, 18540499, 18540503 .
```
The initial block discards the leftmost 18540463. The third block appends **18540521** on the right. Immediately outside that third block the primes are **18540437** and **18540539**. Extending left makes the sibling one and the apex two; extending right makes the sibling two and the apex one. On the middle block, the left extension already pays two and the right pays zero. These claims use consecutive primes: the replay tests *all* integers in the containing interval.

For a half-gap word w write D for the absolute-difference fold. Its two boundary diagonals are the first and last cell of every D^j(w), respectively. Upon appending a new right half-gap y, the new right boundary starts at b'_0=y and satisfies
```
b'_(j+1) = |b'_j − b_j|,
```
where b is the old right boundary. The left boundary stays unchanged below the new apex. Left insertion is the mirror image. Thus the two marked diagonals propagate the *whole future numerical edge process* for any chosen stream of extensions. This does not predict which extension is the next prime gap.

For a zero-payment right extension the sibling must be zero: start with the old word **minus its first gap**, record its right boundary, and invert successively by z↦c±z, retaining nonnegative intermediate values and a positive final candidate y. Left uses the old word minus its last gap and the left boundary. This is an exact finite inverse test, not a loose bound on y. On the middle block it gives left candidates {1,7,9,15,21}, right {1,3,9}. On the third block it gives left {4,12,18,24} and right {5,13,19,25,31,37}; the actual next half-gaps 13 and 9 miss both lists.

## What really corresponds to S₆

For the centerless symmetric groups S_n (n>=3), the canonical inner map is a fixed point for n≠6, since every automorphism is inner. S₂ is instead C₂ → 1 → 1; the kernel is its entire center. S₆ goes to Aut(S₆), an index-two enlargement, *not* to S₂ or to itself; its outer automorphism exchanges transpositions and triple transpositions. See [Elkies's account of the outer automorphism](https://people.math.harvard.edu/~elkies/M256.13/index.html) and the [ATLAS entry for A₆](https://brauer.maths.qmul.ac.uk/Atlas/alt/A6/). In fact Aut(S₆)≅Aut(A₆), by restricting to the characteristic derived subgroup and comparing their orders (1440). Restriction is injective because the centralizer of A₆ in S₆ is trivial: a permutation commuting with every 3-cycle preserves each triple. Aut(A₆) is complete: the simple group A₆ is its unique minimal normal subgroup, since any other minimal normal subgroup would centralize it, and every automorphism of Aut(A₆) is then induced by its restriction to A₆. So the S₆ tower stabilizes after its one enlargement.

Mark just the conjugacy class of transpositions in S₆ and the outer step disappears. Their noncommutation graph is L(K₆); its six cliques of size five are the six stars. Any automorphism preserving this class permutes the stars and hence induces a permutation of the six named points. After undoing that inner permutation it fixes every transposition, so is the identity. The companion wheel mark is not another number such as 6: it is the boundary information needed to distinguish sibling folds. The common level is **marked versus unmarked**. A fixed apex in the latter says nothing about stabilization of the marked state: every extension makes the actual word longer. Conversely the six omitted positions do not index S₆ automorphisms. There is no 6-to-2 group transition corresponding to the 2-to-6 hole count.

## Exact prime and payment replay

```js
const P=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const A=[18540479,18540481,18540491,18540493,18540497,18540499,18540503];
const B=[18540463,...A], C=[...B,18540521], L=[18540437,...C], R=[...C,18540539];
const all=[];for(let n=L[0];n<=R.at(-1);n++)if(P(n))all.push(n);
if(JSON.stringify(all)!==JSON.stringify([L[0],...C,R.at(-1)]))throw Error("consecutive");
const gap=a=>a.slice(1).map((x,i)=>(x-a[i])/2);
const D=w=>w.slice(1).map((x,i)=>Math.abs(x-w[i]));
function apex(w){while(w.length>1)w=D(w);return w[0];}
function holes(a){const s=new Set(a);let h=0;for(let x=a[0];x<=a.at(-1);x+=2)if(x%3&&!s.has(x))h++;return h;}
function roots(a,left){
 let w=gap(a);w=left?w.slice(0,-1):w.slice(1).reverse();const diag=[];
 while(w.length){diag.push(w[0]);w=D(w);}
 let s=[0];for(const x of diag.reverse())s=[...new Set(s.flatMap(v=>[x+v,x-v]).filter(v=>v>=0))];
 return s.filter(v=>v>0).sort((x,y)=>x-y);
}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(!eq([A,B,C].map(holes),[2,6,11])||!eq([A,B,C,L,R].map(a=>apex(gap(a))),[3,3,3,2,1]))throw Error("apex");
if(!eq([roots(B,true),roots(B,false),roots(C,true),roots(C,false)],[[1,7,9,15,21],[1,3,9],[4,12,18,24],[5,13,19,25,31,37]]))throw Error("roots");
```
