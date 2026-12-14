# A three-class gain extends the safe-prime short-arc range

The [safe-prime short-arc inverse theorem](https://github.com/eliottcassidy2000/math/commit/ece3a12acb3284c2cf3dd8c861188c2c54c76fcc) classifies an opposite-free divisor box with k=r−s active copies at a safe prime 2r+1, for s≤floor(r/3). Its pair matching has one too few vertices at the next deficit. A triple of different inverse classes eliminates that gap.

**Theorem.** Let 2r+1 and r be primes with r odd. For 1≤s≤floor((r+1)/3) and k=r−s, the divisor box misses all opposite pairs if and only if either every active copy is square or, in some primitive-root coordinate mod 2r, the sum of the least absolute exponents is at most r−1. In the latter case of a failed box containing a nonsquare, a generator's inverse class contains at least k−s+1 copies, and is the unique strict majority at the new endpoint.

## The extra boundary

For r>3, safe primality forces r≡2 mod 3. At the new deficit r=3s−1, so k=2s−1. In a failed box containing a nonsquare, the exponent sumset has at most r points and trivial stabilizer (it contains both parities, and its stabilizer cannot contain the involution). The same holds for every grouped prefix since a prefix stabilizer stabilizes the final set. Thus [Kneser's theorem](https://arxiv.org/abs/1303.3539) lets a block of cardinality b contribute at least b−1 to growth.

Suppose the largest inverse class has size M≤s−1. Then there are at least three classes. Choose a triple from different inverse classes; none can contain the involution, as that alone solves the port. There are at least seven distinct subset sums of the triple. In detail, a collision cannot have a signed relation using one or two steps, so it must use all three. Up to simultaneous sign reversal there cannot be two distinct such relations: orient them so their signs differ at just one index, subtract them, and that index would be an involution. A single three-step relation identifies just one pair of complementary subsets. Consequently the triple contributes growth at least six, three more than its number of copies.

There remain 2s−4 copies and no class has more than s−1. The complete multipartite matching formula gives at least min(s−2,s−3)=s−3 disjoint cross-class pairs if s≥3. Each adds one beyond its two-copy baseline. (When s=2, the chosen triple alone adds more than needed.) The total size is at least 1+k+3+(s−3)=r+1, impossible. So M≥s=k−s+1.

The majority cannot be square: its M+1 square progression elements and their disjoint nonsquare translate already give 2(M+1), and the remaining k−M−1 copies expand this to at least k+M+1>r. It cannot be the involution either, hence it is a generator's inverse pair. Normalize its progression to [0,M]. Two translates of that progression create opposite points exactly when their circular separation projectively lies in the forbidden interval [r−M,r+M] modulo 2r. Thus the remaining subset sums have all circular distances at most δ=r−M−1≤2s−2<2r/3. Lift them into [−δ,δ] relative to one of their points. No difference between the lifts can exceed δ, because such a distance would have to be at least 2r−δ>2δ. Hence they lie in an arc of length δ. Invert outside generators with negative least logarithm, which only translates this subset-sum set. Add the resulting nonnegative steps in order: none can cross the complementary gap, since each is at most δ and that gap is longer. Their total is at most δ, so adding the M unit steps gives the stated bound r−1. Conversely either all squares or a total exponent weight at most r−1 rules out opposite points.

The finite replay tests every inverse-class multiset at this new boundary for r=5 and 11. For r=11 the next deficit also passes all 8,008 multisets, but the deficit after that already fails in five nonsquare multisets, e.g. 1,1,8,8,8 as in the original report. The extra boundary result does not assert universality beyond its proof or ensure such a successful port for every prime. [Erdős #242](https://www.erdosproblems.com/242) remains open.

## Replay

```js
function check(r,k){
 const v=[],L=2*r, mask=(1n<<BigInt(L))-1n, rm=(1n<<BigInt(r))-1n;let n=0,bad=0,fail=0,sample=null;
 const gen=Array.from({length:r-1},(_,i)=>i+1).filter(a=>a%2);
 const arc=gen.map(a=>Array.from({length:r+1},(_,x)=>Math.min(x*a%L,L-x*a%L)));
 function visit(j,b,odd){
  if(v.length===k){n++;const opposite=((b&(b>>BigInt(r)))&rm)!==0n;const short=arc.some(f=>v.reduce((s,x)=>s+f[x],0)<=r-1);
   if(!opposite&&!short&&odd){fail++;sample??=[...v];}if(!opposite)bad++;return;}
  for(let x=j;x<=r;x++){v.push(x);const z=BigInt(x),t=((b<<z)|(b>>BigInt(L-x)))&mask;visit(x,b|t,odd||x%2);v.pop();}
 }
 visit(1,1n,false);return {r,k,n,bad,fail,sample};
}
const all=[[5,3,35,8,0],[11,7,19448,365,0],[11,6,8008,270,0],[11,5,3003,221,5]];
for(const [r,k,n,bad,fail] of all){const z=check(r,k);if(z.n!==n||z.bad!==bad||z.fail!==fail)throw Error(JSON.stringify(z));console.log(z);}
```
