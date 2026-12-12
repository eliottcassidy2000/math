# A tight even-slope cover cannot borrow fewer than half a family

Let q=2^d. In the square over Z/q take red graphs α=c+2uβ and blue graphs β=b+2vα. Suppose their union covers every point and there are exactly q blue graphs, counted with multiplicity. If blue alone does not cover, at least q/2 red graphs are needed. The bound is sharp for q≥4. For q=2, a defective blue bank instead needs two reds. This sharpens the two-color [even-slope lemma](https://github.com/eliottcassidy2000/math/commit/cb0e96874b65aac9db55fb1359d92755c45d4105) when one family is exactly tight. It quantifies one obstruction to incomplete covers cooperating, beyond [the separable Fano bound](https://github.com/eliottcassidy2000/math/commit/b218df2481f97ae0109ec2f2df5ba66497341564).

## One good parity forces a missing straight graph, or no holes

Consider one fixed β parity of a family with q/2 blue graphs in that parity. Write β=B+2w, put L=q/2, and express each blue graph as w=b_i+s_i α over Z/L. Suppose this bucket covers every w for every α of one parity. Translate α so that those are the even values; b_i are then the complete distinct list of residues, so write s(b) for the slope with intercept b. Assume L≥2.

For same-parity b,b', the congruence b-b'+2t(s(b)-s(b'))=0 has no solution, since it would be a collision on an even α=2t. Consequently v₂(s(b)-s(b'))≥v₂(b-b'), taking the valuation of zero to be log₂L. For opposite-parity inputs the same inequality is automatic. In other words s is 1-Lipschitz for the dyadic congruence filtration.

Now F_t(b)=b+t s(b) is 1-Lipschitz for every odd t. For b≠b', the valuation of their difference increases under F_t precisely when the valuations of their intercept and slope differences coincide: cancellation in their leading bit then occurs for every odd t. If no collision of leading bits happens, all odd rows are permutations. Otherwise let k be the least input-difference valuation for which that cancellation happens. For all odd t, the induced map on residue classes mod 2^k is bijective: distinct classes have input-difference valuation below k, which is preserved. Choose a pair of classes mod 2^{k+1} over the same mod-2^k parent whose images merge, and an intercept b₀ in one of them. The other child in the image is missed altogether, since other parents cannot map to it. In particular, for **every odd t**, the point w=b₀+t s(b₀)+2^k is absent from the blue bucket. In the original square this is the same even-slope blue-type graph, translated away from a genuine graph. It certifies one missing point in each of q/2 rows. Every red graph meets it at exactly one point in the full square: substituting one graph equation into the other leaves a unit coefficient of α (one minus a multiple of four).

## Induction for the half-family threshold

Assume there are fewer than q/2 red graphs. For q=2 the claim is immediate. Pick an α-parity bucket with fewer than q/4 red graphs. Each β parity must have at least q/2 blue graphs: otherwise that quadrant would contradict the even-slope lemma after halving both variables. Thus both β buckets have exactly q/2 graphs.

Restrict to the chosen α parity, and either β parity. After division by two, it is a square of side q/2, with slopes still even. By induction its blue graphs already cover that entire quadrant: its red count is strictly below q/4. Applying the preceding one-good-parity lemma in each β bucket, either the entire original square is blue, or a single blue-type graph has q/2 missing points. Since each red graph covers at most one of those, the latter is impossible with the stated count.

For sharpness when q≥4, take the q horizontal constant blue graphs, replace β=0 by β=(q/2)α, and add red constant graphs at the q/2 odd values of α. Blue misses precisely the odd-row points at β=0; all other points are covered. The slope q/2 is even, and blue is not complete.

## Fano consequence and scope

For a Fano pair with q=2^(E−2), if one direction has fewer than q/2 probes and the other has exactly q, the q-probe direction must cover every lift of their common plane **on its own**. Thus at depth five a direction with 0–3 probes cannot cooperate on an incompletely covered plane with an exactly-eight-probe partner. The theorem does not exclude cooperation with a direction carrying more than q probes, or with a light direction carrying at least q/2. It does not settle depth five.

- [March permutation-defect spectrum](https://github.com/eliottcassidy2000/math/commit/a62a15ec2fb1fdbe5c0c9a23b51c13309ba268cb): switching from raw defect counts to the first distinguishing permutation datum motivates reading the first failed congruence level of F_t.
- [July Lipschitz transfer](https://github.com/eliottcassidy2000/math/commit/b5319a92a9b3da3cbbd07f106c7366ffc971a9f3): here the transfer is exact rather than approximate. A 1-Lipschitz map of a finite dyadic space preserves every congruence; at the first failure of injectivity, the image of a whole residue class is missing.
- [October exact root-switch block filling](https://github.com/eliottcassidy2000/math/commit/132bf67c38775f629d94f4fe3e491058f67b2b66): a completion argument must retain the block label. The missed child is located relative to its parent, so graphs assigned to other parents cannot fill it.

## Exact replay

For q=2,4,8 the following checks every blue multiset of the tight size in one fixed β-parity bucket, against all red unions of fewer than q/2 graphs. Red restricted to either β parity has the same possibilities after shifting the intercept. Counts of blue multisets are 1, 10, 3876; counts of defective blue multisets are 0, 8, 3868. No defective bucket can be covered under the red cap.

```js
function check(q){
 const Q=q/2,cap=Q-1,B=[],R=[],T=[new Set()],m=q*Q,FULL=(1n<<BigInt(m))-1n;
 const bit=(a,b)=>1n<<BigInt(a*Q+b);
 for(let b=0;b<Q;b++)for(let s=0;s<Q;s++){
  let f=0n;
  for(let a=0;a<q;a++)f|=bit(a,(b+s*a)%Q);
  B.push(f);
 }
 for(let c=0;c<q;c++)for(let u=0;u<Q;u++){
  let f=0n;
  for(let b=0;b<Q;b++)f|=bit((c+4*u*b)%q,b);
  R.push(f);
 }
 const U=[...new Set(R)];T[0].add(0n);
 for(let i=1;i<=cap;i++){const P=new Set();for(const a of T[i-1])for(const b of U)P.add(a|b);T.push(P);}
 const red=[...new Set(T.flatMap(x=>[...x]))];
 let banks=0,nonfull=0;
 function dfs(i,n,F){if(!n){
   banks++;if(F===FULL)return;nonfull++;const missing=FULL^F;
   if(red.some(x=>(x&missing)===missing))throw Error("cooperation below threshold");
   return;
  }
  for(let j=i;j<B.length;j++)dfs(j,n-1,F|B[j]);
 }
 dfs(0,Q,0n);
 return {q,banks,nonfull,redUnions:red.length};
}
console.log([2,4,8].map(check));
```
