# The complete ambiguity criterion for any number of unordered fold probes

This extends the [three-adjacent-launch calculation](https://github.com/eliottcassidy2000/math/blob/48ce959b863b56db4e64c3588efe282149e764ef/research/gauss-gilbreath-three-unlabeled-folds-exact-fiber.md) at the single-site level. Let U be any finite nonempty multiset of incoming probe heights, with multiplicities retained, and let the reported outgoing multiset be {|u−x|:u in U}. No adjacency or bound on the input alphabet is needed.

**Exact reflection test.** The second moment of the outgoing multiset determines (x−mu)^2, where mu is the mean of U: by expanding squares, subtract the known centered sum of squares and divide by |U|. Hence the only possible alias of x is its reflection 2mu−x. A distinct reflection really is an alias **if and only if** the incoming multiset is symmetric about mu. This is applied within the set of allowed old heights; a reflected candidate outside that set is already excluded.

**Finite moment certificate.** Center the incoming points at mu. Let d be the number of distinct positive absolute centered distances, and let M_k be the sum of their kth powers **with the original signs and multiplicities**, including all centered points. If the multiset is asymmetric, some odd M_1,M_3,…,M_(2d−1) is nonzero. Indeed these moments are a Vandermonde system in the distinct squared positive radii, with unknowns radius times (right multiplicity minus left multiplicity). If the first nonzero odd moment is M_(2j−1), then the outgoing moments at even degrees below 2j cannot distinguish the two candidates. At degree 2j their difference, taking x=mu+delta first, is exactly −4j·delta·M_(2j−1), which is nonzero. This follows directly by expanding (u−mu±delta)^(2j); all lower odd terms vanish. Symmetry, conversely, gives equality of the entire distance multisets.

Thus an asymmetric multiplicity pattern labels the fold even when no individual probe label survives, and the first nonzero odd centered moment gives the cheapest moment order for that read. For example, the incoming bank {0,1,3,4,7} has mean 3 and nonzero centered third moment, so the second moment leaves a reflection pair and the fourth separates it; a symmetric bank needs something other than another distance moment. At multiple sites the next unordered bank is exactly the reported multiset, so these one-site fibers multiply independently. This does not imply a growth bound for the number of symmetric stages on prime tapes.

```js
let checks=0;
const moments=(a,k)=>a.reduce((s,u)=>s+u**k,0);
function verify(U){
 const n=U.length,S=U.reduce((a,b)=>a+b,0);
 const V=U.map(u=>n*u-S),d=new Set(V.filter(Boolean).map(Math.abs)).size;
 const j=Array.from({length:d},(_,i)=>i+1).find(i=>moments(V,2*i-1)!==0);
 for(let x=-4;x<=8;x++){
  const delta=n*x-S;if(!delta)continue;
  const A=V.map(v=>Math.abs(v-delta)),B=V.map(v=>Math.abs(v+delta));
  const eq=a=>a.slice().sort((a,b)=>a-b).join();
  if((eq(A)===eq(B))!==(j===undefined))throw Error("alias");
  if(j!==undefined){
   for(let i=1;i<j;i++)if(moments(A,2*i)!==moments(B,2*i))throw Error("early");
   if(moments(A,2*j)-moments(B,2*j)!==-4*j*delta*moments(V,2*j-1))throw Error("formula");
  }
  checks++;
 }
}
// Small radii keep powers exactly representable for this replay.
function go(U,a){if(U.length)verify(U);if(U.length===4)return;for(let x=a;x<=4;x++)go([...U,x],x);}
go([],0);if(checks!==1578)throw Error(checks);
```

## Four physical launches need only sums of squares and fourth powers

[Littlewood's fixed bank](https://github.com/eliottcassidy2000/math/blob/2edfda600dfcce24d0c51df26ff35a72a9cefe51/research/littlewood-gilbreath-four-distinct-unlabeled-full-probes.md) uses the multiset {1,2,3,5}. It is not necessary to report the full multiset after each fold: report just its sum of squares and sum of fourth powers. For four centered numbers a,b,c,−a−b−c, the third moment is −3(a+b)(a+c)(b+c), so it vanishes exactly when the multiset is centrally symmetric. The preserved 3:1 parity split forbids symmetry: a half-integral center flips parity and requires equal counts; an integral center preserves parity on each reflection pair and forces both counts even (the center multiplicity is even since the total is four). Thus the incoming third moment is always nonzero. The two reported moments recover x uniquely; the next incoming multiset can then be reconstructed locally from the four known heights and x. Induction decodes the entire front. In fact for **this** 3:1 parity bank the total is always odd, so the mean is always an odd quarter integer, twice the mean is a noninteger, and **squares alone already recover every integer height**. The fourth-moment result is useful for arbitrary real candidates on asymmetric four-element banks, or in cases where distinct integer reflection candidates are possible.
