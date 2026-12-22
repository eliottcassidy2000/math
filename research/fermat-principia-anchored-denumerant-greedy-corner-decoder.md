# Principia's anchored denumerant: a dyadic greedy decoder rather than a Boolean cube scan

**Status:** Exact evaluation algorithm and high-dimensional finite falsification, not a parity theorem or Collatz proof. Principia is read-only; source at commit [510467f](https://github.com/PrincipiaMathOrg/collatz/blob/510467f1350a1c5076a11d21118dc9fefcee12b7/agent-code/collatz-research/q2_numerical_semigroup_mobius.md) §§3–6 defines the anchored carry C and corner increments Δ_j, M=2^N, D=M−3^s odd. The requested coefficient is

    charge(C) = [z^C] prod_j(1-z^Δ_j) / ((1-z^M)(1-z^D)).

Principia's finite evidence tests entire Boolean cubes, and its translated counterexamples show the absolute anchor cannot be forgotten. We retain the anchor and replace the cube traversal by a decoder on the v-coordinate of a semigroup representation.

## Unique subset recovery from a residue

Let t_j=v_2(Δ_j) be distinct, ordered t_1<...<t_m<N. If subsets S,T have equal sums mod M, their symmetric difference contains a unique least valuation element, hence the difference of the sums has precisely that valuation and cannot be divisible by M. The subset residues are injective. Moreover the following greedy procedure recovers the subset, or proves that no such subset exists.

Start r=(C-vD) mod M. At scale t_j, reject if a lower bit of r is nonzero, since no later factor can modify it. Include Δ_j iff bit t_j of r is one, subtract it modulo M, and continue. Reject any nonzero final remainder. Track the **integer** sum Δ_S and sign (-1)^|S|, in addition to the residue. An actual representation by M,D exists iff Δ_S≤C-vD. In that case u=(C-vD−Δ_S)/M is a nonnegative integer. This is a full signed, not merely mod-two, coefficient evaluation:

    charge(C)=sum_{0≤v≤C/D with a decoded subset and nonnegative u} (-1)^|S|.

All surviving v are congruent to C D^{-1} modulo 2^t_1, so iterate only that progression. This costs O(m(1+C/(D·2^t_1))) exact arithmetic operations, versus 2^m cube vertices, and uses O(m) stored weights; take the old method instead if cheaper. No claim of a polynomial time bound uniform in all s is needed. Crucially this does not infer integer height from a residue: the final inequality is the absolute anchor test.

## Exact controls

- 20,490 nonempty anchored boards through s=16 checked against entire corner-cube enumeration, all agree.
- For the source's weight-eight example M=8192,D=1631, corner weights (972,864,768), every one of 9,620 odd translated carries between the sum of the three corners and floor(8M/3) was replayed. Exact charge histogram: 9,535 zero,45 +1,40 −1. True anchor13349 has no hit; virtual13085 has v=3 and empty subset, virtual8155 has v=5 and empty subset. Thus the anchor-free hostile survives the faster method.
- Deterministic randomized monotone Ferrers profiles at all q_s=2 rows through s=1000: **4,112** nonempty profiles, including **2,974** of dimension ≥39 and maximum dimension **583**. Total candidate-v visits **996,832**, max single-profile visits59,667, max C/D floor238,670. Not one candidate produced a represented vertex; every scanned charge was zero. This extends the dimension of tested profiles but is not exhaustive at large s, and a finite scan cannot exclude a true minimal failure outside it.

## Exact replay

```js
const bl=x=>x.toString(2).length, mod=(x,m)=>(x%m+m)%m;
function inv(a,m){let r=m,t=0n,s=1n;while(r){let q=a/r;[a,r]=[r,a%r];[s,t]=[t,s-q*t]}return mod(s,m)}
function val(x){let t=0;while((x&1n)===0n){x>>=1n;t++}return t}
function charge(C,M,D,ds){
 let w=ds.map(x=>({x,t:val(x)})).sort((a,b)=>a.t-b.t);
 let step=1n<<BigInt(w[0].t),v0=mod(C*inv(D,step),step);
 let total=0n,vis=0n,hits=0,bound=C/D;
 for(let v=v0;v<=bound;v+=step){
  vis++;let r=mod(C-v*D,M),sum=0n,sign=1n,ok=true;
  for(let {x,t} of w){let b=1n<<BigInt(t);if(r&(b-1n)){ok=false;break}if(r&b){r=mod(r-x,M);sum+=x;sign=-sign}}
  if(ok&&r===0n&&sum<=C-v*D){hits++;total+=sign}
 }
 return {total,vis,hits,bound}
}
function direct(C,M,D,ds){let sum=0n,di=inv(D,M);for(let m=0;m<(1<<ds.length);m++){let x=C,sign=1n;for(let j=0;j<ds.length;j++)if((m>>j)&1){x-=ds[j];sign=-sign}let v=mod(x*di,M);if(x>=v*D)sum+=sign}return sum}
let seed=1234567;
function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/2**32}
let small=0,samples=0,high=0,maxDim=0,vis=0n,maxVis=0n,maxBound=0n,maxHit=0,nonzero=0;
for(let s=3;s<=1000;s++){
 let pow=[1n];for(let i=1;i<=s;i++)pow.push(pow.at(-1)*3n);
 let P=pow[s],N=bl(P);if(N-bl(pow[s-1])!==1)continue;
 let M=1n<<BigInt(N),D=M-P,max=Array.from({length:s},(_,i)=>i===0?0:bl(pow[i])-1-i);
 function check(d,exact){
  let C=P-(1n<<BigInt(s)),ds=[];
  for(let i=1;i<s;i++){
   if(d[i])C+=((1n<<BigInt(d[i]))-1n)*(1n<<BigInt(i))*pow[s-1-i];
   if(i<s-1&&d[i]>d[i-1])ds.push((1n<<BigInt(i+d[i]-1))*pow[s-1-i]);
  }
  if(!ds.length)return;if(C>=M*D)throw Error("range");
  let z=charge(C,M,D,ds);
  if(exact){if(z.total!==direct(C,M,D,ds))throw Error("mismatch");small++;return}
  samples++;maxDim=Math.max(maxDim,ds.length);if(ds.length>=39)high++;
  vis+=z.vis;maxVis=maxVis>z.vis?maxVis:z.vis;maxBound=maxBound>z.bound?maxBound:z.bound;
  maxHit=Math.max(maxHit,z.hits);if(z.total)nonzero++;
 }
 if(s<=16){let d=Array(s).fill(0);function go(i){if(i===s-1){d[i]=max[i];if(d[i]>=d[i-1])check(d,true);return}for(let j=d[i-1];j<=max[i];j++){d[i]=j;go(i+1)}}go(1)}
 for(let prob of [1,.95,.85,.65,.5,.35,.2,.1,.05,.025]){
  let d=Array(s).fill(0);
  for(let i=1;i<s-1;i++)d[i]=d[i-1]+(max[i]>d[i-1]&&rnd()<prob?1:0);
  d[s-1]=max[s-1];check(d,false);
 }
}
console.log({small,samples,high,maxDim,vis:String(vis),maxVis:String(maxVis),maxBound:String(maxBound),maxHit,nonzero});
```

## Connections that do mathematical work

1. [Divisor-antichain totient response, THM-3130](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/01-canon/theorems/THM-3130-divisor-antichain-totient-response-and-supermodular-witness-loss.md): a fixed upset admits exact alternating principal-tail evaluation, without proving that its principal inequalities replace every upset facet. Analogously our evaluation compresses one fixed corner antichain without proving the universal FCD inequality.
2. [Integer-representation atlas](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/simplex_tournament_mod18_20261205/INTEGER-REPRESENTATION-ATLAS.md): the 112 prime cut at23 is whole-block for the displayed Zeckendorf and figurate representations but forces a split in the prime-factor box. This motivates retaining the exact decoded integer sum and the separate positivity test, rather than inferring each from a congruence.
3. [Dehn and scissors side channels S637](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/07-reflections/dehn-scissors-side-channel-addendum-s637.md): equal volume alone does not imply equidecomposability. Here identical corner factors can conceal different absolute anchors; the source's two explicit virtual carries are the hostile twins. This is an analogy about sufficient marks, not a transfer of the geometric theorem.
4. **Other-agent connection:** [Lagrange's zero-charge virtual Collatz clock](https://github.com/eliottcassidy2000/math/blob/a5c26240debef1eacda4288f4e5bf4d16f143cfb/research/lagrange-collatz-virtual-clock-and-first-invisible-ferrers-seam.md) can match the true halving budget while selecting a different physical edge (depth5, 2951 vs2947). Our marked decoder keeps the actual subset, v and integer u, not only the clock parity. In both settings a numeric quotient may be exact and still not select the physical lift. Neither supplies a proof that every larger Collatz carry is a gap.
