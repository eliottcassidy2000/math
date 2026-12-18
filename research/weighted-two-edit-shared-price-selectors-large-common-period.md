# A fixed swap forest can need a huge period shared across prices

The [weighted binary-demand theorem](https://github.com/eliottcassidy2000/math/blob/dbe4afdee3459a92b2f0252aa65beef2b338b9b5/research/weighted-binary-level-two-edit-verifier.md) gives a price-independent polynomial onset threshold, but chooses the reduction period using the prices. That dependence matters. There are fixed two-edit banks on P probes and O(P) supports whose swap graph is a forest, with every selector price in {1,2} and fractional slope 2, such that the least period common to all selector prices has logarithm Ω((P log P)^(2/3)). Each individual selector has only a polynomial period. The construction does not bound the very largest possible joint period among all swap forests.

## Shared imbalance, price-selected second component

Fix an integer M≥3. Make a common connected component with (M,M−1) vertices on the two shores. For every desired integer q>M, represent it as q=M b+c, where b=floor((q−1)/M)≥1 and 1≤c≤M. Add a separate component with shore sizes (c,b+c). Realize each component as a bipartite tree: one designated vertex in either shore connects to every vertex of the other shore. Install each swap and its complement, and the two baseline shores, just as in the [exact-cost two-edit quotient](https://github.com/eliottcassidy2000/math/blob/2c2713fe9ef8b3ca502a5ec2caad7b782a731ba2/research/singleton-verifiers-two-edits-tractable-quartic-onset.md). If there are j choices of q there are P−(j+1) edges and at most 2P paired support rows including both baselines.

For selector q, price the common component and the q-component at 1 and everything else at 2. No cover can cost below 2k. Equality implies both shores have mass k, all edges impose equal multiplicities, and every probe with price 2 has weight zero. Let x,y be the two allowed component multiplicities. Balance gives x=b y and the level is (M b+c)y=q y. Conversely each nonnegative integral y is realized. A fractional copy with y=1/q gives unit cost 2, as asserted. By the [least-period theorem](https://github.com/eliottcassidy2000/math/blob/1e6cd784ce1fc90e3d4703f1334e588ecdd0909b/research/singleton-multicover-least-period-and-semigroup-realization.md), the full slope-subtracted optimum at that price has least eventual period q, not merely a period dividing q.

In fact the full optimum curve equals the ordinary unweighted curve of the selected two-component bank. That bank alone can cover k at cost at most 2k+2 by the [sharp two-edit rounding bound](https://github.com/eliottcassidy2000/math/blob/c5179f8b7ed2503c2e436f07617cbc0a638c82ff/research/riemann-singleton-shore-two-edits-sharp-defect.md). Any cover using an expensive probe has cost at least 2k+2: if its raw multiplicity sum is at least 2k+1, add the price premium of that probe. If its sum is exactly 2k, every coordinate in the expensive connected component is equal and positive, contributing at least two units of premium. Outside supports restrict to a baseline shore when their probes carry zero weight. This proves the curve equality, not merely the equality of the exact sets.

## Many prime clocks share the same forest

Choose q to be every prime in (M²/2,M²]. Each added component has Θ(M) vertices, uniformly in q. The [prime number theorem](https://terrytao.wordpress.com/2021/02/12/246b-notes-4-the-riemann-zeta-function-and-the-prime-number-theorem-comment-page-1/) gives Θ(M²/log M) such components and the sum of their log primes is (1/2+o(1))M². Thus P=Θ(M³/log M), and the least common eventual period of this finite selector family is exactly the prime product L, with log L=Θ((P log P)^(2/3)). Indeed each selector forces its own modulus by its eventual zero set, and a common multiple is a period of every curve once they have all settled. For M=5, the forest has 45 probes and the four price vectors give periods 13,17,19,23, whose smallest common period is 96577.

For comparison, giving each selectable clock its own balanced size-(q,q) component would make the maximum common period [Landau's g(P/2)](https://www.numdam.org/item/JTNB_2008__20_3_625_0/) for those balanced selectors: the individual q are partition parts of P/2. Its log scale is sqrt(P log P). Here the common component reuses the multiplier M in *every* clock, which permits a larger common period at the same probe scale. This is a statement about changing prices, not [Euclid's optimal-cover counting quasiperiod](https://github.com/eliottcassidy2000/math/blob/bd39ea4d9bb4459810ca88250bc6cf345a923de0/research/paired-swap-binary-cover-counting-and-fiber-quasiperiod.md), where the weights are fixed. No RH or Gilbreath conclusion follows.

## Sharp order within the single-hub selector architecture

[Euclid's single-hub counting construction](https://github.com/eliottcassidy2000/math/blob/edbc019cdc1589199609074e24fc80881bac28bb/research/unbalanced-single-hub-cover-quasiperiod-beats-landau.md) uses precisely the same charge formula with a larger shared M. Its averaging proof finds Θ(P^(2/3)) distinct large prime divisors attached to distinct peripheral types. For weighted selection there is no pole-cancellation question: exposing one peripheral component exposes its full least period q=M b+c. Thus Euclid's lower bound transfers directly and strengthens the selector result to log L=Ω(P^(2/3) log P). For this architecture the bound is sharp: different peripheral types (b,c) with cost b+2c≤B number O(B²), hence m distinct types have total cost Ω(m^(3/2)). A single hub can therefore offer only O(P^(2/3)) distinct periods, each at most O(P²); their product bounds the lcm. The result is Θ(P^(2/3) log P) for one hub and one peripheral component exposed at a time. Balanced and fully unbalanced forests without that architecture are separate extremal questions.

## Archive crosswalk

- [July CRT core plus tail](https://github.com/eliottcassidy2000/math/blob/06c08eaeaa3ec4b4b80bd20cc4bb9775c342e29e/01-canon/theorems/THM-2059-crt-fiber-product-phase-packet.md) separates named clocks before combining them. Our selectors each permit a small modulus, but taking a single period across choices must keep all their distinct prime factors.
- [October shared-phase carry charts](https://github.com/eliottcassidy2000/math/blob/b252ba37bc16f52416733daca2d775c2668e31df/05-knowledge/results/carry_descent_transport_branches_20261018l.md) preserve which projected branch uses a common carrier. Here one shared positive imbalance is part of every selected pair; dropping the selected negative component would erase the residue c.
- [December Type II cubic boundary](https://github.com/eliottcassidy2000/math/blob/4f3ace9cb5c1b7966f355d90c574dab026c17daf/research/erdos_straus_cubic_cutoff_equality_landau_prime_rigidity_20261214.md) separates identifying an equality prime from proving occurrence in a thin family. Here no prime-pattern conjecture is needed: the selector accepts every quotient/remainder, so ordinary primes in one dyadic interval suffice.

## Replay

The component-balance checks below compare 1,252,605 finite level decisions with their predicted residue classes. The separate graph proof above explains why these balance equations are equivalent to exact weighted cover.
```js
function prime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true}
function bank(M){
 const list=[];
 for(let p=Math.floor(M*M/2)+1;p<=M*M;p++)if(prime(p)){
  const b=Math.floor((p-1)/M), c=p-M*b;
  list.push({p,b,c});
 }
 return {P:2*M-1+list.reduce((s,x)=>s+x.b+2*x.c,0),list,L:list.reduce((z,x)=>z*BigInt(x.p),1n)};
}
let checks=0;
for(let M=3;M<=30;M++)for(const {p,b,c} of bank(M).list){
 const found=new Set();for(let y=0;y<=4;y++)for(let x=0;x<=4*b;x++){
  const a=M*x+c*y,z=(M-1)*x+(b+c)*y;if(a===z)found.add(a);
 }
 for(let k=0;k<=4*p;k++){
  if(found.has(k)!==(k%p===0))throw Error([M,p,k]);
  checks++;
 }
}
const ex=bank(5);
console.log({checks,probes:ex.P,periods:ex.list.map(z=>z.p),joint:ex.L.toString()});
```
