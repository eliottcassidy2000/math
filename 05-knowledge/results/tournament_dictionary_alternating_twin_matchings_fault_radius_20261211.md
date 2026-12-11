# Alternating twin matchings give 30% first-moment fault tolerance for all parents

**PROVED.** For every fixed θ<3/10 and every sufficiently large even tournament parent, O_θ(n/log n) distinct physical sign observers suffice to recover every binary attachment from the scalar readings wᵀAv with up to a θ fraction of arbitrary bad replies. The same bound holds for odd parents using the usual auxiliary vertex with fixed known attachment. The bank is fixed before any replies. This closes the gap between the [twin-matching subclass result](kaczynski_tournament_paired_observers_fault_fraction_three_tenths_20261211.md) and arbitrary parents, by *alternating two matchings* rather than choosing one common independent bias. The same alternating construction was reported concurrently with a [7/24 guarantee](https://github.com/eliottcassidy2000/math/commit/379d6f0d4f826ef2667d0a2a98af60ddac29b3c8) at agreement 2/3; here the 7/10 bias and the weak-edge classification give the improvement. It does not attain, or disprove, the separate universal upper ceiling of 1/3+o(1).

## A physical dependent sign law

For d=(v−v′)/2∈{−1,0,1}^n nonzero write z=Ad. Modulo 2, A=I+J is invertible at even order, so z≠0 and d≡z+(∑z_i)1 modulo 2. Use [Hadamard's signed twin graph](hadamard_tournament_first_moment_observers_fault_fraction_20261211.md): an edge ij has sign σ if A_ki=σ A_kj outside i,j. If z has exactly two nonzero sites, a collision is possible only when their magnitudes agree, and then those sites are a twin edge and zero means w_i≠σw_j. To see this, equal magnitudes cannot both be even (then d=0 by mod-two invertibility); for odd equal magnitudes d is supported on those same two vertices by the displayed formula, and the outside zero equations give the edge and d_i=−σd_j.

The graph is a union of paths, or a spanning even unbalanced cycle. Here is a short needed proof. Switch the signs of a vertex's neighbors so the incident twin edge signs are all positive. Any two neighbors must have opposite directions to the vertex, by applying the twin comparison from each to the other's row. Thus degree is at most two. As in Hadamard's argument, a cycle missing an exterior vertex has balanced sign product, using that row to multiply the comparisons. A balanced cycle can be switched to all-positive twin signs, and at each node its two incident orientations are opposite, so the cycle is directed. But a row at a cycle vertex has the same entry against every other cycle vertex by the twin edges along the complementary path. This contradicts its opposite directions to its two neighbors. Hence only the spanning unbalanced cycle is possible; even order makes it even.

Two-color the edges into matchings M₀,M₁ by alternating along the components. Choose one color uniformly. On each selected pair take fair marginal signs with preferred agreement w_i=σw_j of probability 7/10; different pairs and singleton vertices are independent. Each genuine two-site collision then has probability exactly (3/10+1/2)/2=2/5.

## A uniform zero-atom bound

Fix an image z and a selected matching. A pair with just one active coordinate acts as a fair singleton. A pair with two active coordinates, after normalizing its twin sign to + by switching, is *weak* if z_i=−z_j. Every other active pair has maximal atom at most 7/20: unequal magnitudes have four distinct sums, and the equal aligned case has masses 7/20,3/10,7/20.

For a weak twin, write a=A_ij and K for the common outside contribution. Then z_i=a d_j+K and z_j=−a d_i+K. Weakness forces |z_i|=|z_j|=1 and a dressed equality d_i=d_j, since 2z_i=a(d_i+d_j). Its observer sum has masses (3/20,7/10,3/20) at (−2,0,2). Two structural facts matter:

1. Weak edges for a given z form a matching even before selecting a color. If two weak edges touch, switch both twin signs positive. Their arcs form a directed length-two path (up to reversing the order). The first weak equation forces the middle d-coordinate to equal the first z-coordinate in that path, and the next forces it to be the middle z-coordinate, its negative. This is impossible.
2. A support consisting of exactly two weak pairs is impossible. All four image entries are odd; hence d has no outside coordinates and is constant ±1 on each pair in the normalized gauge. The cross block between the twin pairs is constant by the two twin identities. Thus the outside contribution K on each pair from the other pair is ±2, while weakness requires it to vanish.

If any active pair is nonweak we are already below 2/5. Otherwise the sums are weak pairs and fair singletons. A sum of two weak pairs has zero atom ≤107/200 and any nonzero atom ≤51/200 (at most two one-active and two two-active configurations). With one independent fair singleton its maximal atom is ≤79/200. A sum of at least three fair singletons has arbitrary atom at most 3/8 by conditioning down to three, and for exactly three the centered zero is also ≤1/4. Three weak pairs alone have maximal atom at zero, where the value is (7/10)³+6(7/10)(3/20)²=7/16. The assertion about the maximum follows from their nonnegative characteristic functions, or by direct convolution. Adding more independent weak pairs cannot increase the maximum.

Only two configurations then need averaging across the colors:

- One weak pair and two singletons: the maximum is (7/10)/2+(3/10)/4=17/40 when the singleton magnitudes agree, and at most 1/4 otherwise. The other color has no weak pair in these four sites, by facts 1 and 2, so its centered atom is at most 3/8. The average is at most 2/5.
- All active sites are paired weakly, with at least three pairs: in the other color every active site is either in a nonweak pair or acts as a singleton by fact 1. Either a nonweak block bounds the atom by 7/20, or at least six fair signs bound it by 5/16. The average is at most (7/16+7/20)/2<2/5.

One weak pair with one singleton has centered collision at most 3/20; one weak pair alone is ruled out by the two-site characterization. Exactly two weak and no singletons is ruled out by fact 2. Thus **every nonzero attachment difference has collision probability ≤2/5**.

## From the law to a distinct fixed bank

A pair is a mixture of common fair signs with probability 2/5 and two independent fair signs with probability 3/5 (after its sign gauge). A support of size s intersects at least s/2 independent blocks. With exponentially high probability a positive fraction of its signs are independent and fair after revealing the refresh choices. Conditioning and the fair antichain bound give dense atom O(s^(−1/2)). Each sampled physical observer has exponentially small point mass (≤(7/20)^(n/2) or smaller), so O(n/log n) draws are distinct with high probability.

For sparse images s≤√n there are exp(O(√n log n)) integer vectors to exclude. By Chernoff, O_θ(n/log n) draws give each fewer than (1−2θ) times the bank size in collisions, since 1−2θ>2/5. For dense images, use the O(n^(−1/4)) atom bound and the 3^n bound on the number of possible d, as in the original first-moment construction. A sufficiently large constant in the bank size excludes every dense bad direction as well. Thus the reply code has sufficient minimum distance for arbitrary θ-fraction errors; efficient decoding is not asserted. For odd parents fix an auxiliary vertex and its known attachment before applying the even-order theorem.

**Dictionary.** An actual signed graph of column alignments, not an adjacency spectrum, selects a physical correlated observation law. Splitting its edges into two matchings controls two-site losses; the skew-matrix parity constraint keeps those protections from generating simultaneous weak-pair losses. This is a marked query code, not a theorem about unmarked tournament distances or about every reply containing the full spectrum.

## Exact replay (Node.js)

```js
const make=(n,mask)=>{const a=Array.from({length:n},()=>Array(n).fill(0));let b=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){a[i][j]=mask>>b++&1?1:-1;a[j][i]=-a[i][j];}return a;};
function edges(a){
 const n=a.length,E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const h=Array.from({length:n},(_,k)=>k).filter(k=>k!==i&&k!==j);
  const s=a[h[0]][i]*a[h[0]][j];
  if(h.every(k=>a[k][i]*a[k][j]===s))E.push([i,j,s]);
 }
 return E;
}
function colors(n,E){
 const at=Array.from({length:n},()=>[]), cs=Array(E.length).fill(-1);
 E.forEach(([i,j],e)=>{at[i].push(e);at[j].push(e);});
 if(at.some(x=>x.length>2))throw Error("degree");
 for(let e=0;e<E.length;e++)if(cs[e]<0){
  cs[e]=0;const q=[e];
  for(let h=0;h<q.length;h++) for(const i of E[q[h]].slice(0,2))for(const f of at[i])if(f!==q[h]){
   if(cs[f]<0){cs[f]=1-cs[q[h]];q.push(f);}else if(cs[f]===cs[q[h]])throw Error("odd cycle");
  }
 }
 return [0,1].map(c=>E.filter((_,i)=>cs[i]===c));
}
let graphs=0,directions=0;
for(let n of [4,6])for(let mask=0;mask<2**(n*(n-1)/2);mask++){
 const A=make(n,mask), E=edges(A), M=colors(n,E);graphs++;
 if(n===6&&mask%127!==0)continue;
 // Weight exactly by common denominator 2*6^(n/2)*2^n.
 const D=2*20**(n/2)*2**n,W=Array(2**n).fill(0),sg=(w,i)=>w>>i&1?1:-1;
 for(const matching of M)for(let w=0;w<W.length;w++){
  let z=D/(2*20**matching.length*2**(n-2*matching.length));
  for(let [i,j,s] of matching)z*=sg(w,i)===s*sg(w,j)?7:3;
  W[w]+=z;
 }
 if(W.reduce((a,b)=>a+b,0)!==D)throw Error("mass");
 for(let m=1;m<3**n;m++){
  let x=m;const d=Array.from({length:n},()=>{let v=x%3;x=Math.floor(x/3);return v===2?-1:v;});
  const z=A.map(r=>r.reduce((s,a,i)=>s+a*d[i],0));let zero=0;
  for(let w=0;w<W.length;w++)if(!z.reduce((s,a,i)=>s+a*sg(w,i),0))zero+=W[w];
  if(5*zero>2*D)throw Error([n,mask,z,zero,D]);directions++;
 }
}
console.log({graphs,directions});
```

32,832 labeled graphs classified at orders 4 and 6; 193,672 exact attachment-difference checks of the correlated observer weight.
