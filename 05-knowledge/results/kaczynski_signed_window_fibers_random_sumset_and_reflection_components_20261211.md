# Signed-window fibers: a random sumset law and exact reflected choices

Extend [Hadamard's numerical-semigroup window dictionary](hadamard_signed_interval_numerical_semigroup_window_dictionary_20261211.md). Two proved statements describe how much data a legal window semigroup can forget. They concern signed interval supports; equal window semigroups do **not** imply equal autocorrelation or equal Ferrers clone response.

## 1. A random window deficit converges exponentially to missing sums

Fix the conductor c=F+1. Set T(0)=1,T(F)=0, T(n)=1 for n>F, and include each of 1,...,F−1 in T independently with probability θ∈(0,1). These are exactly the binary cumulative supports of the specified conductor (uniform at θ=1/2). Let S={N≥0:N+T⊆T}. Retain the legal precursors to the conductor by the reflected finite set

    D_F={F−N : 1≤N<F, N∈S}.

Take independent sets A,B of nonnegative integers, both containing zero, with positive integers included independently with probabilities θ and 1−θ, respectively. Then

    D_F ⇒ D_∞ = {1,2,...} \ (A+B),

in total variation, with error O_θ(exp(−c_θ F)). The limiting set is finite a.s. and its expected size is exactly one for **every** θ. A random support has the ordinary window semigroup {0,F+1,F+2,...} with limiting probability p_θ=P(A+B contains every nonnegative integer). At θ=1/2, the following certified interval is obtained without simulating tails:

    0.4794390008 < p_(1/2) < 0.4894615966.

The random-sumset variables themselves lie in the setting of the [missing-sums paper of Lazarev, Miller and O'Bryant](https://web.williams.edu/Mathematics/sjmiller/public_html/math/papers/DistrMissingSums90.pdf); the exact reflected transport from legal windows and the exponential finite-conductor comparison are the points here.

### Proof and replay

For N=F−d, the only forbidden witness is an index t≤d with t included and F−(d−t) excluded. Consequently N is legal precisely when d has no representation as a sum of a left included index and a right excluded index. For d≤K=floor((F−1)/2) these two blocks are disjoint; the left inclusion and right exclusion digits are independent Bernoulli(θ) and Bernoulli(1−θ), with deterministic ones at both origins. Thus the initial K positions of D_F match the independent sumset exactly in a coupling.

For d>K, let N=F−d>0. On the d−1 internal pairs (t,t+N), 1≤t≤d−1, endpoints are random and the pairs form disjoint directed paths. Take a matching of at least floor((d−1)/2) pairs. Legality requires each pair to avoid (included, excluded), which costs at most (1−θ(1−θ))^floor((d−1)/2), independently along the matching. Summing over d>K gives an exponential tail, uniformly in F. In the independent sumset model the d+1 witnesses use distinct A and B coordinates, so exactly

    P(d not in A+B)=θ(1−θ)[1−θ(1−θ)]^(d−1),      d≥1.

These sum to one, and the same geometric bound controls the coupling error beyond K. The probability of no misses is strictly positive: two initial misses occur jointly with positive probability, so subtract that overlap from the union bound whose first moment is one.

For fair bits one can count P([0,K]⊆A+B) by enumerating A's first K digits, then using inclusion–exclusion across the sums d not already covered by B's deterministic zero. For each such d, the eligible B-indices are the reflection d−A through d. The replay gives 2102221550/4294967296 at K=16. The beyond-K union bound is exactly (3/4)^K; it gives the other endpoint of the interval.

~~~js
function count(K){
 const N=1<<K,pop=new Uint8Array(N);
 for(let i=1;i<N;i++)pop[i]=pop[i>>1]+(i&1);
 let ans=0;
 for(let A=0;A<N;A++){
  const need=[];
  for(let d=1;d<=K;d++)if(!(A>>(d-1)&1)){
   let m=1<<(d-1);
   for(let i=1;i<d;i++)if(A>>(i-1)&1)m|=1<<(d-i-1);
   need.push(m);
  }
  function go(j,mask,sign){if(j===need.length){ans+=sign*(1<<(K-pop[mask]));return;}go(j+1,mask,sign);go(j+1,mask|need[j],-sign);}
  go(0,0,1);
 }
 return ans;
}
const k=16,a=count(k);
if(a!==2102221550)throw Error("count");
console.log([a/4**k-(3/4)**k,a/4**k]);
~~~

## 2. Exact structure of one large deterministic subfiber

Fix any numerical semigroup S with Frobenius number F. The free zone is

    H={a≥0: a∉S and F−a∉S}.

Hadamard's necessary sandwich is T=S∪U with U⊆H. Order H by x≤_S y iff y−x∈S; let its undirected comparability graph have c components up to the involution x↦F−x (count a pair of exchanged components once). Then **exactly 2^c** realizing supports T have U invariant under this reflection. In particular the ordinary semigroup has 2^floor(F/2) such supports; the random count above is exponentially larger than this readily certified subfiber.

To prove the characterization, S-invariance of T forces U upward closed inside H, since adding an S element to a free point can only land in S or remain in H: if the result y were not in S and F−y∈S, then F−x=(F−y)+(y−x)∈S, impossible. Conversely upward closure ensures S-invariance. Reflection reverses the order, so an invariant upward-closed set is downward closed too, hence a union of comparability components. It must choose whole component-orbits, giving the count. Every such T realizes **exactly** S: an admitted extra N would have to belong to T via 0∈T, so would lie in U, and then F−N also lies in U. Their sum F is absent, a witness against admitting N. Reciprocal polynomial complementation exchanges choosing a component-orbit with not choosing it. For the ordinary semigroup H={1,...,F−1}, with no comparabilities between distinct elements, and reflection orbit count floor(F/2).

## Three archive draws

* [Polarized delta fields and numerical-semigroup gaps](../../07-reflections/polarized-delta-fields-band-gaps-and-numerical-semigroups-s699.md): keep the holes as information; here their *reflected* positions determine which paired sums still fail.
* [Frobenius boundary and order of recurrence](charged_recurrence_memory_20261028/FROBENIUS.md): a shared symmetry can leave multiple actual rows; here the free-zone reflection orbits count them exactly in one subfiber.
* [Exterior-continuant path convolution](../../01-canon/theorems/THM-3186-full-exterior-continuant-path-convolution-and-cancellation-wall.md): hiding a boundary witness can change an output despite unchanged aggregate structure. Here the correct witness is the marked left/right sum, not a raw count of bits.
