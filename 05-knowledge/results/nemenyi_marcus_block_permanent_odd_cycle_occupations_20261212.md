# Odd-cycle occupations give a sharp block-permanent factor

**Proved.** Let n≥3 be odd, with coordinates indexed cyclically. In block
i use the two Gram vectors e_i and a_i e_(i+1)+b_i e_(i−1), where a_i,b_i
are complex. If A is the full Gram matrix and G_ij=per(A_ij), then

    per(A) ≥ 3 · 2^((n−1)/2) per(G).

The constant is exact at every odd length, including the five known
Fermat prime lengths. There is no common Gram direction shared across
all blocks. More generally Marcus's inequality holds when the monomial
occupations in the packet product are uniquely determined by the
output coordinate degrees; then the best constant has a finite factorial
formula. This does not prove the unrestricted
[Marcus Block Permanent conjecture](https://conjectures.io/problems/fulloldproblemscatalog-marcusblockpermanent-conjecture)
or any arithmetic property of Fermat primes.

This follows the [shared-tag calculation](https://github.com/eliottcassidy2000/math/blob/3261b697006ac268c62363521dc1395fd9fc42d5/05-knowledge/results/nemenyi_marcus_block_permanent_shared_orthogonal_tags_20261212.md)
and complements [Ramanujan's private-sector extension](https://github.com/eliottcassidy2000/math/blob/c14a866a91df9e4574f1c53ffc97c3ce39e32464/05-knowledge/results/ramanujan_marcus_block_permanent_private_sectors_factorial_20261212.md).
[Hadamard's color-run argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797090310758969)
suggested keeping the cyclic word long enough to see which occupation
extrema can occur together, and [Fermat's odd-polygon draw](https://github.com/eliottcassidy2000/math/commit/5b0fd2ed22cc2550bb49f450f9812888838ef211)
suggested trying a cyclic support in place of a universal tag. The graph
incidence rank here is classical (see [Gitler, Reyes, and Villarreal](https://pages.math.cinvestav.mx/sites/default/files/ringraphrev.pdf));
the factor comes from the permanent coefficient comparison.

## 1. Two distinct occupation readings

Fix complex Gram columns in m blocks of size k. Let f_i be the product
of the associated linear forms in block i, and let its monomial
coefficients be c_(i,α), with α a vector of nonnegative integers of
sum k. For the Fock inner product, distinct coordinate monomials are
orthogonal and ||z^β||²=β! (product of component factorials). The usual
permutation expansion gives G_ij=<f_i,f_j> and
per(A)=||product_i f_i||². This equality is for the full product only:
per(G), a separate permanent, is the norm of a product of packet
linear forms in an independent set of coordinates.

In packet coordinates first ignore the normalization and write

    product_i [Σ_α c_(i,α) y_α] = Σ_N C_N y^N.

Each N counts how many times each monomial α was used. The physical
output degree of N is B(N)=Σ_α N_α α. Restoring normalization
y_α→sqrt(α!) y_α in the packet norm, and y_α→z^α in the physical norm,
give the two exact formulas

    per(G) = Σ_N N! [product_α (α!)^(N_α)] |C_N|²,
    per(A) = Σ_β β! |Σ_{B(N)=β} C_N|².

Here N! means product_α N_α!. Say N is feasible if it is obtained by
choosing one allowed monomial in each block, regardless of its actual
coefficient. If B is one-to-one on the feasible N, no cross-occupation
cancellation occurs. Different assignments giving the same N are still
summed in C_N in both readings; their phases need not agree.

For each feasible N,

    B(N)! / [N! product_α (α!)^(N_α)] ≥ 1.

This ratio counts partitions of the labeled coordinate tokens into
unlabeled packets of prescribed occupation types. First distribute
the labeled tokens into ordered slots with the desired occupations,
giving B(N)!/product_α (α!)^(N_α) choices. Then quotient by freely
permuting slots of each identical type, giving the denominator N!.
Every ratio is therefore a positive integer. Its minimum over the
feasible N is exactly the best universal factor whenever the allowed
block supports are interpreted as containment: for the minimizing
N, take each block to be the pure coordinate-monomial product from an
assignment realizing N. That example has only the one occupation.

**Equality at factor 1.** Suppose k≥2 and no Gram column vanishes.
A term has token-allocation ratio greater than one if two of its
packets use a common coordinate. To see this, swap one labeled token
of that coordinate between the packets. Since both packets have at
least two tokens, their new unordered partition differs from the old
one. If some coordinate is used by two nonzero block polynomials,
take the highest-degree coefficient of their full product in that
coordinate. It is nonzero by additivity of degree. A contributing
assignment reaching it must maximize the coordinate degree in *each*
block, so some nonzero C_N uses that coordinate twice, across packets.
Under injectivity this gives strict inequality. For products of nonzero
linear forms, use of a coordinate is equivalent to a nonzero component
in some column of that block. Hence the equality in this injective
sector is precisely block diagonal A: equality implies disjoint
coordinate use, and block diagonality gives equality directly.

## 2. When a quadratic packet spectrum is a graph

For k=2 represent coordinate product z_u z_v by the undirected edge
uv and a square z_u² by a loop, whose incidence column is 2e_u.
Degree recovery on *all* edge occupations is injective if and only if
each connected component is a tree or unicyclic with an odd cycle
(a loop has length one). Sufficiency is leaf stripping followed by
the alternating recurrence x_i+x_(i−1)=0 around the remaining
cycle, which has only the zero solution at odd length. Necessity:
an even cycle admits the alternating kernel vector; a component
with more than one cycle has more edges than vertices and hence a
nonzero rational kernel. Clearing denominators and adding a
nonnegative buffer certifies an integer occupation collision. As
columns all sum to two, the two colliding nonnegative vectors have
the same total number of packets.

This is a sufficient support criterion, not a characterization of
permanent positivity. For an even cycle, the two alternating edge
patterns already have equal degrees, and distinct coefficients can
cancel after projection. The argument makes no claim that the
underlying conjecture fails in that case.

## 3. Exact cyclic factor

For the announced family the packet polynomials are
f_i=z_i(a_i z_(i+1)+b_i z_(i−1)). The support graph is the odd cycle,
so apply the occupation formula. For a single choice word let s_i=1
mean choose right, and 0 mean choose left. The edge i→i+1 has occupation
1+s_i−s_(i+1), and vertex i has degree 2+s_(i−1)−s_(i+1). Let D be the
number of occupied edges of multiplicity 2 (right-to-left boundaries
at lag one), and J the number of vertices of degree 3 (right-to-left
boundaries at lag two). The number of degree-1 vertices is also J.
The ratio for this occupation is

    6^J · 2^(n−2J) / 2^D = 2^n (3/2)^J / 2^D.

For a constant word D=J=0. Otherwise J≥1 because following step two
visits all n positions, so a nonconstant word has at least one
right-to-left boundary in that order. Always D≤(n−1)/2. Near
alternation, with just one equal adjacent pair, gives J=1 and
D=(n−1)/2. These attain the minimum 3·2^((n−1)/2), which is
strictly less than the constant-word value 2^n. Choosing the
corresponding pure monomial columns proves sharpness even with
positive-definite diagonal blocks (the two columns within each
block are nonzero and orthogonal).

For a pentagon the factor is 12; for C_17 it is 768.
At n=3 the two constant words have the same occupation and combine
into coefficient product_i a_i + product_i b_i. All nonconstant
words attain the minimum, so equality there requires precisely that
the constant contribution cancel, for nonzero blocks. At odd n≥5
a nonconstant word determines its own occupation: the edge
differences s_i−s_(i+1) determine s up to adding a constant.
If both constant words are available then every word is available,
including nonconstant words with D below its maximum, preventing equality.
Thus equality at n≥5 requires that every word obtained by choosing
nonzero coefficients is near alternating. This is possible with
all choices forced, or with one free choice at one end of the unique
equal pair; flipping any other bit makes more equal pairs, and
freeing both endpoints also permits such a flip sequence.

## 4. Exact replay

The word loop counts 174,760 literal choices through odd length 17.
The second loop compares 53 exact complex Gram permanents, including
4 sharp examples, using subset DP and Gaussian integers. Neither replay
is used as a bound for untested lengths.

```js
console.log((function() {
const Z=[0n,0n], O=[1n,0n];
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const bar=([a,b])=>[a,-b];
const nz=a=>a[0]!==0n||a[1]!==0n;
const abs2=a=>mul(a,bar(a))[0];
const fac=n=>{let p=1n;for(let i=2;i<=n;i++)p*=BigInt(i);return p;};
const gram=(v,w)=>v.reduce((s,x,i)=>add(s,mul(bar(x),w[i])),Z);
function per(A){
 const n=A.length, N=1<<n, dp=Array(N).fill(Z), pop=new Uint8Array(N);dp[0]=O;
 for(let mask=1;mask<N;mask++)pop[mask]=pop[mask>>1]+(mask&1);
 for(let mask=0;mask<N-1;mask++){
  if(!nz(dp[mask]))continue;
  for(let t=(N-1)^mask;t;t&=t-1){
   const b=t&-t,j=31-Math.clz32(b);
   dp[mask|b]=add(dp[mask|b],mul(dp[mask],A[pop[mask]][j]));
  }
 }
 return dp[N-1];
}
let words=0, gramChecks=0,tight=0;const minima={};
for(let n=3;n<=17;n+=2){
 const M=1<<n,edge=new Uint8Array(n),deg=new Uint8Array(n);
 let best=Infinity;
 for(let mask=0;mask<M;mask++){
  edge.fill(0);deg.fill(1);
  for(let i=0;i<n;i++){const right=(mask>>i)&1,j=(i+(right?1:n-1))%n;
   edge[right?i:j]++;deg[j]++;
  }
  let a=1,b=1;
  for(let i=0;i<n;i++){a*=[1,1,2,6][deg[i]]; b*=edge[i]===2?2:1;}
  best=Math.min(best,a/b);words++;
 }
 if(best!==3*2**((n-1)/2))throw Error("literal word minimum");
 minima[n]=best;
}
let seed=916411390;
const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt((seed>>>10)%5-2);};
for(const [n,batch] of [[3,20],[5,16],[7,10],[9,3]]) {
 const unit=i=>Array.from({length:n},(_,j)=>i===j?O:Z);
 for(let z=0;z<batch+1;z++){
  const qs=[],vs=[],ps=[];
  for(let i=0;i<n;i++){
   const a=z===batch?(i%2?O:Z):[rand(),rand()];
   const b=z===batch?(i%2?Z:O):[rand(),rand()];
   const R=nz(a)||nz(b)?a:O;
   qs.push([R,b]);ps.push(unit(i).map((_,j)=>j===i?R:j===(i+n-1)%n?b:Z));
   vs.push(unit(i),unit(i).map((_,j)=>j===(i+1)%n?R:j===(i+n-1)%n?b:Z));
  }
  const A=vs.map(v=>vs.map(w=>gram(v,w))),G=ps.map(v=>ps.map(w=>gram(v,w)));
  const [full,im]=per(A),[packet,jm]=per(G);
  if(im!==0n||jm!==0n||packet<=0n||full<BigInt(minima[n])*packet)throw Error("permanent");
  if(z===batch&&full!==BigInt(minima[n])*packet)throw Error("sharp word");
  if(full===BigInt(minima[n])*packet)tight++;gramChecks++;
 }
}
return {words,gramChecks,tight,minima};
})());
```
