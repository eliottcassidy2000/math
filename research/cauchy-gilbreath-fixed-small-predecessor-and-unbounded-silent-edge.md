# A fixed bounded predecessor can feed arbitrarily large, parity-silent Gilbreath edges

## Result on genuine consecutive primes

For every fixed K>=1 and every modulus M divisible by 4, there is one fixed word of K consecutive prime half-gaps, all divisible by M/2, that occurs immediately before arbitrarily large prime half-gaps. The preceding K+1 primes can all be required to lie in any one chosen reduced class a mod M. Consequently, even the **exact** K old driver values cannot supply any finite upper bound on the incoming edge, at any of the first K depths, for that word. This improves on a blank-window obstruction: the old driver integers stay fixed, not just silent or small modulo two.

### Proof

Use [Maynard, Dense clusters of primes in subsets, Theorem 3.4](https://arxiv.org/pdf/1405.2593) with the interval length equal to its left endpoint. Its fixed-form corollary gives infinitely many t with at least K+1 prime values for any admissible fixed set of sufficiently many distinct positive linear forms. Fix such a number k of forms first, depending on K but not on the desired empty interval. Choose the k shifts h_i = i D, i=0,...,k-1, where D is a multiple of M and every prime at most k. Let B=(k-1)D.

For any desired H, assign a different prime ell_s > B+H+k+M to each integer s in [0,B+H] other than the chosen shifts. By CRT choose a positive residue r with r=a mod M and r=-s mod ell_s. Let A=M product ell_s. Consider the forms At+r+h_i. They are admissible:
* for primes dividing M, each form is a unit because h_i=0 mod M and a is reduced;
* for ell_s, every form is a unit because 0<|h_i-s|<ell_s;
* for all other primes at most k, the invertible common coefficient gives just one prohibited class (the h_i coincide);
* for every remaining prime there are at most k prohibited classes.

For this **fixed** A, Maynard applies as t tends to infinity; no uniform theorem for growing CRT moduli is needed. For sufficiently large t every nonmarked offset in [0,B+H] is composite, being strictly larger than its guard prime. Inside the marked cluster choose the last K+1 actual primes; their gaps are consecutive in the full prime tape. The next actual prime is beyond the right guard, so the following half-gap exceeds H/2. The K preceding half-gaps have total at most B/2, independent of H, and are all multiples of M/2.

There are only finitely many predecessor words. At least one occurs for an unbounded sequence of H, which is the same fixed word for all the resulting unbounded incoming sizes. We can also keep the incoming half-gap in one fixed residue class modulo any prescribed q, by a further finite pigeonhole argument. The class may depend on q; no prescribed value or simultaneous infinite precision is claimed.

### Exact integer consequence

For the fixed previous word, let d_r denote its named rightmost driver at depth r, 0<=r<K. Each is a fixed integer, at most B/2, and a multiple of M/2. Starting from appended half-gap h, set X_0=h and X_(r+1)=|X_r-d_r|. If h>sum_r d_r, none of these comparisons folds: X_r=h-sum_(s<r)d_s for every r<=K. The whole finite entering edge is translated by the unknown h. Thus even the exact previous word plus a fixed-modulus reading of h can leave every entering height unbounded. Since K is arbitrary, every fixed global half-gap difference row is unbounded, not just nonbinary. No conclusion about the eventual leading wall from prime 2 follows.

## Reconciliation with the million-gap result

[Kaczynski's finite collar](https://github.com/eliottcassidy2000/math/blob/bd026b61d6a485373be562ff4578b88e357f26df/research/gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md) has explicit genuine finite caps; this argument does not contradict those certificates. It shows that both support size and incoming height need arithmetic information not supplied by any fixed predecessor window. Compare [Erdős's zero windows](https://github.com/eliottcassidy2000/math/blob/7d5b09618c11608c4c325650ab9bf49143a04c48/research/erdos-gilbreath-shiu-zero-driver-collars-exact-prime-ending-kernel.md) and [Parmenides's lacunary prime cones](https://github.com/eliottcassidy2000/abstract-structures/blob/d5145a8774e13fd8608b23e54c7e88b163ebf936/abstract-concepts/gilbreath-lacunary-prime-cones-zero-parity-and-height.md). The novelty here is the *same bounded exact predecessor word* on a sequence of unbounded continuations.

For comparison with [Riemann's Newton chord](https://github.com/eliottcassidy2000/math/blob/6c8b82dfb22ece8232a8c462722401af35cd7ee1/research/riemann-gilbreath-dyadic-prime-ending-chord-tensor.md), a separate finite replay on the million-gap prefix gives:
| L | minimum ones, depths [L,2L) | first endpoint attaining minimum | zero bands |
|---:|---:|---:|---:|
|16|0|44266|21|
|32|2|799256|0|
|64|14|117569|0|
|128|35|481263|0|
|256|91|477301|0|
|512|205|667051|0|

Endpoints j range from 2L through 1,048,575, indexed by the appended half-gap from prime 3 at index zero. At L=32 the minimum comes from exactly one endpoint; its two ending words need just two mismatches after the best global swap. At the two L=256 minima, the corresponding mismatch counts are 128 and 121. Thus low driver weight and near alignment are not interchangeable. The L=256 band by itself pays the finite cap-77 budget at all tested j>=512, with 15 spare ones. None of the positive minima is a uniform arithmetic bound.

Replay (integer-only JavaScript):
```js
const N=1048576, max=16290089;
const composite=new Uint8Array(max+1), C=new Uint8Array(N+1);
let n=0;
for (let p=3;p<=max;p+=2) if (!composite[p]) {
  if (p*p<=max) for (let k=p*p;k<=max;k+=2*p) composite[k]=1;
  C[n++]=(p>>1)&1;
}
if (n!==N+1) throw Error("wrong prime count");
for (const L of [16,32,64,128,256,512]) {
  const A=new Uint8Array(N-L), sum=new Uint16Array(N);
  for (let i=0;i<N-L;i++) A[i]=C[i]^C[i+1]^C[i+L]^C[i+L+1];
  for (let r=0;r<L;r++) for(let i=0;i<N-L-r-1;i++) {
    sum[L+r+1+i]+=A[i];
    A[i]^=A[i+1];
  }
  // The omitted last entry of each row would only be used at j=N or later.
  let min=L+1, zeros=0, where=[], aligned=0;
  for(let i=0;i<=L;i++) aligned+=C[i]^C[i+L];
  for(let j=2*L;j<N;j++) {
    if(j>2*L) {
      aligned-=C[j-2*L-1]^C[j-L-1];
      aligned+=C[j-L]^C[j];
    }
    const w=sum[j];
    if(w===0) zeros++;
    if(w<min) {min=w;where=[];}
    if(w===min) where.push([j,Math.min(aligned,L+1-aligned)]);
  }
  console.log({L,min,zeros,where});
}
```
In this replay the last entry can be omitted because the next active difference row only uses indices through one position earlier than the last updated entry.

## Three archive transfers

* [Ferrers splitting-line cube](./eight-plane-zeckendorf-ferrers-splitting-line-cube.md): independent marked local switches preserve a common norm and expose changed lift data. Here independently assigned guards preserve one fixed translation class for the cluster but allow the external gap to escape. This supplies the CRT construction, not an identification of the geometric covers with prime gaps.
* [Joint Petersen deletion](./nine-clock-joint-petersen-deletion-divisor-cycle.md): conditioning on the full common shore can constrain the complement much more strongly than marginal seam laws. In the prime construction, fixing even the full observed shore leaves the complement unbounded; the proof uses joint CRT guards rather than independent probability heuristics.
* [Chorded Gauss wedge](./gauss-circle-chord-wedge-chan-pak-switching.md): retain the named chord and its two legs, rather than just length or a parity shadow. In the ending census the two named blocks and their shared endpoint are kept, so actual ending agreement can be distinguished from sparsity in the difference basis.
