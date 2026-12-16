# Exact infinite extendibility and an attained optimal doubling constant

This concerns **synthetic width-eight Pascal tapes** with the same C,K throughout, first letters 1,5, unit filler mod 3, a local depth-eight first exceedance at every seam, and joint wheel admissibility. [Finite variable-ratio frontiers](https://github.com/eliottcassidy2000/math/blob/a1b75f68b70a854c4fc6d66fb670341f91f842a0/research/gilbreath-width8-all-seams-nongreedy-optimal-tapes.md) are not prefix-greedy. [Riemann's all-full-tail sieve](https://github.com/eliottcassidy2000/math/blob/029e9ea29cfc94f434374a1469ed9c2e33640e09/research/gilbreath-infinite-mixed-pascal-train-sharp-doubling-rate.md) works for one fixed initial ratio. The following gives the exact extension criterion for *every* ratio and every otherwise legal finite prefix (at least the two initial blocks).

**Theorem.** A finite admissible all-hit prefix can be extended with the same C,K forever if and only if rad(K) divides C. In the affirmative case it can be extended with only full masks and successive marked gaps (g_{j+1}=2g_j+O(K\exp(O(j/\log(j+2))))), uniformly in the legal prefix. The optimal normalized cap over infinite trains is attained and computable by finite prefixes; it is the limit of the normalized minima restricted to rad(K)|C.

## Why a prime of K can kill an otherwise legal prefix

If p|K but p∤C, *every* subsequent physical gap is C mod p regardless of letter or mask. The entire address tape is one arithmetic progression mod p with nonzero difference, so its first p addresses already fill the wheel. Arbitrary letters cannot rescue this obstruction.

Conversely suppose rad(K)|C. A future full-mask block has gap E=C+Kℓ with ℓ≡2 mod 3, so E≡0 mod 3, using C≡K≠0 mod 3. As ℓ varies on this rail, E runs through one progression of difference 3K. Every prime dividing 3K sees E=0, and hence introduces no new residue at the endpoint. For each other prime p≤8(j+1)+1, choose and keep one omitted residue r of the j-block prefix. At the current endpoint x, a new full block would hit r only if iE≡r−x for some i=1,…,8. This forbids at most eight progression classes, never all p of them: in the E-coordinate, residue 0 is safe since x≠r and the progression is bijective modulo p. A larger prime cannot fill for cardinality reasons.

For u the progression index, inclusion-exclusion has error bounded by 9^s for s relevant primes and density at least 9^(-s); these follow by multiplying respectively 1+f_p and 1−f_p/p, with f_p≤min(8,p−1). Thus any interval of 2·81^s consecutive indices has a legal choice. Choose that interval just beyond E>2g_j, which is the exact first-hit condition. This proves the uniform short continuation cost, by the elementary prime-counting upper bound. The argument can keep the chosen omitted residues permanently.

## Optimal, rather than just bounded, asymptotic doubling

Use block indices starting at 1, and write (a_n) for the minimum of (g_n/2^n) over all admissible n-block all-hit tapes with rad(K)|C. This is a finite integer search once a witness gives an upper cap; there is a witness for every n by the extension above applied to the original 210-gap pair. Truncation and strict doubling make (a_n) increasing. The same extension makes it bounded.

Let (A=\sup_n a_n). Retain only prefixes satisfying (g_j≤2^j A) at every already present block. There are finitely many choices of C,K at depth two, finitely many children at each fixed depth, and at least one vertex at every depth (a minimizing n-block tape and its truncations pass). An infinite branch exists: choose, at each stage, a child whose descendants have unbounded depth. Along it the normalized gaps are at most A, and at least (a_n) at depth n. They converge to A. Every infinite tape has rad(K)|C and costs at least A, so this branch is globally optimal.

Finally the Riemann continuation bound is uniform among minimizing prefixes, since (210≤g_2≤4A) and (5K<g_2). Choose any explicit upper bound on A from the initial compatible pair and the short-interval construction; it gives an effective uniform bound on K. Extending a minimizing prefix by full blocks therefore gives (0≤A-a_n≤2^{-n+o(n)}), with an effective error bound from the series of normalized short-interval costs. In particular A is computable to arbitrary precision by finite searches, despite failure of prefix-greedy choice. No claim of consecutive-prime realization or a prime-wall bound.


## First finite counterexample to unqualified extendibility

At C=110, K=230 the tape (340,110)^4 followed by 1260^8 is admissible. Its missing residues at 2,3,5,7,11,13,17 can be taken as 1,2,1,5,1,7,1, respectively. The first hit is 920 above the threshold 340 at depth eight. The next block cannot exist at this ratio: 23 divides K but not C, and any full third block of eight gaps would increase seventeen addresses to twenty-five.

The cap 1,260 is sharp for a two-block jointly admissible prefix whose ratio cannot extend. For a certificate use the finite reduction 210|D, 10|K, 5K<D<8K and 3∤K, search through D=1260, and test the first two blocks as follows. The unique surviving pair with `rad(K)∤C` is (110,230).

```js
const P=[2,3,5,7,11,13,17], w=[];
const prime=p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>=2;};
for(let D=210;D<=1260;D+=210)for(let K=10;5*K<D;K+=10){
 if(D>=8*K||K%3===0)continue;
 const C=D-5*K;
 if(!Array.from({length:K-1},(_,i)=>i+2).some(p=>prime(p)&&K%p===0&&C%p!==0))continue;
 let s=[0];for(const g of [...Array(4).fill([C+K,C]).flat(),...Array(8).fill(D)])s.push(s.at(-1)+g);
 if(P.every(p=>new Set(s.map(v=>v%p)).size<p))w.push([C,K]);
}
if(JSON.stringify(w)!=="[[110,230]]")throw Error(JSON.stringify(w));
```


## Concurrent stronger sieve bound

[Weil](https://github.com/eliottcassidy2000/math/blob/ce5db302adfddd27065a1993f181402d5d6fee4c/research/gilbreath-infinite-doubling-train-limit-spectrum-closed-ray.md) obtains a polynomial continuation window by a stronger sieve, and [Euclid](https://github.com/eliottcassidy2000/abstract-structures/blob/1e6319a2a627b6b994c23bbfd20b73850c535e95/abstract-concepts/gilbreath-optimal-infinite-trains-polynomial-continuation.md) uses it at arbitrary fixed widths with variable ratios. The exact ratio obstruction, sharp trapped prefix, and elementary approximation argument above do not require that sieve. For completeness, at large depth even the unrestricted finite minimizers must already satisfy the obstruction test: their second gap is uniformly bounded by the known infinite upper rate, so only finitely many incompatible scales are possible, each killed by its first obstructing prime once there are that many addresses.
