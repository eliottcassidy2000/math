# Exact minimal source support of a Gilbreath apex

This sharpens [Erdős's one/two-apex label read](https://github.com/eliottcassidy2000/math/commit/f0ddd6fcd8a7ea527b581f216264ad3f6d664ec8) and Riemann's independent sharp worst-case exception at three source labels.

**Theorem.** For N oriented gaps on N+1 source labels, vary every comparison sign above the fixed gap row. The minimum number of nonzero **integer source coefficients** at the apex is exactly
```
2                              N=1
3                              N≥2 is a power of two
2^popcount(N)                  otherwise.
```
All bounds are attained on strictly realized positive integer gap tapes. Hence one apex always recovers all ordered labels under an exact coefficient-vector decoder precisely when N+1 is a power of two or N=2. In every other case two overlapping dyadic apices suffice, and one formal read cannot guarantee recovery. The latter lower bound is for the integer/formal model, not proven for actual consecutive primes.

## Operators with a fixed final gap difference

For a finite coefficient word, use polynomial coordinates and let D_m=1−z^m, E_m=1+z^m. Write D=D_1. A single backward expansion of a signed apex coefficient word is D diag(ε), with an independently chosen sign at every site. The first, oriented prime-gap row is fixed, so the very last expansion from gaps to source coefficients is simply D (up to a global sign). For N≥2 the last TWO expansions are therefore D² times a freely signed preceding profile. Every source coefficient polynomial is divisible by (1−z)² in this case.

The mod-2 coefficient pattern is the degree-N Pascal row, independent of signs. Lucas gives at least 2^popcount(N) nonzero coefficients. For N a power of two this is just two endpoints, but a polynomial supported on two distinct sites cannot have a double root at 1 unless zero. So the minimum is at least three there.

## Dyadic difference and sum blocks

For every m=2^j, m ordinary backward expansions can realize D_m on ANY incoming finite word up to one named output diagonal of signs. Proof by induction. The base m=1 is immediate. Pick q with q_(i+m)=−q_i. Then, also on zero-extended finite words,
    D_m diag(q) D_m = diag(q) D_(2m).
Use the m-layer compiler twice, correcting its first output signs in the diagonal immediately before the second compiler. The resulting last diagonal simply combines with q. The same compiler, with an anti-m sign choice at its input, realizes E_m up to signs, since D_m diag(q)=diag(q) E_m. These are literal integer identities, not just parity.

Hence for a dyadic A, the polynomial R_A=1+z+...+z^(A−1)=∏_{2^j<A} E_(2^j) is realizable as an absolute profile from the singleton in A−1 ordinary expansions. Multiple such sum blocks can be composed, correcting the output diagonal at each next input.

Now if N has two or more binary ones, choose two different dyadic summands A,B in its unique binary decomposition. If N is a power of two ≥2, put A=B=N/2. In A+B−2 expansions from the initial singleton, realize the profile R_A R_B using the sum blocks. If N had further binary summands C, apply their D_C blocks, correcting signs before each next block. This uses N−2 ordinary expansions in total. The resulting diagonal can still be corrected in the penultimate free-sign unit expansion, followed by the final fixed D. The output is exactly
    D² R_A R_B ∏ D_C = D_A D_B ∏ D_C.
For distinct dyadic summands, every subset sum is distinct and the coefficients are ±1, giving the support lower bound 2^popcount(N) exactly. When A=B=N/2 the output is 1−2z^(N/2)+z^N, giving exactly three nonzero coefficients. Thus the fixed oriented gap row is respected even when its parity erased additional information.

## Actual positive integer tape realization and unknown residue labels

Every complete comparison sign chart is strictly realizable on positive integer gaps: start from a positive integer apex and recursively integrate the chosen signed differences downward, adding a sufficiently large integer constant to make each parent row positive. Each signed strict comparison is thus achieved. Given ANY prescribed base gap residues modulo q, scale this strictly interior integer gap vector by a sufficiently large multiple of q and add representatives of those residues; all finitely many strict signs persist. Consequently the zero coefficients above create a genuine ambiguity between two integer tapes whose selected source lists differ at an erased index, provided there is a choice of palette label at that index consistent with order. This does not assert the same sign chart can be attained by the primes selected by Lau.

If N+1 is not one of the exceptional sizes, a full-row apex has a possible erased label, whereas any lower cell necessarily misses a label outside its interval. In the worst-case unknown-list formal model no one read is sufficient. The two overlapping dyadic apertures from Erdős resolve the ambiguity.

## Exact count recurrence for all formal apex coefficient vectors

Let P_k be the distinct absolute gap-coefficient profiles after k−1 expansions from a singleton, P_1={ (1) }. A next profile is obtained by keeping the first/last magnitudes, and independently taking a_i+a_(i−1) or |a_i−a_(i−1)| at each internal site. Relative signs along a chain can always be chosen independently. The signed D expansion is injective by prefix sums, so
    #A_(k+1)=Σ_{a∈P_k} 2^#{i:a_i≠0}.
The final oriented gap expansion is itself injective, so this counts actual distinct formal source vectors as well. It avoids enumerating sign-board ancestry. A global sign at each layer can be folded; for N≥2 the full formal dictionary has at most 2^((N²−3N+4)/2) per ordered N-gap interval. This improves the earlier finite 2^(N(N−1)/2) board bound, but not its quadratic leading coefficient.

Exact computed counts by N=1,…,10:
    1,2,4,12,64,540,9024,283632,18574848,2163272732.
The last three extend the seven-gap census. Absolute profile counts for k=1,…,9:
    1,1,2,4,26,164,2839,72558,5497081.
JS replay (k=9 uses millions of states):
```js
let P=new Set(["1"]);
let counts=[1n];
for(let k=1;k<=9;k++){
 let z=0n;
 for(let s of P) z+=1n<<BigInt(s.split(",").filter(x=>x!=="0").length);
 counts.push(z);
 if(k===9)break;
 let Q=new Set();
 for(let s of P){
  let a=s.split(",").map(Number),v=[a[0]];
  function go(j){
   if(j===a.length){Q.add(v.join(",")+","+a[a.length-1]);return}
   let d=Math.abs(a[j]-a[j-1]),sum=a[j]+a[j-1];
   v.push(d);go(j+1);
   if(sum!==d){v[v.length-1]=sum;go(j+1)}
   v.pop();
  }
  go(1);
 }
 P=Q;
}
console.log(counts.map(String))
```

Three archive transfers:
- [Terminal Pascal support and shared-borrow alignment](https://github.com/eliottcassidy2000/math/commit/5190e6ff8571fe46bd49fd9e75e66ba841c0488f): correct the output diagonal before composing the next overlap, instead of forgetting the marked signs.
- [Matched-pair histogram support enumerator](https://github.com/eliottcassidy2000/math/commit/c8481535c850ff8ef1a340be6377722fe0f9ddb6): a profile and named nonzero positions recover the exact count after quotienting out redundant history.
- [Opposite Pascal ribs discrete Pareto frontier](https://github.com/eliottcassidy2000/math/commit/0a6b40a1c7bbc51b9b858aa84c7f7b299a4cc095): distinguish the parity lower bound from the integral attaining witness. Here the double-root obstruction is precisely the extra nonzero source that the two-endpoint binary mask cannot see.

No assertion about the Gilbreath prime-3 wall or π digit occurrence follows without further arithmetic constraints.
