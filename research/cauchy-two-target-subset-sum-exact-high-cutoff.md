# Two forbidden subset sums: the sharp one-slot deficit at high cutoff

The [Zhuang–Li–Cai–Yang preprint, §1.1 and §§2, 6](https://arxiv.org/html/2612.28414v1) establishes an asymptotic for Erdős #361, with one prescribed target. The high-cutoff one-target bound uses complementary pairs, while the small-cutoff proof preserves the safe set under reflection and changes the group by prime kernels. Here is a separate **exact two-target theorem** obtained by squeezing the equality case of the easy high-cutoff bound.

Let (1\le d<N) and let the ambient set be ([1,X]), (X\ge N-1). Maximize its subset (A) subject to **neither (N) nor (N-d)** being a sum of distinct members. Then the exact maximum is
```
floor(N/2) + max(0,X−N) − e,
e = 1 if d divides N and N/d is not 3 or 5; e = 0 otherwise.
```
For (X\ge N) the leading expression is (X-\lceil N/2\rceil) minus this exact defect. This is about the finite two-target quantity in the high-cutoff range, not the single-target proof for smaller cutoffs.

## Proof

Terms above (N) are free, and (N) is forbidden. Below (N), the pairs ({a,N-a}) contribute at most one apiece, and an even midpoint can contribute at most one. This gives \(\lfloor N/2\rfloor\). Taking the upper half ([\lceil N/2\rceil,N-1]) and removing (N-d) if present loses at most one: two distinct terms in the upper half sum to more than (N).

If (d\nmid N), take **all** positive multiples of (d) below (N), and from the upper half take the nonmultiples of (d) whose residues differ from (N\bmod d). Each reflected pair is saturated: if one entry is a multiple of (d), its partner has the forbidden residue; otherwise pick the high entry. The midpoint, if any, is retained because a midpoint in either excluded residue would force (d\mid N). Any subset summing to at most (N) uses at most one of the high nonmultiples. Its sum has residue 0 or the residue of that entry, never (N\bmod d). This construction actually avoids **all** positive targets at most (N) in the residue class (N\bmod d).

If (d\mid N), put (M=N/d). At equality, restriction to the multiples of (d) must itself saturate the corresponding modulo-(M) reflection pairs (with the midpoint included when (M) is even). Rescale by (d): the targets there are (M-1,M). The element (M-1) is forbidden, forcing 1 when (M\ge3). Inductively, if (i-1) is selected and (2\le i\le\lfloor M/2\rfloor), then (M-i) cannot also be selected because it is distinct from (i-1) and their sum is (M-1). Its partner (i) is selected (or, when it is the required midpoint, this exclusion is already a contradiction). Thus the complete lower half would be selected. For even (M=2s\ge4), (s+(s-1)=M-1); for odd (M=2s+1\ge7), (s+(s-1)+1=M-1). The special case (M=2) loses the midpoint 1 directly. For (M=3,5), use respectively ({1}, {1,2}) on the multiples of (d), then all nonmultiples in the upper half. At most one high nonmultiple can be used, and its residue cannot sum to the divisible target. This attains equality in exactly those cases.

The archive's [complementary erasure pencils](https://github.com/eliottcassidy2000/math/commit/5c74c2cdcf280256e5cb4583431a47fb8c220f48) distinguish a total capacity from the jointly marked pairs achieving it. The [Gilbreath reflected progression ledger](https://github.com/eliottcassidy2000/math/blob/0baba769757cec940c861d932f0c8b1ac1954012/research/gilbreath-exact-extreme-folds-linear-residue-piece-budget.md) likewise tracks actual residues rather than an interval hull. Here those marks give the divisibility test and the two small exceptional quotients. There is no transference of the result to consecutive primes.

## Exact small replay

This checks every subset below (N) that avoids (N), for all 153 pairs ((N,d)) with (N\le18).

```js
let tests=0;
for(let N=2;N<=18;N++){
  const best=Array(N).fill(0);
  function visit(i,mask,count){
    if(i===N){
      for(let n=1;n<N;n++)if(!(mask>>BigInt(n)&1n))best[n]=Math.max(best[n],count);
      return;
    }
    visit(i+1,mask,count);
    const a=mask|(mask<<BigInt(i));
    if(!(a>>BigInt(N)&1n))visit(i+1,a,count+1);
  }
  visit(1,1n,0);
  for(let d=1;d<N;d++){
    const j=N/d, defect=Number(N%d===0&&j!==3&&j!==5);
    if(best[N-d]!==Math.floor(N/2)-defect)throw Error([N,d,best[N-d],defect]);
    tests++;
  }
}
if(tests!==153)throw Error(tests);
```
