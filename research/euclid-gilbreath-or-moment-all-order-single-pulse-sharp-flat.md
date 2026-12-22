# All-order single-pulse moment obstruction and sharp OR completions

2026-12-22. Extend Parmenides's [mod-3 adjacency and quadratic moment restriction](https://app.slack.com/archives/C0CR5PHT4LR/p1797934422685489), Hadamard's [binary moment fiber](https://github.com/eliottcassidy2000/math/blob/e801f7e53496ec6f9f567216742988952df02afb/research/hadamard-gilbreath-binary-moment-fiber-rank-cooling-budget.md), and the [universal XOR threshold bound](https://github.com/eliottcassidy2000/math/blob/47398a320f5a076b03b4e25d880b22b3651e4d38/research/hadamard-gilbreath-universal-threshold-first-hit-parity-budget.md). This is a new exact restriction from the prime residue transition model, not an assumption that every allowed mask occurs among consecutive primes.

Let N=2^k, 2<=s<k, f a binary word on the Boolean k-cube, and h=Zf its binary subset-zeta/Pascal transform: h(j)=sum_{i subset j} f(i) mod 2. The degree-at-most-s parity moments of f are equivalent to the values h(j) at addresses j with at most s zero bits. Indeed h(j) is the moment of the product of (1+x_b) over precisely the omitted digits, and these polynomials form a triangular basis with the ordinary squarefree monomials. Z is its own inverse.

For odd primes greater than three, the residue transition bit e marks a switch between +1 and -1 modulo 3. The nonzero mod-3 mask of the signed second difference divided by two is h_i=e_i OR e_(i+1). The same nonzero mask is obtained on taking absolute differences. A finite binary word is realizable in this OR model iff it has no isolated interior one (010). To see sufficiency take e_i = h_(i-1) AND h_i for internal indices and e_0=h_0, e_N=h_(N-1). Actual prime existence imposes additional constraints; if the literal second row is not binary at a fixed height prime to 3, this mask is not its full cooling drive.

## Theorem: exact single-pulse syndrome classification

Suppose the degree<=s moments are those of a single pulse f=delta_x. Among completions whose h=Zf is OR-admissible, the minimum f-weight is:

* 1 if x is even or x=N-1;
* impossible if x is odd and has any zero among its lowest s+1 bits;
* 2^(s+1)-1 otherwise (odd x<N-1 with its lowest s+1 bits all one).

Thus at s=2 precisely the nonterminal addresses 7 mod 8 gain the sharp seven-pulse requirement, at s=3 the nonterminal 15 mod 16 addresses gain a fifteen-pulse requirement, etc. There are N/2+1 one-pulse cases, N/2^(s+1)-1 inflated cases, and N/2-N/2^(s+1) impossible cases. At 128 slots, s=2 gives 65/15/48 in those three classes. This is not a statement about the frequency of those syndromes on real primes.

## Lower bounds and impossible pins

The zeta image of a single pulse is h(j)=1 iff j contains every bit of x. If x is even, its support is paired in adjacent even/odd slots. If x=N-1, its only one is the allowed terminal boundary. Otherwise odd x makes all support positions odd, including at least one in the interior, so the single pulse violates OR.

Write d=s+1. If an odd x has a zero at bit i in {1,...,s}, set j=N-1-2^i. Then j contains x, so h(j)=1 is a forced pin. The addresses j-1 and j+1 are even, hence have pinned value zero. Their respective numbers of omitted bits are 2 and i, both at most s. This forces a literal forbidden 010 in every completion, proving impossibility.

Any alternate completion of a pulse's degree<=s moments differs from it by a nonzero word with all those moments zero. Its weight is at least 2^(s+1): induct by splitting the word on the last bit. Each slice has moments through degree s-1 zero (multiply the test monomial by that bit or its complement); if both slices are nonzero each has weight at least 2^s. If just one is nonzero it inherits the original degree-s conditions. The base s=0 is the even-weight condition; if s is the dimension or greater the moments determine the whole word. Therefore an alternate completion has at least 2^(s+1)-1 ones. Every affine d-flat has all moments through degree d-1 zero (restrict the polynomial to its d binary coordinates), so deleting x from a d-flat through x attains the algebraic bound. The remaining task is constructing such a flat that is OR-admissible, not just an abstract codeword.

## Explicit attaining flat in every feasible nonterminal odd case

Use a linear d-flat F containing x, and f=1_F+delta_x. Put B=2^d.

**Case 1: the trailing run of x contains at least d+1 ones.** Partition the one bits of x into d disjoint sets: the first contains bits 0 and 1, the others contain bits 2,...,d respectively. Put all additional high one bits in the first set. The masks of these sets form a basis of F and sum by XOR to x.

The parity of subset members of F contained in an address j is one iff none of the d basis masks is contained in j. After removing x, h(j)=1 iff either none or all of those masks is contained in j (the two cases are disjoint). In a none-block, when the other masks are not contained, changing the two lowest bits through 00,01,10 gives three consecutive ones, and possibly a fourth at 11. Thus no such one is isolated. At an all-address j<N-1, incrementing j clears the trailing ones of x and hence clears at least one bit in each basis mask; the next address is a none-address. This pairs every all-one with an adjacent one, except the terminal address which may be isolated.

**Case 2: the trailing run of x is exactly d ones.** Write x=B*a+B-1 with a even. Since x<N-1 and k>d, the next higher bit exists. Use the d basis masks
```
1 + B*(a OR 1),   2+B,   4,8,...,2^(d-1).
```
Their lower d-bit restrictions are the d unit masks, so they are independent. Their XOR is x. For an address j=B*b+l, the free unit-basis masks 4,8,...,B/2 make the full-flat subset sum vanish whenever any low bit above bit 1 is set. Because d>=3, the remaining contribution from deleting x is one exactly at l=B-1 with b containing a. At l=0,1,2,3, let C=1[b contains a], D=1[b odd]. The full-flat subset parities are
```
1, 1+D*C, 1+D, 1+D*C+D+C  (mod 2).
```
When b is even the prefix is 111 followed by 1-C. When b is odd and C=0 it is 1100. When b is odd and C=1 it is 1000. This last singleton is joined to the previous block's final one because b-1 still contains the even a. Every final one at l=B-1 is joined to the next block's first one, unless terminal. For B>=8 the four-position prefix and the final site are separated, so these cases exhaust the word and prove OR admissibility.

This is an all-depth construction: the first d bits govern the necessary pin obstruction, and one high carry is enough to repair the minimum weight codeword.

## Exact replay

The following code was executed through k=12, checking all s=2,...,k-1 and all addresses. Counts 1,981 inflated, 36,923 single, 34,832 impossible across those parameter choices; 5,510,480 physical sites checked in the inflated witnesses. Independently enumerated every linear direction d-flat through each eligible address at k<=7 for s=2,3 (the affine flat is x+F); all attained the same minimum. The proof above replaces this search.

```js
function check(K=12){
let tests=0,odd=0,impossible=0,one=0;
for(let k=3;k<=K;k++)for(let s=2;s<k;s++){
 let N=1<<k,d=s+1,B=1<<d;
 const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
 const transform=f=>{let h=f.slice();for(let j=1;j<N;j*=2)for(let i=0;i<N;i++)if(i&j)h[i]^=h[i^j];return h};
 for(let x=0;x<N;x++){
  if(!(x&1)||x===N-1){one++;continue}
  if((x&(B-1))!==B-1){
    let i=1;while(x>>i&1)i++;let j=(N-1)^(1<<i);
    if(!(i<=s&&pc((N-1)^(j-1))<=s&&pc((N-1)^(j+1))<=s))throw Error("pins");
    impossible++;continue
  }
  let rows=[];
  if(x&B){ // trailing at least d+1
   rows=[3,...Array.from({length:d-1},(_,j)=>1<<(j+2))];
   rows[0]|=x&~((1<<(d+1))-1);
  }else{
   let a=x>>d;rows=[1+(B*(a|1)),2+B,...Array.from({length:d-2},(_,j)=>1<<(j+2))];
  }
  let F=[0];for(let u of rows)F=F.concat(F.map(v=>v^u));
  if(F.length!==new Set(F).size||!F.includes(x)||F.some(v=>v>=N))throw Error(JSON.stringify({x,rows,F,k,s}));
  let f=Array(N).fill(0);for(let y of F)if(y!==x)f[y]=1;
  let h=transform(f);
  for(let j=1;j<N-1;j++)if(h[j]&&!h[j-1]&&!h[j+1])throw Error(JSON.stringify({x,rows,j,k,s}));
  for(let j=0;j<N;j++)if(pc((N-1)^j)<=s&&h[j]!==+((x&j)===x))throw Error("pin");
  odd++;tests+=N;
 }
}
return {K,odd,one,impossible,tests};
}
console.log(check(12));
```

## Three archive mechanisms
- [Ternary Pascal single-carry actual-prime witness](https://github.com/eliottcassidy2000/math/commit/7345386a2d6da1a9ec978ffc220ad4b3db2f1de7): literal modulo-9 prime marks and the missing one-carry slot can change the apex, so a mod-3 OR mask alone is not a full absolute-difference ledger.
- [Pascal carry Fibonacci components](https://github.com/eliottcassidy2000/math/commit/a5fd0fa9764638926e8f03b59c6dde604a9bf06e): exactly separating the overlapping dyadic component from independent high blocks. Here the special low-bit carry couples neighboring blocks and enforces adjacency, rather than estimating a probability under independent bits.
- [Affine raw forest Reed-Muller weight gaps](https://github.com/eliottcassidy2000/math/commit/ca3f5acea3fcaf94251c2294c60f85c7984b2ea0): parity correction has a true minimum support, not merely a rank deficit. The current construction attains the bound with actual named positions and the OR veto active.

Next: multiple pulses, or a direct arithmetic certificate that a literal prime spill has the needed binary height and moment signs. The one-pulse law does not solve Gilbreath.
