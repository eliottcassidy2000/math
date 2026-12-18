# Ten mod-8 reads suffice, and are optimal, for four errors on a changed terminal

2026-12-18. Extends [Cauchy's rigid gate](https://github.com/eliottcassidy2000/math/blob/b91006b4dced5e87758606c4be82494bad4d5b5a/research/cauchy-gilbreath-first-rigid-gate-mod8-terminal-alias-cutoff.md), [Littlewood's interval coalescence](https://github.com/eliottcassidy2000/math/blob/925f33f22d1fd9e2d50b7a2d7656574091b8649e/research/littlewood-gilbreath-mod8-exact-53-row-alias-coalescence.md) and [Hardy's arbitrary larger or smaller terminal](https://github.com/eliottcassidy2000/math/blob/e374fa8453be9118aa73fa948ea128666a06bbfb/research/hardy-gilbreath-exact-residue-interval-terminal-readout.md). The new result is a sparse **optimal fault-tolerant** read bank, not a full resolution of Gilbreath.

Let the old right diagonal be b_0,...,b_(n-1), starting at the previous prime. Let v_0=p and v_(j+1)=|v_j-b_j| for the genuine next prime p. A candidate odd integer x exceeding the previous prime produces w_0=x, w_(j+1)=|w_j-b_j|. Read a residue of w_j mod 8 at selected row addresses. The reference observations are v_j mod 8.

## One rigid local reset, exactly two reads

An address j is a reset if
```
0 <= v_j < 8,  0 < b_j-v_j < 8,  2(b_j-v_j) != 0 mod 8.
```
If both w_j and w_(j+1) agree with their marked reference residues, then w_j=v_j. Indeed w_j=v_j+8k with k>=0. For k>=1 the comparison reverses because b_j-v_j<8, so its output is -(b_j-v_j) mod 8 instead of +(b_j-v_j). They are different. Hence k=0, after which every subsequent cell agrees **over the integers**, irrespective of all later readings. In particular a binary rise 0 -> 2 with driver 2 is a reset. This is the sharp integer companion to the Rule-90 parity shadow.

If e+1 disjoint reset pairs exist, reading their 2(e+1) addresses forces coalescence even when e arbitrary residue reports disagree. One pair must be intact. This also handles up to e adversarial read errors in the sense of possible labels whose noiseless trace differs from the reference in at most e positions. No prime assumption on the substitute, no bound on it, no mixed sign ledger, no initial congruence. For decoding on an independently corrupted reference as well, use the appropriate doubled error budget.

## Sharp lower bound before the final (mixed-parity) gate

For any fixed choice of m distinct reads in rows 0 through n-1, arbitrarily large x have w_j=x-S_j, S_j=sum of b_i for i<j. They agree at row j iff x ≡ c_j=v_j+S_j (mod 8). For p>3 all early absolute differences are even and reversing such a difference alters it by a multiple of 4. Therefore all c_j are p mod 4, and there are at most two classes mod 8. One class satisfies at least ceil(m/2) observations. If m<=2e+1, one can take x arbitrarily large in that odd residue class, with at most e discrepancies and a growing apex. Thus 2(e+1) is necessary as well as sufficient when the named disjoint reset pairs exist. It is a fixed bank lower bound, not a claim about a different adaptive decoder or about reading the final apex itself. The two large-input phases are exactly the quotient of the integer chart left when the modulo-4 shadow hides all even comparisons.

## Actual prime scan

Sieve through 30,000,000: 1,857,859 primes including 2. By storing only the first 385 entries of each right diagonal, scan every endpoint (not every hypothetical replacement). Greedily take the earliest local reset pair, then skip its two reading addresses before looking for another. For disjoint consecutive pairs this greedy choice maximizes the number available in a prefix.

| pairs | matching endpoint count (excluding prime 2) | latest ending row | prime attaining latest row |
|---:|---:|---:|---:|
|1|1,857,855|165|17,051,887|
|2|1,857,850|171|20,831,533|
|3|1,857,846|178|17,051,887|
|4|1,857,843|183|17,051,887|
|5|1,857,840|190|17,051,887|

The exceptions to five pairs are exactly 3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,67,89. For p>=97 the required five pairs lie strictly before the last gate (for n<=190 also checked separately, all later n exceed the maximum row). At 97, reset end rows 5,8,14,16,21; at 101 they are 9,11,13,17,24. Thus **ten strategically chosen mod-8 entries among the first 191 rows** protect every true terminal p>=97 up to 30 million against four wrong residue reports. Ten is sharp for arbitrary larger odd integer substitutes and fixed early read banks. Pure binary rises alone also furnish five pairs at every p>=97 with exactly the same latest row 190; a subset of early exceptions differs. So the simple 0-to-2 gate suffices at that range, no need for general local reset search.

A separate exact finite wall check: v_384<=2 at every endpoint with n>=384 (first value 1 at n=384, maximum 2 first at p=2663). The 384 leading apices through p=2659 were checked directly, all 1. At all later endpoints row 384 is even, hence 0 or 2. All deeper nonleading cells remain 0 or 2 by induction on row depth, and each leading cell remains 1 by |1-0|=|1-2|=1. This establishes the wall for the stated finite prefix, independently of the replacement test. It is not a new record for Gilbreath verification, nor an unbounded theorem. The open step is forcing sufficiently frequent actual-prime resets or a cap-two boundary indefinitely.

## Replay (JavaScript; exact integer operations)

```js
const B=30000000,H=384,K=5;
const is=new Uint8Array(B+1).fill(1);is[0]=is[1]=0;
for(let p=2;p*p<=B;p++)if(is[p])for(let j=p*p;j<=B;j+=p)is[j]=0;
let D=new Int32Array(H+1),N=new Int32Array(H+1);D[0]=2;
let i=0,cap=0;
const R=Array.from({length:K},()=>({count:0,end:0,prime:0,except:[]}));
const Q=Array.from({length:K},()=>({count:0,end:0,prime:0,except:[]}));
for(let p=3;p<=B;p++)if(is[p]){
  i++;let n=Math.min(i,H);N[0]=p;let k=0,l=0,prev=-2,prevR=-2;
  for(let j=0;j<n;j++){
    const v=N[j],b=D[j],r=N[j+1]=Math.abs(v-b);
    if(k<K&&j>prev+1&&v<8&&v<b&&b-v<8&&(2*r)%8){
      const s=R[k++];prev=j;s.count++;
      if(j+1>s.end){s.end=j+1;s.prime=p;}
      if(p>=97&&k===K&&j+1>=i)throw Error("not early");
    }
    if(l<K&&j>prevR+1&&v===0&&b===2){
      const s=Q[l++];prevR=j;s.count++;
      if(j+1>s.end){s.end=j+1;s.prime=p;}
      if(p>=97&&l===K&&j+1>=i)throw Error("not early");
    }
  }
  if(i<=H&&N[i]!==1)throw Error("early wall");
  if(i>=H){cap=Math.max(cap,N[H]);if(cap>2)throw Error("cap");}
  for(;k<K;k++)R[k].except.push(p);
  for(;l<K;l++)Q[l].except.push(p);
  [D,N]=[N,D];
}
console.log({i,cap,R,Q});
```

## Archive transfers and the outer theory

- [Smith staircase network, July 15](https://github.com/eliottcassidy2000/math/commit/624de75a76cd058a0b422ca8679ea5c4d143ddde): serial parallel bundles carry harmonic resistance and factorial tree count. Our serial folds carry an exact two-terminal residue progression; a local reset is an integer state separator, not a small effective resistance. The general construction is a sequence of local relations whose composition collapses a marked fibre to a point.
- [Displacement Young partitions, July 19](https://github.com/eliottcassidy2000/math/commit/87706e843081a0c924398e7f65a86f9cf5e53d0e): the AP13 doubled staircase and GW one-box move provide a prototype for naming the marked address of a height. Sorting reset pairs by output alone loses their position and the disjointness needed for fault tolerance.
- [Hidden compositions of the square-sum tetrahedron, November 13](https://github.com/eliottcassidy2000/math/commit/4933103908ee848fa38d611ca8d1fd7527c515ae): the three opposite-edge matchings of K4 share a sum but retain different pairings. In our two-phase chart two nearby observations isolate an integer, while the total count by itself permits a large-input branch. The paired-read matching, not just its cardinality, carries the sufficient certificate.
- [Seven danger-AP coverage wall at p=29, July 19](https://github.com/eliottcassidy2000/math/commit/42dc07e9b4e53eb3cdf3192f9b702845670c3500): the quantized seven-tile minimum is a distinct capacity problem. Here 29 is an alias apex (Hadamard), difference 28=7*4; an exact covering/phase count is needed in each model, not just a shared numeral.

Absolute shtuka analogy: a marked local comparison may enforce exact lifting with a bounded integer chart; merely knowing the reduction and sign category does not. The sharp two-phase lower bound exhibits the missing height if the local reset is absent. No global Frobenius gluing or absolute-shtuka existence follows.
