# One silent whole-prime error has a graph-colouring repair, but no unpooled prime bank can correct it

Combine [Euler's sharp online one-whole-test erasure](./euler-row172-sharp-online-one-whole-prime-erasure.md), [the explicit sharp ceiling witness](./euler-row174-exact-cutoff-one-whole-prime-erasure.md), and the old K4/XOR tournament gluing idea. The distinction between an erased whole test and a silent wrong whole test is now exact.

Fix the 8,388,608 coarse half-gap bands and the actual prime tape used by Euler. Put C=6,943,751 and U=164,310,829 (the verified all-upper position bound). For any candidate tape on any stopping prefix, let b_p be one if the whole-prime-p test rejects that tape, allowing the prime p itself. The true tape has all b_p=0. The output property is equality at the available row 172.

## No unpooled bank can correct one silent wrong whole test

Euler's raw-gap edit at indices 1319937–1319938 from (15,9) to (17,7) replaces 20,831,249 by 20,831,253=3×6,943,751. All other positions remain the true primes. Thus even using *every prime*, the alternative tape has exactly two failed tests, 3 and 6,943,751. Row 174 differs, hence row 172 cannot agree either.

The two tapes can produce the same observed test transcript after one silent error each: report just one of the two failed prime tests. The true tape must flip that one bit; the false tape must flip the other. They can also agree after erasing both tests. No enlargement of the unpooled bank solves this. It is a sharp conceptual difference from a single erasure.

## Exact graph-colouring formulation for independent parity checks

Use the whole bank of odd primes through C. Form a graph G whose vertices are the tested primes and whose edges are the pairs {p,q} for which some candidate stopping tape has bad row 172 and exactly these two failed tests. This graph keeps *only* the information that matters for the one-error problem; tapes with more than two failed tests are already far enough from the true transcript.

Append r independently supplied parity readings of the whole-test vector. Represent their incidence matrix by the r-bit column c_p for each prime p. Because the online one-erasure theorem excludes every bad tape with zero or one failures, a bad tape can be confused with the true one after one silent error iff its failure support is a two-edge {p,q} and the additional vector c_p XOR c_q vanishes. Thus a fixed parity bank protects the desired row exactly iff c_p≠c_q on every edge. **The minimum additional parity-read budget is ceil(log₂ χ(G)).** This statement assumes one total error across the original and supplementary readings and that the latter are independent observations, not checks recomputed from the corrupted original readings.

## Eleven parity reads suffice without enumerating a single bad tape

The bad-pair graph is a subgraph of the product-threshold graph pq≤U. To see this, if pq>U then one (say q) exceeds sqrt(U). If q occurs as a factor of a composite in a candidate tape with only p,q failed, the other factors all belong to {p,q} or exceed C. Neither q² nor qp nor q times a prime greater than C can fit below U. Thus q could not actually have a failed test. This contradicts the definition of a two-failure support. It is essential here that the same U bounds every candidate stopping tape.

The odd primes ≤sqrt(U) form a clique of size 1526; the larger primes form an independent set. The smallest large prime is 12,821 and the largest small prime is 12,809, with product 164,224,189≤U, so the product-threshold graph has chromatic number exactly 1527. Assign different 11-bit labels to the 1526 small primes, and one unused label to all the larger primes. Eleven independent parity readings of the resulting colour bits then protect row 172 against any one silent whole-test error or any two whole-test erasures, at every stopping prefix and without any future data.

This is an upper bound on the actual extra checks needed: the true bad-pair graph might admit far fewer colours. The known lower witness supplies one explicit edge, hence at least one extra parity bit. The product-threshold colouring is sharp for that larger graph but not asserted sharp for the actual candidate graph.

```js
const U=164310829,n=Math.floor(Math.sqrt(U)),S=new Uint8Array(n+100);
for(let p=2;p*p<S.length;p++)if(!S[p])for(let q=p*p;q<S.length;q+=p)S[q]=1;
let a=[];for(let p=3;p<=n;p+=2)if(!S[p])a.push(p);
let L=a.at(-1),H=L+2;while(S[H])H+=2;
if(a.length!==1526||L!==12809||H!==12821||L*H!==164224189||L*H>U||Math.ceil(Math.log2(a.length+1))!==11)throw Error("colour count");
```

Three structural transfers: the K4 XOR mark distinguishes concordant and discordant failure labels; a marked Ferrers product board is now a genuine threshold colouring rather than only a scalar count; and the integral comparison atlas's common frame is essential because the same candidate tape must supply both failed tests. This is a finite coarse-data certification result, not a bound for all actual prime ancestries.
