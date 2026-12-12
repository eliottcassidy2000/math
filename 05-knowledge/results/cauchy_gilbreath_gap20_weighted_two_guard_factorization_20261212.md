# A two-site inclusion-exclusion law for the deepest gap-20 wheel defects

Combine [Weil's 7×2×3 factorization](https://github.com/eliottcassidy2000/math/commit/2377e61911b2f45e44417db0c58a9d6a02dd2d53) with [Nemenyi's two-guard frontier](https://github.com/eliottcassidy2000/math/commit/c16b3eecfb3f9941dcf51680b540a7b503f1f61a). The 42 size-198 boards of binary entry depth 29 have equal status as boards, but very unequal CRT address counts. Everything below is in one orientation of the same 208-site half-offset envelope, with at least one of the six bases retained.

| Extra physical deletions | Through 109 | Through 113 | Through 131 | Through 149 |
|--|--:|--:|--:|--:|
| 393, 422 | 3,700 | 9,100 | 1,497,600 | 9,164,188,800 |
| 393, 425 | 2,960 | 7,280 | 1,198,080 | 7,394,025,600 |
| 393, 435 | 0 | 14,800 | 3,040,000 | 18,597,302,400 |
| 395, 422 | 0 | 29,700 | 6,066,000 | 46,905,364,800 |
| 395, 425 | 0 | 41,520 | 8,500,800 | 62,453,723,520 |
| 395, 435 | 0 | 0 | 2,896,000 | 42,668,016,000 |

Each count is of odd starting classes modulo the indicated primorial for which the exact survivor set is one of the seven boards with that deletion pair. Only the 425 deletions have four final 2s (all other defects have one): among the depth-29 addresses their share is 4/9 through 109, 61/128 through 113, and approximately 41.81% through 131, versus 1/3 when weighting the 42 boards equally. These are finite CRT counts, not prime-tuple weights or measured frequencies of prime blocks.

## The alternative arithmetic parent

For all 42 boards, the physical 200-site parent is a possible exact 89-wheel image. There are no other compatible base masks for 40 of them. Each of the remaining two (the exceptional parent omits 39,222,288,402,414,527,588,617, and the second physical deletion is 422) has one additional exact 89-wheel precursor. It swaps omission 402 for 422, so the unresolved pair is {402,393} or {402,395}, not {422,393} or {422,395}. Its address count is zero through 139 because 402 cannot yet be guarded without losing a survivor. At 149 both alternate routes turn on, contributing 913,536,000 addresses in total. Thus even where an unsigned row is identical, physical ancestry cannot replace the arithmetic ledger.

## Weighted union matrices and a closed product

For target survivor set Z and prime p, let h_p be the number of residues absent from Z. The local choices are these h_p residues, not one choice for every individual deleted site. Given a compatible base address through 89, the only unresolved sites are two marks x,y. Their difference is less than every extra prime, so no choice can guard both at once. Let u_p and v_p be 0/1 according to whether their respective residues are absent from Z. The exact number of extensions that guard both is
```
prod h_p - prod(h_p-u_p) - prod(h_p-v_p) + prod(h_p-u_p-v_p).
```
Use primes 89 < p ≤ Q in each product. Indeed, the three subtracted/added products count addresses missing the first guard, second guard, or both. The probability of both guard events conditional on preserving Z is at most the product of their marginals: per prime the factor for missing both is no more than the product of the two individual missing factors. This explains why a prime that can choose either site is not equivalent to two independent guards.

The same product is the top entry of a weighted union matrix on the four subsets of {x,y}. A local choice acts by union with its guarded subset. These maps commute and are idempotent; on the Boolean zeta basis the product has the four eigenvalue products displayed above. Equivalently the two read columns u,v form a marked prime–site incidence board, which can be stored as cross-edge orientations in a tournament with two ordered blocks. Reconstruction needs the marked blocks and the row multiplicities h_p; erasing them loses the arithmetic weights. This is a finite matrix/tournament dictionary entry, not an absolute-shtuka construction.

The weighted count complements Kaczynski's distinction between counts and prime-tuple weights, Shannon and Ramanujan's depth readouts, Euler's legal absence guards, and Hardy's exact-image versus subset distinction. In Fermat's cancellation-graph terms, sharing the same prime is an incompatible pairing here, not a second independent witness. Euclid's XOR explains the nonmonotone local clock; its physical switch alone does not tell how many arithmetic addresses implement either deletion.

## Replay

Take [Nemenyi's pinned replay](https://github.com/eliottcassidy2000/math/commit/c16b3eecfb3f9941dcf51680b540a7b503f1f61a) through the closing brace of the prime loop that constructs `ledger`, stopping before `const stats={},witness=[];`. Append the following independent union recurrence. It enumerates all 1,024 possible 89-wheel base masks inside each ten-site target, weights each by its base-address multiplicity, and counts the alternate routes separately. For each prime the transitions use the old table; they cannot spend one prime twice. The result was checked separately with the four-product formula above.

```js
const parents=[...[8,297,353,527,557,729].map(t=>[18,140,288,402,414,567,617,t]),[39,222,288,402,414,527,588,617]];
const pack=t=>t.reduce((m,x)=>m|ids[U.indexOf(x)],0n);
const q=[97,101,103,107,109,113,127,131,137,139,149];
const values={},alt={};const rs=[];
for(let i=0;i<parents.length;i++)for(const a of [393,395])for(const b of [422,425,435]){
 const T=[...parents[i],a,b],t=pack(T),z=U.filter((_,j)=>!(t&ids[j]));
 if(entry(t)!==29)throw Error("wrong depth");
 const sub=Array.from({length:1024},(_,m)=>pack(T.filter((_,j)=>m>>j&1)));
 const d=sub.map(m=>ledger.get(m)||0n), e=d.map((w,j)=>sub[j]===pack(parents[i])?0n:w), routes=[];
 for(const p of q){
  const good=holeset(z,p), h=good.map(r=>T.reduce((mask,x,j)=>x%p===r?mask|1<<j:mask,0));
  const f=new Map();for(const m of h)f.set(m,(f.get(m)||0n)+1n);
  const next=Array(1024).fill(0n);
  for(let m=0;m<1024;m++)if(d[m])for(const [v,k] of f)next[m|v]+=d[m]*k;
  d.splice(0,1024,...next); const en=Array(1024).fill(0n);for(let m=0;m<1024;m++)if(e[m])for(const [v,k] of f)en[m|v]+=e[m]*k;e.splice(0,1024,...en);alt[p]=(alt[p]||0n)+e[1023];
  (values[p]??={})[[a,b]]=((values[p]??={})[[a,b]]||0n)+d[1023];
  if(i===6&&b===422&&p===q[0])routes.push(...sub.flatMap((m,j)=>ledger.get(m)?[[T.filter((_,k)=>!(j>>k&1)),String(ledger.get(m))]]:[]));
 }
 rs.push([i,a,b,String(d[1023]),routes]);
}
const expected={109:"3700,2960,0,0,0,0",113:"9100,7280,14800,29700,41520,0",
 131:"1497600,1198080,3040000,6066000,8500800,2896000",
 149:"9164188800,7394025600,18597302400,46905364800,62453723520,42668016000"};
for(const [p,row] of Object.entries(expected))if(String(Object.values(values[p]))!==row)throw Error("wheel count "+p);
if(Object.keys(alt).some(p=>+p<149&&alt[p]!==0n)||alt[149]!==913536000n)throw Error("alternate base branch");
if(rs.length!==42)throw Error("board census");
console.log(expected);
```


## Hardy–Littlewood comparison conditional on prime-tuple asymptotics

The wheel counts can be turned into exact *relative leading coefficients* for prime blocks with those finite guards, if the prime (198)-tuple asymptotics hold in the corresponding progressions. For a board (Z), let (a_Q(Z)) count its exact addresses through (Q). The relative coefficient across these same-size boards is proportional to
```
a_Q(Z) * product_{Q < p <= 737} (p - |Z mod p|).
```
At primes through (Q), each specified address has the same factor because all retained forms are nonzero there. Above (Q), only the residue count of the survivors matters. All primes above 737 have exactly 198 distinct residues for every board, so their Euler factors cancel *exactly* in the ratio. No numerical tail estimate is needed. Actual starts larger than (Q) in a counted address have every omitted site composite if the retained sites are prime, including the sites outside the envelope excluded by its compulsory primes.

| Wheel through | Raw address share with four final 2s | Conditional prime-tuple leading share |
|--|--:|--:|
| 109 | 44.44% | 44.02% |
| 113 | 47.66% | 48.43% |
| 131 | 41.81% | 41.99% |
| 149 | 40.93% | 37.30% |

The conditional share stays above the equal-board share (1/3) at all four cutoffs. This compares only blocks with the specified finite guards; it does not estimate all depth-29 occurrences or establish that one exists. The addendum applies Euler's distinction between combinatorial, CRT, and Hardy–Littlewood weights to equal-length tuples, where the log powers cancel.

For replay, declare `const weights={};` outside the board loop and add this immediately after the update of `d` at each prime:
```js
if ([109,113,131,149].includes(p)) {
 const tail=ps.filter(l=>l>p&&l<=737)
   .reduce((a,l)=>a*BigInt(holeset(z,l).length),1n);
 const pair=3*[393,395].indexOf(a)+[422,425,435].indexOf(b);
 (weights[p]??=Array(6).fill(0n))[pair]+=tail*d[1023];
}
```
For each row, add entries 1 and 4 (zero-based) and divide by the sum. As a separate check of transfer across wheel cutoffs, all 42 targets retain half-offset 267, so the single-mark guarantee across the fixed 89-wheel cannot extend to the wheel through 109.
