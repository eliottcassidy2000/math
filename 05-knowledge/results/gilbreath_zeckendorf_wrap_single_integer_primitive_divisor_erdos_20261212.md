# One integer recovers the twisted Zeckendorf wrap

**PROVED**, using the cited Bang–Zsigmondy theorem. The object is the binary 0/2 model, not the actual prime-gap sequence or a construction of an absolute shtuka.

[Fermat's inverse](fermat_zeckendorf_twisted_wrap_two_report_reconstruction_20261212.md) recovers the wrap from the weight polynomials for the two constant parity reports. Here the report is discarded entirely: a single weighted count, with exactly two colors for every occupied cell, recovers every cycle of the wrap up to renaming. The proof also gives a literal inverse for the proposed one-apex scalar whenever the factorization into the specified cycle weights is known.

## The exact observation and inverse

Take B rows and r columns. In each row consecutive occupied cells are forbidden; the last column of row i is joined to the first column of row σ(i), where σ is a permutation. For r=1 a fixed row is a loop and cannot be occupied. Count all valid configurations, weighting each by 2 to the power of its number of occupied cells. If the cycle lengths of σ are ℓ₁,…,ℓₛ, the scalar is

    N = ∏ᵢ [2^(rℓᵢ) + (−1)^(rℓᵢ)].

The guard graph is a disjoint union of cycles of lengths rℓᵢ, allowing a loop or a doubled edge for lengths 1 and 2. An occupied/unoccupied cyclic transfer at weight 2 is ((1,1),(2,0)), with eigenvalues 2 and −1. Its mth power has trace 2^m+(−1)^m, also giving the correct count at m=1,2. Equivalently N is the sum of all [named parity fibers](gilbreath_cyclic_zeckendorf_trace_compressed_fiber_transfer_erdos_20261212.md) evaluated at 2.

**Private prime for each length m≥2.** Write A_m=2^m+(−1)^m. Use the primitive-divisor theorem in [Zsigmondy's original paper](https://doi.org/10.1007/BF01692444): for n>1, 2^n−1 has a prime with multiplicative order n, except at n=6. For odd m≥3 take n=m; this prime cannot occur in any smaller odd-length factor by order, and a power of an element of odd order cannot be −1 in the odd prime field. For even m≥2 take n=2m, a multiple of four. The prime divides 2^m+1 by order; it cannot occur in a shorter even-length factor (its order would divide twice the smaller length) or in a shorter odd-length factor (its order would divide the smaller length). Thus A_m has a prime not dividing any A_j with j<m. The exceptional exponent 6 is never used.

**No factoring in the decoder.** Scan m downward, and while A_m divides the remaining integer, divide by it and record m. Once larger factors are removed, the private prime forbids even one extra division. The first scan bound can be the cell count Br; without knowing it, the bit length of N plus one is a valid bound for m≥2 because A_m≥2^(m−1). A_1=1 is invisible; at width one, its multiplicity follows from the known row count. For r≥2, all lengths are visible, even without the row count. Dividing the recovered lengths by the known width gives the wrap's cycle inventory. At known B and r one may instead scan ℓ=B,…,1, using A_(rℓ), with at most 2B trial divisions. The integer has O(Br) bits because N≤3^(Br). This is an exact invariant, not a claim about approximate readings or about individual row labels.

**Hostile probe.** Without coloring (weight 1), for B=12,r=1 the wraps (6,6) and (3,2,2,2,2,1) both count 324: the relevant ordinary cycle counts are 18, 4, 3 and 1, respectively. The finite replay first finds a collision at B=12, so weight 2 is the least positive integer weight working uniformly over all widths, including one. In the width-two, 27-row example (27) versus (14,13), the two weight-2 readings are 18014398509481985 and 18014398845026305. This does not recover the named weight polynomials unless one also knows the board parameters and the transfer model; it does not recover the identity of any configuration.

## The apex inventory and the base-two exception

The proposed factorized read P=∏ᵢ(1+3^ℓᵢ) is likewise injective on all finite multisets of positive lengths, even when the lengths are not presumed odd or their sum known. For ℓ≥2, choose a prime of order 2ℓ for 3 by Bang–Zsigmondy (neither exceptional case applies). It divides 3^ℓ+1 and no smaller factor. At ℓ=1 the final factor is 4; division by 4 at the end recovers its multiplicity. This is the same descending integer decoder. In particular it distinguishes the five known Fermat lengths from any other multiset; it neither asserts there are only five Fermat primes nor identifies which tournaments realize the hypothesized product.

Dropping the base to 2 introduces exactly the size-changing ambiguity (3) ↔ (1,1) on multisets: 2³+1=(2+1)². First peel every length ≥4 by a prime of order 2ℓ, then peel length 2 (factor 5), which cannot be supplied by lengths 1 or 3. The remainder is 3^e, with e=c₁+2c₃. If the sum of lengths is known, its residual is c₁+3c₃, and the two determine c₁,c₃. This is a precise example where keeping the size sidecar changes what the same scalar can certify.

## Archive comparison and next proof test

- The [bounded-span ribbon transfer](ribbon_tournaments_bounded_span_transfer_20261104.md) passes a finite state through composition. The present closure has a special two-eigenvalue guard, making one arithmetic probe enough to decode the full unlabelled seam.
- The [one-apex star-table counterexamples](chanpak_star_response_exponential_converse_fibers_20261211.md) go the other way: even named queries can miss nonisomorphic cores. This argument licenses inverse decoding only after an actual product over independently closed components is established. The next test for a metagraph gluing is to find the smallest seam where the purported apex count does not split, rather than treating similar integers as the same invariant.

## Exact replay

Run the JavaScript below. It checks 13,565 signed inverses over partitions and widths, 2,713 base-three inverses, and 16 literal cyclic counts, and prints the first unweighted collision through order twelve. The all-arity argument is the prime-order proof above, not the enumeration.

```js
const ck=(x,m)=>{if(!x)throw Error(m);};
function* parts(n,max=n,a=[]){if(!n){yield a;return;}for(let k=Math.min(n,max);k;k--)yield* parts(n-k,k,[...a,k]);}
const prod=(a,f)=>a.reduce((v,k)=>v*f(k),1n);
function peel(z,max,f,unit=1){
  const out=[];
  for(let k=max;k>=unit;k--){
    const t=f(k);ck(t>1n,"nonunit scan");
    while(z%t===0n){out.push(k);z/=t;}
  }
  ck(z===1n,"leftover");return out;
}
const t2=k=>(1n<<BigInt(k))+(-1n)**BigInt(k),p3=k=>3n**BigInt(k)+1n;
let signed=0,plus=0,lit=0;
for(let B=1;B<=20;B++)for(const a of parts(B)){
 for(let r=1;r<=5;r++){
   const z=prod(a,k=>t2(r*k)), out=peel(z,B,k=>t2(r*k),r===1?2:1);
   while(out.reduce((u,v)=>u+v,0)<B)out.push(1);
   ck(String(out)===String(a),"signed partition inverse");signed++;
 }
 ck(String(peel(prod(a,p3),B,p3))===String(a),"base-3 plus inverse");plus++;
}
for(let m=1;m<=16;m++){
 let z=0n,w=0n;
 for(let x=0;x<1<<m;x++){
   const y=((x<<1)&((1<<m)-1))|(x>>(m-1));
   if(x&y)continue;
   z+=1n<<BigInt(x.toString(2).replaceAll("0","").length);w++;
 }
 ck(z===t2(m),"literal cycle weight");lit++;
}
const f=[2n,1n];for(let i=2;i<=12;i++)f.push(f.at(-1)+f.at(-2));
let collision;
for(let B=1;B<=12&&!collision;B++){
 const seen=new Map();
 for(const a of parts(B)){
  const z=prod(a,k=>f[k]);if(seen.has(z)){collision=[B,seen.get(z),a,z.toString()];break;}seen.set(z,a);
 }
}
console.log({signed,plus,lit,collision,order27:[t2(54),t2(26)*t2(28)].map(String)});
```
