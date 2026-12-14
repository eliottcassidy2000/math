# A Pascal-rank test for wedge failures caused only by mergers

Fix a top cap M≥2 and color just cells of height M. In the [top-color run classification](https://github.com/eliottcassidy2000/math/blob/e9ebbe64cc6e27f7b91f08e998b179d37936bcac/research/gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md), no such cell has an intermediate ancestor. Within a top run on {0,M}, divide by M: the rows are the binary absolute-difference automaton, and a varying run must be merged into one enclosing dependency cone for a disjoint cover. The [wedge cut ledger](https://github.com/eliottcassidy2000/math/blob/6d3fb6029f7bc4a9da9c20adee4153f62b0d3aa9/research/ramanujan_gilbreath_wedge_cover_exact_overlap_ledger_20261214.md) prices the resulting overlap when the merger is forbidden. Here we instead count the cases where **all individual colored cones are allowed but the merger is not**.

## Exact rank of the forbidden tests

Take a run starting at position a>0, of length ℓ, and a strict wedge x>c·t, c>0. Put T=ceil(a/c). A merged cone fails exactly when ℓ≥T+1. A cell at offset s and depth t fails the wedge only when t≥ceil((a+s)/c)≥T. Read its binary value as the dot product of the length-ℓ top word with the coefficient vector of z^s(1+z)^t over F₂. Every such vector is a multiple of (1+z)^T and has degree at most ℓ−1.

Conversely at s=0 the depths T,T+1,…,ℓ−1 are all forbidden. Their polynomials (1+z)^T,…,(1+z)^(ℓ−1) are triangular by degree and form a basis of the entire space of these multiples. Thus the rank is **ℓ−T**, regardless of the detailed shape of the staircase to the right. All forbidden cells are dark exactly when the first row at depth T is identically zero (through the run): its tests z^j(1+z)^T, 0≤j<ℓ−T, are another basis. The [curried Pascal horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) is used as a linear-state read here; the extra geometric information is that the left anchor already spans the whole forbidden zone.

There are exactly 2^T binary words with no forbidden colored cell. Since T≥1 both constant words are among them. Therefore **2^T−2** varying words are glue-only obstructions, out of 2^ℓ possible words of that length. In particular the 0,2,0 run in the shared example has one forbidden full apex but that apex is dark; the failure is the necessary merger, not a violation at an orange cell. For biased independent extreme bits with probability θ of M, the probability of a dark forbidden zone is the normalized Walsh sum over the row space:
```
2^(−(ℓ−T)) Σ_{deg g<ℓ−T} (1−2θ)^wt((1+z)^T g).
```
If ℓ−T≤2^v₂(T), the shifted basis supports are pairwise disjoint (all original support offsets are multiples of 2^v₂(T)). The probability is then exactly
```
[(1+(1−2θ)^(2^popcount(T)))/2]^(ℓ−T).
```
This gives one meaningful refinement of the top color: depth valuation controls which forbidden tests can share an input, independently of how many colored cells are visible.

## The infinite independent tape: a nonzero limiting fraction

Let 0<ρ<1 be the probability of an extreme site, with the two extremes equally likely conditional on being extreme, and take sites independent. Intermediate values may be distributed arbitrarily. For a given a≥1 define L=ceil(a/c)+1. A run of specified length ℓ starting there has probability (1−ρ)²ρ^ℓ (both flanks intermediate). A merged-cone failure is a varying run with ℓ≥L; a glue-only failure additionally obeys the rank test. Their exact per-site probabilities are
```
P_bad(a)  = (1−ρ) ρ^L − 4(1−ρ)² (ρ/2)^L/(2−ρ),
P_glue(a) = (1−ρ)² [ρ^L − 4(ρ/2)^L]/(2−ρ).
```
These are geometric sums of 1−2^(1−ℓ) and (2^(L−1)−2)/2^ℓ respectively, over ℓ≥L. Let N tend to infinity. Even for the event that *some* run fails starting at a≥N, rather than the expected number, the probability ratio glue-only to any failure tends to **(1−ρ)/(2−ρ)**. Indeed for a<b simultaneous failures require a's run to finish no later than b−1, and b's first L_b symbols are then independent of the information fixing that earlier run. Joint probabilities are at most P_bad(a)·ρ^L_b. The sum of pairwise overlaps is O((Σ_{a≥N}ρ^L_a)²), negligible relative to either first moment. The two correction sums with (ρ/2)^L_a are also negligible.

The geometric result applies to the entire infinite independent tape, not just a pictured prefix. It does not assume that prime gaps are independent, bounded, or at a certified top-color frontier. No Gilbreath conjecture claim follows.

## Exhaustion check

The code checks the count against direct binary differences for 182 (slope,left position,length) configurations through length ten.
```javascript
function audit(){
let checks=0;
for(const [u,v] of [[1,1],[3,1],[2,3],[1,2]])for(let a=1;a<=12;a++)for(let len=2;len<=10;len++){
 const t=Math.ceil(a*v/u);if(t>=len)continue;
 let count=0, varying=0;
 for(let word=0;word<2**len;word++){
  let Y=Array.from({length:len},(_,i)=>word>>i&1),bad=false;
  for(let h=0;Y.length;h++){
   bad ||= Y.some((x,j)=>x&&(a+j)*v<=u*h);
   Y=Y.slice(0,-1).map((x,j)=>x^Y[j+1]);
  }
  if(!bad){count++;if(word&&word!==2**len-1)varying++;}
 }
 if(count!==2**t||varying!==2**t-2)throw [u,v,a,len,count,varying,t];
 checks++;
}
if(checks!==182)throw Error("coverage");
return checks;
}
audit();
```
