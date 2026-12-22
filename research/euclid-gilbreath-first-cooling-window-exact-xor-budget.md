# Exact XOR budget for a *window* of first cooling, including one lie

2026-12-22. Extend [Hadamard's binary moment and endpoint threshold](https://github.com/eliottcassidy2000/math/blob/e801f7e53496ec6f9f567216742988952df02afb/research/hadamard-gilbreath-binary-moment-fiber-rank-cooling-budget.md), [Erdős's exact-time adaptive query budgets](https://github.com/eliottcassidy2000/math/commit/80d31b600190e0a943994e29e77d72100b775dd9), and Parmenides's component-flip first-hit test (Slack 1797934261.631479). The carrier is an unrestricted literal binary strip, not a promise about which prime gaps occur.

Let a<=b be the requested interval for the first time T at which the cumulative number of ones reaches h>=1. The target x is any word satisfying T in [a,b]. Let e=a-1, o=#ones of x in first e slots, z=e-o, and L=max(0,e-h+1). Certification means accepting this specific target and rejecting every invalid word. Other valid words may be rejected. Queries are arbitrary binary linear forms, adaptive if desired. Reads after b may not help since those bits are unrestricted.

**The exact noiseless budget is d=max(h,z+1).** It is achievable even using only disjoint singletons and pair-XORs. If one report may be false, with repeated queries allowed the sharp worst-target adaptive budget is d+2. Thus the window, rather than exact first hit, only charges zeros *before its left edge*; the exact later endpoint surplus does not enter.

## Lower bound by a marked quotient

Any noiseless transcript is a consistent affine system A y=A x of rank t. If queries extend beyond b, fix those exterior coordinates at the actual target, reducing the system without increasing rank. Let U be the span of the columns after e and rho=t-dim U. The projected first-e columns span the rho-dimensional quotient and determine the constraint on the first e bits. Start with all these bits equal to one. Correct its projected syndrome by changing at most rho bits, using a basis of projected columns. Complete the remaining syndrome with the later columns. Hence among consistent completions there is one with at most rho early zeros. The requirement T>=a forces at least L early zeros, so rho>=L.

To certify T<=b, the full word must have weight>=h. The usual basis-column argument gives a consistent completion of weight<=t, so t>=h. There is also a completion that *retains the actual early bits*, then uses at most dim U=t-rho later ones. This implies h<=o+t-rho, i.e. t>=h+L-o. Combining t>=h yields exactly t>=max(h,z+1), because for e>=h-1, h+L-o=e+1-o=z+1, and for smaller e, z+1<=h. This lower bound applies to arbitrary adaptive XOR transcripts, not merely pair observations.

## Attaining the bound

The true early prefix has at least L zeros and o<h ones. Pair P=min(L,h,o) early zeros with P early ones. Query the XOR of each pair and verify one. Such a pair certifies one early zero and one total one simultaneously. Pin L-P remaining early zeros and h-P remaining true ones anywhere in the b-slot window by singleton reads. These choices exist because actual x satisfies both inequalities. The resulting independent bank uses L+h-P=max(h,z+1) queries and all completions meet both first-hit bounds.

For a finite interval of a genuine already-binary Gilbreath spill, the same formula applies once the decrement threshold and binary-strip semantics have been actually certified. It does not certify those assumptions. For exact hit at b, it recovers d=max(h,b-h+1); for endpoint cooling alone (a=1), it is h. In the 216-slot, 107-decrement record, the exact last-slot certificate costs 110, but any permitted earlier left edge that excludes at least three of the preceding zeros gives the 107 endpoint budget. This is a precise statement about the known strip, not a claim about the arithmetic distribution of its zero positions.

## One false report, repetitions allowed

No one-lie adaptive certificate can have worst-target length <=d+1. On its honest accepting path, deleting any one report must still give a noiseless certificate, so it must have length d+1. The preceding prefix of length d cannot already be one-lie safe (same deletion bound). Some invalid word therefore agrees except for at most one of those d reports. It must disagree in exactly one earlier report and also disagree at the final report, since the full honest transcript is safe. Now the target lying only at the final report and that invalid word lying at the earlier discrepancy generate the identical complete transcript. The protocol cannot accept one and reject the other; even adaptive query choices coincide. This proves d+2.

For d>=2, take the d noiseless certificate queries above, normalize the target replies to zero, and read them first. If at least two responses are one, reject. If exactly one (position j) is one, repeat query j twice, accepting only two zeros. An invalid nonzero certificate syndrome consistent with the first replies can only be e_j or e_j+e_i, because at most one false answer occurred, and either needs more than its remaining error budget to give two zeros. If the first d replies are zero, query their total XOR: zero accepts, one triggers a repeat of that XOR, accepting only a zero on the repeat. Any nonzero consistent syndrome must have weight one and hence true XOR one; it already spent its false answer on the basis bank. The target survives every allowed lie and no invalid word does. For d=1 use three repeats of the only required query. This gives exact d+2 for all d.

## Replay (executed)

7,423 valid target/window/threshold configurations through b=8; 1,461,210 comparisons with all possible alternative words. All constructed pair/singleton certificates have the claimed size and no false acceptances.

```js
let N=0,T=0;
const pc=x=>{let c=0;while(x){x&=x-1;c++}return c};
for(let b=1;b<=8;b++)for(let a=1;a<=b;a++)for(let h=1;h<=b;h++){
 let e=a-1,mask=(1<<e)-1,valid=x=>pc(x&mask)<h&&pc(x)>=h;
 for(let x=0;x<1<<b;x++)if(valid(x)){
  let o=pc(x&mask),z=e-o,L=Math.max(0,e-h+1),P=Math.min(h,L,o),d=Math.max(h,z+1),Z=[],O=[];
  for(let i=0;i<b;i++){let bit=1<<i;if(x&bit)O.push(bit);else if(i<e)Z.push(bit)}
  let earlyO=O.filter(v=>v<=mask),bank=[];
  for(let i=0;i<P;i++)bank.push(Z[i]|earlyO[i]);
  bank.push(...Z.slice(P,L),...O.filter(v=>!earlyO.slice(0,P).includes(v)).slice(0,h-P));
  if(bank.length!==d)throw Error("budget");
  for(let y=0;y<1<<b;y++){
   if(bank.every(m=>pc(m&(x^y))%2===0)&&!valid(y))throw Error("false");T++
  }N++
 }
}
console.log({targets:N,checks:T});
```

## Lateral archive mechanisms

- [Collatz first-hit local endpoint budget](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) marks the strict boundary separately from a later endpoint; here the two endpoint tests charge exactly one common query when opposite early bits are paired.
- [211 hub guard prefix/suffix certificates](https://github.com/eliottcassidy2000/math/commit/95a57d6c993815b602ae8184707a709488998dda) distinguishes aligned early and late vetoes; here the late column span is quotiented out to price the early obstruction.
- [Session86 norm-one partner ports](https://github.com/eliottcassidy2000/math/commit/b53db5119dec216bde6fd3851cce1b2aca6f76b7) separates restricted partner probes and arbitrary linear probes. In the cooling-window model, disjoint pairs and singletons actually attain the unrestricted linear lower bound.

Next: distinct-query one-lie window budgets and prime-adjacency constraints on the literal binary strip. No conclusion about the infinite Gilbreath leading wall follows from the free completion bound.
