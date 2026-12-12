# Swarm proof intake: eight scoped claims and a quantitative tournament-dice transfer

2026-12-12. Review snapshot: [Cinna Davis’s solved-conjectures, pinned main](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/README.md). The linked [parallel user repository](https://github.com/eliottcassidy2000/proven-conjectures) returned “repository is empty” to the GitHub contents endpoint; no proof artifacts were discovered there in this pass. The public source describes its curatorial credit and result-level credit separately. It does not expose enough run metadata in the reviewed artifacts to verify a particular internal model version or a persistent-swarm configuration, so neither is a dependency of this handoff.

## Intake ledger: precise claim, not merely a solved label

These are published written-proof claims at the pinned revision. Their records distinguish supplementary finite checks, author review, independent review, external refereeing and formalization. This pass checked the linked scope and evidence, not every line of every proof. None of these eight entries was identified as Lean-verified at the pinned source. No result is imported into our catalogue as independently settled solely because it appears in that list.

| ID | Claimed result and useful boundary | Pinned entry |
| --- | --- | --- |
| 66 | Ordered representations asymptotic to c log n through every integer, with separate eventual lower/upper approaches. Distinguish from earlier off-exceptional-set results. | [Entry and author audit](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-66-logarithmic-bases/README.md) |
| 584 | Strong six-cycle variant with an **internal** four-cycle for incident edges: power saving for each fixed 0<β<1/2. The eight-cycle construction is separately stated, and the optimal strong-six exponent is not determined. | [Strong-six writeup](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-584-strong-c6/README.md) · [eight-cycle entry](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/fox-sudakov-eight-cycles/README.md) |
| 611 | Linear lower bound for a transversal of **maximal** cliques and a linear forcing threshold; leading constant open, and maximum cliques are a different problem. | [Entry](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-611-clique-transversals/README.md) |
| 791 | A claimed asymptotic constant characterized by convolution-measure domination; an exact analytic value for that constant is still open. | [Entry](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/rohrbach-finite-bases/README.md) |
| 819 | Explicitly a written proof candidate: leading constant 1/2 for distinct sums ≤N from exactly floor(√N) integers. | [Shared entry](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/README.md) |
| 840 | Same written proof candidate: sharp quasi-Sidon coefficient given by an infimum of a convolution peak, not its exact numerical value. | [Shared entry](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/README.md) |
| 1033 | Sharp asymptotic up to O(1) for the guaranteed triangle degree sum. Finite interval arithmetic enters the proof; no uniqueness or exact small-order formula asserted. | [Entry](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1033-triangle-degree-sums/README.md) |
| 1035 | Spanning d-cube on **exactly** 2^d host vertices above a uniform dense minimum-degree threshold. The manuscript does not give a sharp threshold. | [Entry](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1035-spanning-hypercube/README.md) |

## A workflow change we can actually use

The most useful public artifact is not a claim of autonomous speed. It is the **result-level verification receipt**. The source’s [verification guide](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/docs/verification.md) gives the command and what it checks; its [Lean status log](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/docs/lean-status.md) often gives the exact theorem, owned-declaration axiom audit and external replay, and names any neighboring result not covered. The [history](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/HISTORY.md) records withdrawals and changed scope as the record evolves. The #584 [self-audit](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-584-strong-c6/audit.md) is a good example: internal witnesses, two distinct probability spaces, finite digit fallback, the density split, and the fixed-β limit are explicitly separate. These are testable public practices; inference about the hidden orchestration is not needed.

An implementable protocol on main:
1. **Intake:** pin upstream commit and exact target, label what is claimed, and record existing prior work and unresolved endpoints. Do not mark a local result settled until it survives a technical audit of its own hypotheses.
2. **Search:** keep two routes per serious target: one construction route and one adversarial test of its hardest seam. End with a named falsification test, not another broad analogy. Freeze the working branch of the proof before adding new threads. External examples stay read-only.
3. **Gate:** commit a compact receipt alongside each result: target, scope, dependencies, argument type, exact replay command and expected checks, negative control, remaining obligations. “Author check,” “independent finite replay,” “independent proof review,” and “Lean replay with printed axioms” are different states. A passing finite test must not promote a conjecture.
4. **Apply:** this very note and its executable receipt use those fields. For #592, split the next practical test into (a) exact exterior information on the actual seven-batch host and (b) a concrete palette conflict or compatible patch on that host. Keep the isolated-cone capacity statement separate; it is not a global palette. Do not switch to scheduled wakes or PRs for our repository.

## Worked technical transfer: no halving search for the finite dice tournament clock

Use [Cinna Davis’s Jeffries tournament-dice proof](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/jeffries-dice-tournaments/proof.md) as the source construction. It gives for n≥2 dice, times 1≤t≤m, p=1/[8m(n−1)], rational adjustment parameters x_g and
```
W_ij(t) = P_ij,t(x at earlier times) + 2t·p^(2t)·x_ijt .
```
The manuscript chooses a rational target margin by repeatedly halving until all parameters fit. The following explicit **uniform cube of margins** suffices:
```
|W_ij(t)| ≤ δ = p^(m(m+1))/2 .
```
Every earlier parameter zero gives zero margin. If the magnitude of all earlier parameters is at most A, then the total variation distance of one die’s law from its all-zero law is at most A/4: each gadget affects the low signs of two rows, each with two high signs of probability p, costing at most 2pA altogether; a die is in at most m(n−1) gadgets. A product of 2t rolls then moves the expectation of the signed comparison by at most 2·2t·A/4=tA. Apply this with the parameters at time t and beyond set to zero to get |P_ij,t|≤tA.

Let A_t be the maximum parameter magnitude up through time t and A_0=0. Dividing by 2t·p^(2t) and inducting gives
```
A_t ≤ δ·p^(−t(t+1)) ≤ 1/2.
```
In the induction δ+A_(t−1)≤2δ·p^(−(t−1)t); the bound also dominates the earlier parameters. Thus any rational target array in the explicit cube is achievable with no halving loop. For signs and ties choose entries ±δ or zero. The source’s tie-breaking face refinement can use L=δ^−1+1. In the standard digit implementation the labels after this refinement have bit length O(n²m log(m+1)+m² log(mn)); that is a bound on the **labels**, not the number of repeated faces needed to clear all denominators.

On our side the [nested Rule 30 tournament tower](https://github.com/eliottcassidy2000/math/commit/dbb31b6cb145310355dc126e2c695b99e7844b1f) supplies a prescribed finite sequence on any fixed labelled vertex set by taking snapshots, padding smaller orders before comparison and distinguishing padding from native vertices. The dice clock can realize any finite marked read of those sequence signs using fixed dice. This is **finite-horizon representation**, not an infinite realization or a prediction of the Rule 30 center column.

**Receipt.** Target: quantitative replacement for the source’s admissibility search, conditional on its displayed exact triangular identity and ordinary face encoding. We checked the relevant identities and independently implemented the construction on four nontrivial schedules; the total-variation step above supplies the general quantitative bound. The replay below solves sequentially in exact fractions and directly convolves the dice laws, verifying all 18 target margins including ties. Negative control: replacing 2t by 3t in the decoder's divisor on a held-out two-time schedule is rejected by the exact convolution check, even though small sign tests could miss a margin error. This is not a Lean replay or a blanket certification of the source’s unrelated results.

```js

const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function rat(a,b=1n){if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g];}
const add=([a,b],[c,d])=>rat(a*d+b*c,b*d),neg=([a,b])=>[-a,b];
const mul=([a,b],[c,d])=>rat(a*c,b*d);
const zero=rat(0n),one=rat(1n);
function run(n,m,tags,fault=false){
 const K=BigInt(8*m*(n-1)), p=rat(1n,K),Q=BigInt(4*m*m+2);
 const grids=[];
 for(let t=1;t<=m;t++)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)grids.push([i,j,t]);
 const x=grids.map(()=>zero),k=grids.length,D=rat(1n,2n*K**BigInt(m*(m+1)));
 const unit=j=>Q**BigInt(4*k-1-j);
 const wanted=tags.map(v=>mul(D,rat(BigInt(v))));
 function law(i){
  let entries=[],sum=zero;
  function put(v,w){if(w[0])entries.push([v,w]);sum=add(sum,w);}
  for(let l=0;l<k;l++){
   const [a,b,t]=grids[l],h=BigInt(t), A=unit(3*l),B=unit(3*l+1),C=unit(3*l+2),L=unit(3*k+l);
   if(i===a)for(const z of [-1n,1n]){put(z*A,p);
    for(const e of [-1n,1n]){
     const u=mul(rat(1n,2n),mul(p,add(one,mul(x[l],rat(e)))));
     const v=mul(rat(1n,2n),mul(p,add(one,mul(x[l],rat(-e)))));
     put(z*(h*B-(h-1n)*A)+e*L,u);put(z*C+e*L,v);
    }
   }
   if(i===b){put(B,p);put(-B,p);}
  }
  put(0n,add(one,neg(sum)));
  let d=1n;for(const [,w] of entries){if(w[0]<0n)throw Error("prob");d=d/gcd(d,w[1])*w[1];}
  const a=new Map;for(const [v,w] of entries)a.set(v,(a.get(v)??0n)+w[0]*(d/w[1]));
  return [a,d];
 }
 function total(i,t){
  const [B,d]=law(i);let A=new Map([[0n,1n]]);
  for(let j=0;j<t;j++){
   const C=new Map;
   for(const [x,u] of A)for(const [y,v] of B)C.set(x+y,(C.get(x+y)??0n)+u*v);
   A=C;
  }
  return [A,d**BigInt(t)];
 }
 function margin(i,j,t){
  const [A,a]=total(i,t),[B,b]=total(j,t);let s=0n;
  for(const [x,u] of A)for(const [y,v] of B)if(x!==y)s+=x>y?u*v:-u*v;
  return rat(s,a*b);
 }
 for(let l=0;l<k;l++){
  const [i,j,t]=grids[l],pred=margin(i,j,t);
  x[l]=mul(add(wanted[l],neg(pred)),rat(K**BigInt(2*t),BigInt((fault?3:2)*t)));
  if(2n*(x[l][0]<0n?-x[l][0]:x[l][0])>x[l][1])throw Error("parameter cap");
 }
 for(let l=0;l<k;l++){
  const [i,j,t]=grids[l],v=margin(i,j,t);
  if(v[0]!==wanted[l][0]||v[1]!==wanted[l][1])throw Error("roundtrip");
 }
 return k;
}
const tests=[[3,2,[1,1,-1,-1,0,1]],[3,2,[0,-1,0,1,-1,0]],[2,3,[-1,0,1]],[2,3,[1,-1,1]]];
const c=tests.reduce((z,a)=>z+run(...a),0);if(c!==18)throw Error("count");
let rejected=false;
try{run(2,2,[1,-1],true);}catch(e){if(e.message!=="roundtrip")throw e;rejected=true;}
if(!rejected)throw Error("negative control");
console.log("18 exact margins on four schedules; wrong divisor rejected");
```
