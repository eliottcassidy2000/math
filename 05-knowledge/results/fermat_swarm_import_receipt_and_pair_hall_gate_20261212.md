# Import receipt: eight posted Erdős arguments, and an audited matching gate

## What landed, and what was checked

The following is a **source/claim audit**, not an independent review of eight complete proofs. The repositories distinguish written proofs, computer-assisted checks, author self-audits, independent review, and Lean. A merge or completed manuscript is not a Lean receipt or a community verdict. The [Dec 11–12 publication record](https://github.com/1337isnot1337/solved-conjectures/blob/6b3dc0d462c756f7f0accad42c961a0def3942c8/docs/history-2026-12-11-12.md) and [Dec 12 updated record](https://github.com/1337isnot1337/solved-conjectures/blob/63b7d82f2a7ade5c7390ee42e4347ecaac4d7a0d/docs/history-2026-12-12.md) are pinned. See the credited authors at the individual source, not the broad label “swarm.”

| Problem | Posted claim | Limit to preserve |
| --- | --- | --- |
| [66](https://github.com/1337isnot1337/solved-conjectures/blob/17211bafe5fa12ce38e4fd2bef60c237fd19401b/results/erdos-66-logarithmic-bases/audit.md) | One set with ordered r(n) asymptotic to c log n through all integers, for each c>0. | Ordered pairs and full tail, not just density one or a finite check. The audit distinguishes related earlier results. |
| [584 ordinary](https://github.com/1337isnot1337/solved-conjectures/blob/6b3dc0d462c756f7f0accad42c961a0def3942c8/results/fox-sudakov-eight-cycles/README.md), [584 strong](https://github.com/1337isnot1337/solved-conjectures/pull/1389) | Ordinary internal eight-cycle threshold β=1/3 for the quadratic guarantee; a separate strong condition with internal four-cycles for incident edges fails throughout the posted small-positive range. | Distinguish ordinary eight-cycles, the six-cycle requirement for incident edges in the eight-cycle paper, and the stricter strong six-cycle problem. Attribute the ordinary positive endpoint to Eric Li. |
| [611](https://github.com/1337isnot1337/solved-conjectures/pull/1611) | Linear maximal-clique transversal counterexamples and Θ_c(n) threshold order. | Not the exact threshold constant or the maximum-clique variant. |
| [791](https://github.com/1337isnot1337/solved-conjectures/pull/1640) | Two-stamp range ratio has a convolution-domination variational limit; rational witness exceeds 0.40316. | Analytic evaluation remains open. Restricted-basis priority is separately credited. |
| [819](https://github.com/1337isnot1337/solved-conjectures/blob/6b3dc0d462c756f7f0accad42c961a0def3942c8/results/erdos-819-quasi-sidon/sharp/README.md) | Size floor(√N) can attain (1/2+o(1))N distinct sums inside [1,N]. | Leading term only. |
| [840](https://github.com/1337isnot1337/solved-conjectures/pull/1436) | Quasi-Sidon asymptotic coefficient √(2/C), C the autoconvolution peak infimum on [0,1]. | The construction matches an existing upper bound; no numerical evaluation of C. |
| [1033](https://github.com/1337isnot1337/solved-conjectures/blob/55ebd2272bbe13b972617cb12fa5ece659123afa/results/erdos-1033-triangle-degree-sums/REVIEW.md) | Sharp Mantel-threshold triangle degree-sum constant, up to additive O(1). | Computer-assisted finite exclusions are part of the proof; self-audit specifies exact commands and records a corrected rounding direction. No independent/Lean verification there. |
| [1035](https://github.com/1337isnot1337/solved-conjectures/blob/63b7d82f2a7ade5c7390ee42e4347ecaac4d7a0d/results/erdos-1035-spanning-hypercube/proof.md) | Some absolute missing fraction suffices for a spanning Q_d on exactly 2^d host vertices. | The [self-audit](https://github.com/1337isnot1337/solved-conjectures/blob/63b7d82f2a7ade5c7390ee42e4347ecaac4d7a0d/results/erdos-1035-spanning-hypercube/audit.md) explicitly separates finite checks from the asymptotic proof. I checked the matching reduction below, not the entire sampling/conditioning construction. |

The repository credits authors per package and does not establish that all eight came from a particular model version. Official problem status and independent referee review are separate from the scope of this import.

## Independent transfer: a stronger three-regime Hall gate

Inspired by §1 of the #1035 proof. Let N roles have nonempty lists L_v from N labels B. Each role has a nonnegative measure W_v of mass at least w>0 supported on L_v×L_v, and mass at most one. Let W̄ be its average. Suppose

- W̄ ≤ K U⊗μ, where U is uniform and μ(S)≤|S|/N+δ for all S;
- W̄(b,B)+W̄(B,b)≥a/N for all except e labels;
- every label occurs on at least D lists.

Pick 0<h<1 with K(h+δ)≤w. For each integer s with D<s<(1−h)N require
```
                (a−1)s − K s(s/N+δ) − ae ≥ 0.                 (H)
```
Then there is a perfect matching. In applying this, include s=(1−h)N as well if convenient (the small-J branch already covers that equality). A simple sufficient condition is γ=a−1−K(1−h+δ)>0 and D≥ceil(ae/γ)−1.

Proof: Hall is equivalent to at most |J| lists wholly inside each label subset J. If |J|≤hN, their number is at most (N/w) W̄(J,J)≤(K/w)|J|(|J|/N+δ)≤|J|. Otherwise put S=B∖J and s=|S|. When s≤D and nonzero, any one label of S already touches at least s lists. For larger s, a list touching S contributes at most unit mass to pairs with at least one entry in S. Therefore the number touching S is at least
```
 N(W̄(S,B)+W̄(B,S)−W̄(S,S)) ≥ a(s−e)−K s(s/N+δ).
```
By (H) this is at least s. The empty complement is immediate. The same argument works for ordered pairs with repetition; no independence assumption on W_v is needed.

For the source's w=0.99, K=1.01, a=1.9, δ=10^−40, take h=0.98. Then γ>0.8797 and a/γ<2.2. **Complement sizes ≥2.2e are certified by the pair measure**, instead of the convenient 10e split in the manuscript. In particular a minimum occurrence degree of ceil(2.2e)−1 suffices. This deliberately changes only the matching gate, not the asserted hypercube constant or the construction of the hypotheses. The exception safeguard cannot just be removed: take ten identical lists each omitting the same label and choose W_v uniformly on their squares. One has w=1, δ=0, K=(10/9)², a=2, e=1, h=3/4, and γ>0, but no matching because one label is absent.

Interpretation for the old three-boundary charts: a distribution of **pairs on the same list** converts two marginal reads into a shared Hall certificate; the overlap is subtracted once by inclusion–exclusion. Separate row and column profiles without joint support do not offer this gate. There is no claim that ordinal slots satisfy a finite matrix gate or that this proves #592.

## Change adopted in this package

For each transfer, pin the exact source, spell out the tested statement rather than the problem nickname, record review level independently from computational evidence, include a counterexample to a dropped hypothesis, and give a deterministic replay tied to one explicit seam. Mark the remaining proof gap. This is the reusable format for new transfers; it is not evidence that older notes were all audited retroactively.

## Replay

The code checks the new gate with integer arithmetic and compares every certified instance to an independent augmenting-path matcher. This is a finite test of the gate and witness, not a verification of the external asymptotic theorem.
```js
function cert(L,e){
 const N=L.length;
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 let d=1n;for(let i=1n;i<=BigInt(N);i++)d=d*i/gcd(d,i);const D=d*d;
 const C=Array.from({length:N},()=>Array(N).fill(0n));
 const deg=Array(N).fill(0);
 for(const S of L){const w=D/BigInt(S.length)**2n;for(const i of S){deg[i]++;for(const j of S)C[i][j]+=w;}}
 let cap=0n;
 const a=C.map(row=>2n*row.reduce((s,x)=>{if(x>cap)cap=x;return s+x;},0n)).sort((x,y)=>x<y?-1:x>y?1:0)[e];
 const H=Math.min(N,Number(D/cap)),m=Math.min(...deg);
 for(let k=m+1;k<N-H;k++){
  const s=BigInt(k);if((a-D)*s-cap*s*s-a*BigInt(e)<0n)return false;
 }
 return true;
}
function matching(L){
 const own=Array(L.length).fill(-1);
 function match(i,seen){
  for(const j of L[i])if(!seen[j]){
   seen[j]=true;if(own[j]<0||match(own[j],seen)){own[j]=i;return true;}
  }return false;
 }
 return L.every((_,i)=>match(i,Array(L.length).fill(false)));
}
let state=8237,Ntests=0,pass=0;
function rng(){state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>8)/2**24;}
for(let N=5;N<=12;N++)for(let j=0;j<200;j++){
 const rho=.45+.5*rng();
 const L=Array.from({length:N},()=>{const S=[];for(let b=0;b<N;b++)if(rng()<rho)S.push(b);return S.length?S:[Math.floor(rng()*N)];});
 const mat=matching(L);for(let e=0;e<=2;e++){const got=cert(L,e);if(got&&!mat)throw Error("false positive");pass+=Number(got);Ntests++;}
}
const defect=Array.from({length:10},()=>Array.from({length:9},(_,i)=>i));
if(matching(defect)||cert(defect,1))throw Error("exception mattered");
if(99n*100n<=101n*98n || 11n*8797n<=5n*19000n)throw Error("constant");
console.log("tested",Ntests,"certified",pass,"exceptional counterexample checked");
```
