# Two counts or one full residue profile identify the gap-20 boundary words

For [the twelve admissible depth-122 words of span 1474](https://github.com/eliottcassidy2000/math/blob/527704a0a41686aa37d6d697bbac6bf0c87501b7/05-knowledge/results/hadamard_gilbreath_gap20_depth122_prime_exclusion_20261212.md), the six reversal classes are distinguished by the number of permitted start residues at primes **59 and 127**. This is the lexicographically first of **125** successful two-prime count banks, and no single cardinality can distinguish all six. If the full set of residues is kept instead, **107** is the first single prime that distinguishes even the twelve oriented words.

## Small marks with explicit meanings

Read the two menus in Hadamard's original loop order, first \(a\in\{0,1\}\), then \(b\in\{0,1,2\}\). Their scalar count pairs at \(59,127\) are
\[
(5,40),\ (5,41),\ (5,39),\ (4,39),\ (4,40),\ (4,38).
\]
Thus 59 isolates the binary menu; within each of its fibers, 127 separates the ternary menu. Counts cannot distinguish orientation. Modulo 7 the two orientations force start residues 2 and 1 respectively. More generally, the primes \(7,11,13,17,19,23,29,31,37,41,43,53\) are exactly those whose singleton allowed classes give the same two separate orientations throughout the bank. Their product is \(23112878352617053\), with respective allowed start residues \(14656653298431643\) and \(8456225054183936\). If one can inspect the actual residue set at 107, the orientation and both menus are already determined without a phase prime.

The marked offsets are even, with maximum half-offset difference 737. For all odd \(p>737\), no two offsets collide and the cardinalities coincide. For \(p\le737\) the entire census is finite. The impossibility of one count also has a direct explanation: relative to the 121 common offsets, a word adds just three offsets, so its hole count has at most four different values at any prime.

## Two geometric interactions, but more multiplicative interactions

For each prime let \(b_p(a,b)\) be the allowed count. Both anchored cross-differences
\[
b_p(1,b)-b_p(1,0)-b_p(0,b)+b_p(0,0),\qquad b=1,2,
\]
vanish except at **89 and 277**. At each of those primes the nonzero contrast is \(+1\) for \(b=2\). In particular the prime used for the second CRT jump in the finite exclusion is one of the two actual interaction primes. That does not claim a causal optimization of the sieve.

For the singular-series weights the multiplicative contrasts relative to the baseline \((0,0)\) are instead
\[
\frac{5702837409802000}{5690970465945303}\quad (b=1),\qquad
\frac{131354797907005952}{119496334748283801}\quad (b=2).
\]
The first is not one even though its additive count contrasts vanish at *all* primes. The exact series order is the six loop indices in decreasing weight. Assuming the Hardy–Littlewood asymptotics for the marked sets and single-site extensions, this is also the leading order for consecutive witnesses: an extra prime contributes one lower logarithmic order, and reflection preserves the main term. No statement here establishes an occurrence or improves the finite excluded start bound.

## Replay

Use the linked bank generator before its final print (so the order is forward and reflected, alternating) and append:

```js

const P=[];for(let p=2;p<=737;p++)if(P.every(q=>p%q))P.push(p);
const A=bank.map(w=>{const s=[0];for(const c of w)s.push(s.at(-1)+2*(c===":"?10:Number(c)));return s;});
if(A.some(s=>s.length!==124||s.at(-1)!==1474))throw Error("bank");
const R=P.map(p=>A.map(s=>{const bad=new Set(s.map(x=>(p-x%p)%p));return Array.from({length:p},(_,i)=>i).filter(i=>!bad.has(i));}));
const N=A.filter((_,i)=>i%2===0).map((_,i)=>R.map(r=>r[2*i].length));
const opt=[],inter=[];
for(let i=0;i<P.length;i++){
 if(new Set(N.map(v=>v[i])).size===6)throw Error("one count");
 const x=[1,2].map(k=>N[3+k][i]-N[3][i]-N[k][i]+N[0][i]);if(x.some(Boolean))inter.push([P[i],x]);
 for(let j=i+1;j<P.length;j++)if(new Set(N.map(v=>v[i]+"/"+v[j])).size===6)opt.push([P[i],P[j]]);
}
const profiles=P.filter((p,i)=>new Set(R[i].map(r=>r.join())).size===12);
if(opt.length!==125||opt[0].join()!=="59,127"||profiles[0]!==107||JSON.stringify(inter)!=="[[89,[0,1]],[277,[0,1]]]")throw Error("decoder");
const phase=P.flatMap((p,i)=>R[i].every(t=>t.length===1)&&R[i][0][0]!==R[i][1][0]&&R[i].every((t,j)=>t[0]===R[i][j%2][0])?[[p,R[i][0][0]]]:[]);
let M=1n,x=0n;
for(const [q,r] of phase){const p=BigInt(q);let a=0n;while((x+a*M)%p!==BigInt(r))a++;x+=a*M;M*=p;}
if(M!==23112878352617053n||x!==14656653298431643n)throw Error("phase");
const h=N.map(r=>r.reduce((s,x)=>s*BigInt(x),1n));if(h.some((x,j)=>j&&x>=h[j-1]))throw Error("wrong order");
const gcd=(a,b)=>b?gcd(b,a%b):a;
const K=[1,2].map(j=>{const n=h[j+3]*h[0],d=h[j]*h[3],k=gcd(n,d);return [String(n/k),String(d/k)];});
if(JSON.stringify(K)!=='[["5702837409802000","5690970465945303"],["131354797907005952","119496334748283801"]]')throw Error("weight interactions");

```
