# Report and Run on two Collatz triples: exact shared tails and an infinite affine lift

This compares §5.2 of [Kawarabayashi–Kohara, Report-and-Run](https://arxiv.org/abs/2612.03886) with Collatz tail caching. The user's grouping is (55,250,133) and (160,217,352). I searched the repo and conversation history for those exact grouped literals without finding their original joint note, so the conclusions use freshly verified integer trajectories and the closest established threads: [the prior Collatz SCC census](../collatz_mod6_20260917_extended_collatz_scc.out), [the independently marked 31/217 tournament switch](../chanpak_joint_views_entropy_31_217_20261203/README.md), [the 133 ancestry and cut relay](../chanpak_23_133_161_relay_20261204/README.md), and [the square-norm parity separator](../square_norm_collatz_phase_separation_20261204/README.md). The 217 path count and the Collatz start at 217 are not identified.

## 1. The shared work is a reverse tree, not two disjoint triples

Use the shortcut T(n)=n/2 for even n and (3n+1)/2 for odd n. All six starts first meet collectively at 20. A fresh exact traversal gives:
```
first merge             shortcut steps to it
55 and 250 at 125       2 and 1
217 joins at 92         6 from 217; 58 from 55
160 joins at 80         1 from 160; 63 from 55
133 and 352 at 44       8 and 3
all six at 20           65,64,14,3,13,9 in given order
20 to 1                 six steps, shared
```
In particular 133 joins 352, not the other two elements of its own named group. Both named triples first meet internally at 20. The six separate runs take 204 shortcut evaluations, but the union contains only **96 distinct nonterminal vertices**. A report-once run saves exactly 108 successor evaluations. The junction labels 92=4·23 and 44=4·11 can be kept as exact address checks, not conversions of candidate tournament heights.

On any finite batch, a functional-graph replay can follow unique successors until a settled node, an existing cycle, or a specified resource cap. On a settled hit, walk back once and report the result for every visited exact integer: remaining hops = 1 + remaining hops of successor; remaining peak = max(current integer, successor peak), with an analogous additive statistic for number of odd steps. Mark a cycle as such, not as reaching 1. Mark a resource cap as unsettled, not as divergence. For any set of terminating starts, a cache by **exact integer** makes one successor evaluation per distinct nonterminal vertex; this is the state compression from the report-and-run viewpoint. It does not inherit the paper's APSP bound on an unbounded Collatz graph.

## 2. One affine report for every fixed parity word

A word w of length k with r odd steps has the affine expression T^k(n)=(3^r n+b)/2^k on a unique residue class modulo 2^k. Therefore, if prefix n reaches m along w, so does
```
n + 2^k z  →  m + 3^r z
```
with the same k-step word for every allowed integer z. The two cylinders sharing one endpoint are even more general: their allowable landing values are congruence classes modulo 3^r and 3^{r'}. They have an exact common-tail lift iff the two residues agree modulo 3^min(r,r'). This is an exact compatibility check, unlike coalescing states merely because the starts have the same parity residue.

A second safe reuse is a descent certificate. If 3^r<2^k, the affine report proves descent for every member of its cylinder above the exact inequality n>b/(2^k−3^r). Finite prefixes that do not meet this test are not counterexamples; they can request a longer report. This is the rigorous analogue of allowing local run steps only when a certificate is strong enough.

## 3. Simultaneously lifting all six branches without changing their merge shape

The tuples (n,k,r) for first arrival at 20 are:
```
(55,65,40)   (250,64,38)   (133,14,7)
(160,3,0)   (217,13,6)     (352,9,3).
```
The common possible landing class for these six particular prefixes is exactly
```
m(t)=20+3^40 t.
```
For each triple (n,k,r) its corresponding lifted start is
```
n(t)=n+2^k 3^(40-r) t.
```
This period is the smallest positive common one for those fixed prefix words, since at least one branch requires modulus 3^40. At every nonnegative integer t all the prescribed prefixes and their original mergers persist. At a shared original node the remaining suffix has the same length and odd count, so its affine slope in t agrees on all incoming branches. To check no extra merger occurs before the designated endpoint, compare every pair of affine intermediate states: if slopes differ they can collide at only one rational t. The exact replay finds **no unintended positive integer collision**. This includes comparisons within one prefix. Hence the six-prefix union has the same five merge junctions for every t≥0.

There is an infinite certified **terminating** subfamily, not just an affine coalescence. Take h any positive multiple of 2·3^39, so Euler's theorem gives 2^h≡1 mod3^40. Then the common endpoint 20·2^h is admissible; it descends by h halvings to 20 and then to 1. An explicit much smaller member t=1 reaches m=12157665459056928821 and takes 303 further shortcut steps to 1, directly checked with BigInts. No assertion is made that the shared endpoint terminates for every t.

Two smaller partial lifts are also useful: 55+4t and 250+18t meet at 125+9t; 133+256t and 352+648t meet at 44+81t. The 217 prefix to 80 uses six odd moves and therefore its two-start lift with 160 has landing stride 729: (217+2048t,160+1458t) meet at 80+729t. Numerically 160+217+352=729 as well; that equality is at the seed only, whereas the stride 729 is forced by the actual six odd steps.

## 4. The previous square-norm report is not determined by the merge shape

Testing each start at the address 4n+1 gives the same ordered pattern **pass, fail, pass** for both named triples:
```
221=5²+14²       1001=7·11·13     533=2²+23²
641=4²+25²       869=11·79        1409=25²+28².
```
The two middle labels fail because an inert prime appears to odd exponent. But the same exact six-branch merge shape can carry **six failures**: the lifted member t=113 has inert-prime witnesses (3,191,199,11,19,7) at its six starts, in the named order. Every listed valuation is odd, checked in the replay. Its common tail settles at 1 after a further 416 shortcut steps. This is an explicit crossed control tying the latest sparse repair graph to the memoized tail: the cache can share the settled tail, but cannot infer the unrelated square-norm status of its inputs.

## Exact replay

```js

const root=[55,250,133,160,217,352];const T=n=>n&1?(3*n+1)/2:n/2;
function P(n){let a=[n];while(n!==1){n=T(n);a.push(n);}return a;}
const paths=root.map(P), joined=paths[0].find(x=>paths.every(p=>p.includes(x)));const pair=[];
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++){let x=paths[a].find(y=>paths[b].includes(y));pair.push([root[a],root[b],x,paths[a].indexOf(x),paths[b].indexOf(x)]);}
const first=paths.map((p,i)=>{let k=p.indexOf(joined),b=p.slice(0,k).map(x=>x&1);return [root[i],k,b.reduce((x,y)=>x+y,0),b.join("")]});

const M=3n**40n;const sheets=first.map(([n,k,s])=>[BigInt(n),k,s,(2n**BigInt(k))*(3n**BigInt(40-s))]);
let conflicts=[];
for(let i=0;i<6;i++)for(let j=i;j<6;j++)for(let u=0;u<=first[i][1];u++)for(let v=(i===j?u+1:0);v<=first[j][1];v++){
 const x=paths[i][u],y=paths[j][v],a=sheets[i][3]/2n**BigInt(u)*3n**BigInt(paths[i].slice(0,u).filter(t=>t&1).length),b=sheets[j][3]/2n**BigInt(v)*3n**BigInt(paths[j].slice(0,v).filter(t=>t&1).length);
 if(a===b)continue;const t=BigInt(y-x);if(t%(a-b)===0n&&t/(a-b)>0n)conflicts.push([i,j,u,v,String(t/(a-b))]);
}
function bigT(n){return n&1n?(3n*n+1n)/2n:n/2n;}
const runs=[];for(let t=0n;t<=5n;t++){let f=20n+M*t,x=f,b=x,k=0;while(x!==1n&&k<20000){x=bigT(x);if(x>b)b=x;k++;}
 runs.push({t:String(t),meeting:String(f),steps:k,settled:x===1n,peak:String(b),roots:sheets.map(([n,k,s,d])=>String(n+d*t))});}
function sumsq(n){for(let a=0;a*a<=n;a++){let b=Math.sqrt(n-a*a);if(Number.isInteger(b))return[a,b];}return null;}
console.log({M:String(M),conflicts,sheets:sheets.map(([n,k,s,d])=>[String(n),k,s,String(d)]),runs,norms:root.map(v=>[v,4*v+1,sumsq(4*v+1)])});
```

```js

const root=[55,250,133,160,217,352];const T=n=>n&1?(3*n+1)/2:n/2;
function P(n){let a=[n];while(n!==1){n=T(n);a.push(n);}return a;}
const paths=root.map(P), joined=paths[0].find(x=>paths.every(p=>p.includes(x)));const pair=[];
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++){let x=paths[a].find(y=>paths[b].includes(y));pair.push([root[a],root[b],x,paths[a].indexOf(x),paths[b].indexOf(x)]);}
const first=paths.map((p,i)=>{let k=p.indexOf(joined),b=p.slice(0,k).map(x=>x&1);return [root[i],k,b.reduce((x,y)=>x+y,0),b.join("")]});

const M=3n**40n;const sheets=first.map(([n,k,s])=>[BigInt(n),k,s,(2n**BigInt(k))*(3n**BigInt(40-s))]);

const primes=[3,7,11,19,23,31,43,47,59,67,71,79,83,103,107,127,131,139,151,163,167,179,191,199,211,223,227,239,251,263,271,283,307,311,331,347,359,367,379,383,419,431,439,443,463,467,479,487,491,499];
function fails(n){for(let p of primes){let z=BigInt(p),e=0;while(n%z===0n){e++;n/=z;}if(e&1)return p;}return 0;}
let hit=null;
for(let t=1n;t<10000n;t++){let all=sheets.map(([n,k,s,d])=>fails(4n*(n+d*t)+1n));if(all.every(x=>x)){hit=[Number(t),all];break;}}
let row=hit?sheets.map(([n,k,s,d])=>String(n+d*BigInt(hit[0]))):[];
const report=hit?(()=>{let x=20n+M*BigInt(hit[0]),k=0;for(;k<20000&&x!==1n;k++)x=x&1n?(3n*x+1n)/2n:x/2n;return [k,String(x)];})():null;
console.log({hit,row,report});

```
