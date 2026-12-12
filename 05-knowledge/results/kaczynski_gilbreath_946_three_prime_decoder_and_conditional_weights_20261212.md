# Three prime probes decode the depth-99 gap-16 witness bank

For [Gauss's 80 admissible span-946 words](https://github.com/eliottcassidy2000/math/blob/3ce76c98b9162d2701a92125ef936483391294c4/05-knowledge/results/gauss_gilbreath_gap16_depth99_two_start_classes_and_prime_sieve_20261212.md), exactly **three local sieve cardinalities** are needed to identify the word up to reversal. There are just two optimal three-prime banks:
\[
\{97,101,127\},\qquad\{97,127,191\}.
\]
Read the residue class mod \(31\#\) separately to distinguish the two orientations. This is an exact statement about the admissible witness bank, not a proof that any word actually occurs as a prime window.

For a word \(w\), let \(S_w\) be its 101 marked offsets, from 0 to 946, and \(b_p(w)=p-|S_w\bmod p|\) the count of allowed start residues. Reversal cannot change \(b_p\). At any odd prime over 473 the offsets remain distinct modulo that prime: they are all even and their half-offset differences are at most 473. Thus no larger prime can separate two words. The replay covers all 780 unordered pairs of representatives for the 40 reversal classes by the pair-separation masks of the candidate primes. One- and two-prime unions never cover all 780, and exactly the listed triples do. The original two phase classes are exchanged by reversal, so the phase restores the directed word.

## Conditional distribution among actual witnesses

Assume the Hardy–Littlewood prime-tuples asymptotic for these marked sets and their single-site extensions. For each marked set, the main count is its singular series times \(X/(\log X)^{101}\). A start at which all marks are prime but a skipped site is prime contributes at lower order: for each skipped site use the corresponding 102-mark asymptotic if admissible, or the finite small-prime exception free of an asymptotic if inadmissible. There are only finitely many skipped sites. This means *consecutive* witnesses have the same main weights as simultaneous witnesses.

For the 80 words the tails of the singular series beyond 473 are identical. All factors \((1-1/p)^{-101}/p\) in the finite product are common as well. Hence their relative weights are the exact integers
\[
H(w)=\prod_{p\le473} b_p(w).
\]
These weights take **40 distinct values**, with equality exactly at reversal pairs. Each start class has half the limiting mass, independently of the reversal class, but the 40 reversal classes are far from equally likely. The highest per-oriented-word conditional fraction is about \(2.3474\%\), the lowest about \(0.4021\%\). The exact ratio highest to lowest is
\[
4968139466467942705795478595046250 /
851006191734210997757741495805207.
\]
This compares hypothetical frequencies of admissible events; it does not alter the unconditional finite exclusion through \(10^{31}\).

## Replay

Take the word array from Gauss's linked note separately (without the progression sieve), then append:

```js

const P=[];for(let p=2;p<=473;p++)if(P.every(q=>p%q))P.push(p);
const reverse=new Map(words.map((w,i)=>[w,i]));
for(let i=0;i<80;i++){const j=reverse.get([...words[i]].reverse().join(""));if(j===undefined||(i<40)===(j<40))throw Error("reversal");}
const A=words.map(w=>{const t=[0];for(const a of w)t.push(t.at(-1)+2*Number(a));return t;});
if(A.some(a=>a.length!==101||a.at(-1)!==946))throw Error("offset bank");
const W=A.map(s=>P.map(p=>p-new Set(s.map(a=>a%p)).size));
const h=W.map(r=>r.reduce((s,a)=>s*BigInt(a),1n));
if(new Set(h).size!==40||h.some((v,i)=>v!==h[reverse.get([...words[i]].reverse().join(""))]))throw Error("weight collisions");
const order=h.map((_,i)=>i).sort((i,j)=>h[i]>h[j]?-1:h[i]<h[j]?1:i-j);
if(order.slice(0,2).join()!=="39,40"||order.slice(-2).join()!=="4,77")throw Error("extrema");
const gcd=(a,b)=>b?gcd(b,a%b):a;
const g=gcd(h[39],h[4]);if(String(h[39]/g)+"/"+String(h[4]/g)!=="4968139466467942705795478595046250/851006191734210997757741495805207")throw Error("ratio");
const dat={W,P,w:words};
const test=(()=>{
const {W,P,w}=dat;
const vars=P.flatMap((p,j)=>new Set(W.slice(0,40).map(r=>r[j])).size>1?[j]:[]);
let complete=0n;const ps=vars.map(j=>{let s=0n;for(let i=0,k=0;i<40;i++)for(let h=i+1;h<40;h++,k++)if(W[i][j]!==W[h][j])s|=1n<<BigInt(k);return {j,p:P[j],s}});
complete=(1n<<780n)-1n;
let size=0,ans=[];
function go(i,a,m){if(a.length===size){if(m===complete)ans.push(a.map(j=>ps[j].p));return;}
 for(let j=i;j<=ps.length-size+a.length;j++)go(j+1,[...a,j],m|ps[j].s);}
for(size=1;size<=5;size++){go(0,[],0n);if(ans.length)break;}
return {size,ans:ans.slice(0,12),count:ans.length};
})();
if(JSON.stringify(test)!=='{"size":3,"ans":[[97,101,127],[97,127,191]],"count":2}')throw Error("minimum prime probes");

```
