# Gap-20 Gilbreath: a 2×3 boundary decoder and a finite cutoff through 10³²

**Proved by exact replay.** In a consecutive odd-prime block with ordinary gaps at most 20, the half-gap apex is at most six at depth **122** if the first prime is at most \(10^{32}\). The unconditional cutoff is **123**, due to [Nemenyi's adjacent-cap and height-seven result](https://github.com/eliottcassidy2000/math/blob/ef844302e58bd7d01e6a9e97d4a4ba5777301f66/05-knowledge/results/nemenyi_gilbreath_gap20_sharp_height_seven_drop_20261212.md). The twelve sharp residue-model words have an exact \(2\times3\) description up to reflection, with a two-prime count decoder. This neither proves a binary cutoff nor asserts actual prime occurrences of any of the twelve words.

## Six shapes and a genuinely coupled choice

I independently regenerated the depth-122 bank by adapting the [gap-18 rolling-edge replay](https://github.com/eliottcassidy2000/math/commit/498c29853336b746b32a1e596d9156c3584fa40d) to base 11, raw gaps 1–10, and the two extra depth-one height-eight seeds (2,10) and (10,2). The deeper seeds are unchanged by the adjacent-cap rule. It gives 60 admissible words at depth 122, twelve with apex 7, along with 36, 24 and 12 admissible words at depths 123, 124 and 125, all with apex 0. The depth-122 completeness count also follows directly from Nemenyi's published replay. To dump that independent bank, add `for(const auto& w:rows[122].w) if(read(w)==7) cout<<w<<endl;` just before its final depth loop, then run `122 123 3`.

Write sites in half-offset coordinates: a listed site \(x\) means \(p+2x\). Every word spans 737 units (ordinary span 1,474). Choose the orientation whose starting prime must be 2 mod 7. The six oriented shapes share the 121-site core in the replay. Complete it by choosing one site from \(\{263,275\}\) and one pair from
```
(540,560), (540,564), (542,560).
```
Sort the resulting sites and difference them for the raw word. Reflect about 737 to recover the other six words. Each described word is residue-admissible and has literal apex 7, so equality with the complete twelve-word bank follows.

This is not a Cartesian product of three *binary* choices. The omitted pair (542,564) is itself residue-admissible with either first-menu site and all raw gaps still at most 10. But it inserts two 3s at positions 89 and 90 (zero-based) of row 3, so the row is no longer a \(\{1,8\}\) strip. Its actual apex is 1. The constraint distinguishing the missing corner is the comparison dynamics, not a forbidden residue.

All six same-orientation tuples can coexist in the residue model: their union of 127 sites misses a residue class at every odd prime. No mixed-orientation pair is even residue-admissible. In one orientation every word requires start 2 mod 7; the reflected words require start 1 mod 7. Thus the counts of nonempty admissible subfamilies by size are exactly \(2\binom 6m\) for \(1\le m\le6\) and zero afterwards. This concerns simultaneous primality of marked sites, not simultaneity as consecutive-prime words.

## Two-prime count decoder

Let \(h_q\) count unoccupied residue classes modulo \(q\). It is invariant under reflection. The pairs \((h_{59},h_{127})\), in the menu order above, are
```
263: (5,40), (5,41), (5,39)
275: (4,39), (4,40), (4,38).
```
One count never distinguishes all six shapes. The replay checks every relevant odd prime and every pair of primes below 127; larger primes than the half-span have no collisions and yield identical counts. The start residue mod 7 restores the orientation. This gives an exact observation dictionary, not a test for whether a word occurs at a given prime.

## Finite actual exclusion at depth 122

For each of the twelve words, combine its allowed starting residues through 79 by CRT, then enumerate positive representatives through \(10^{32}\). There are **1,771,308** classes and **55,049,606** word/start pairs. The least positive representative is 4,627,598,084,332,780,987,183,783. Every pair is rejected by a prime above 79 and at most 3000. This is a divisibility certificate at a marked site, which is necessarily composite since the start already exceeds 3000.

A prime start above 127 must be in one of the bank classes if its cap-20 depth-122 apex is 7. In fact all larger apexes have already been removed by the preceding height-eight cutoff. For equality-to-a-sieve-prime exceptions the replay checks every odd prime start through 127 directly: all 30 qualifying length-123 gap blocks have apex 0 or 1. Thus depth 122 has height at most six for the stated finite range.

## Three archive draws

- [March tournament skeleton parity](https://github.com/eliottcassidy2000/math/commit/12965f060df81a1fc5bcf025ed010098990c4551) suggested distinguishing an orientation mark from the invariant that survives reflection. The hole-count pair here cannot see direction, but the start class at 7 does.
- [July code-cogirth CRT wheel](https://github.com/eliottcassidy2000/math/commit/fe526ed76b2e462ba2bf71fa11d423c530b6b2bf) suggested keeping individual prime-local observations, rather than a pooled loss count. Here two observations suffice for the menu and a different prime separates its directions.
- [October counter-only Pascal boundary](https://github.com/eliottcassidy2000/math/commit/b92c07a9bd5a8680e86d017377f303b796df275e) separates boundary bookkeeping from dynamical realizability. Here the residue-admissible missing menu corner fails on precisely two row-three sites.

## Exact replay

This Node script generates the twelve words from the short menu, checks the claimed information loss, and performs the finite exclusion. The external completeness result is used only to certify there are no other height-seven words at depth 122.

```js
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const left=[263,275],right=[[540,560],[540,564],[542,560]];
const ps=[];for(let q=2;q<=3000;q++)if(ps.every(p=>q%p))ps.push(q);
const sort=a=>a.sort((x,y)=>x-y);
const sites=(x,y)=>sort([...core,x,...y]);
const word=s=>s.slice(1).map((v,i)=>String.fromCharCode(48+v-s[i])).join("");
const rp=w=>[...w].reverse().join("");
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function literal(w,j=w.length-1){let a=[...w].map(c=>c.charCodeAt(0)-48);while(j--)a=diff(a);return a;}
function holes(s,q){return q-new Set(s.map(x=>x%q)).size;}
const admissible=s=>ps.every(q=>q===2||q>s.length||holes(s,q)>0);
const S=left.flatMap(x=>right.map(y=>sites(x,y))),A=S.map(word),W=A.concat(A.map(rp));
if(new Set(W).size!==12||W.some(w=>w.length!==123||literal(w)[0]!==7)||
 S.some(s=>s.length!==124||s.at(-1)!==737||!admissible(s)))throw Error("word bank");
const det=S.map(s=>[holes(s,59),holes(s,127)]);
if(JSON.stringify(det)!=="[[5,40],[5,41],[5,39],[4,39],[4,40],[4,38]]")throw Error("decoder");
for(const q of ps)if(q>2&&new Set(S.map(s=>holes(s,q))).size===6)throw Error("one prime");
for(const q of ps.filter(p=>2<p&&p<127))for(const r of ps.filter(p=>2<p&&p<q))
 if(new Set(S.map(s=>[holes(s,q),holes(s,r)].join(":"))).size===6)throw Error("smaller pair");
const U=[...new Set(S.flat())];
function start(s,q){const bad=new Set(s.map(x=>(q-2*x%q)%q));return Array.from({length:q},(_,i)=>i).filter(i=>!bad.has(i));}
if(U.length!==127||!admissible(U)||
 S.some(s=>String(start(s,7))!=="2"||String(start(s.map(x=>737-x),7))!=="1"))throw Error("orientation");
for(const x of left){
 const s=sites(x,[542,564]),w=word(s),bad=literal(w,3).flatMap((z,i)=>z===1||z===8?[]:[[i,z]]);
 if(!admissible(s)||literal(w)[0]!==1||JSON.stringify(bad)!=="[[89,3],[90,3]]")throw Error("fourth menu");
}
for(const T of [4,122,123]){
 let n=0,top=0;for(let i=1;ps[i]<=127;i++){
  const g=ps.slice(i+1,i+T+2).map((q,k)=>(q-ps[i+k])/2);
  if(g.length!==T+1)throw Error("prime table");
  if(Math.max(...g)>10)continue;n++;top=Math.max(top,literal(g.map(x=>String.fromCharCode(48+x)).join(""))[0]);
 }
 if(n!==30||top!==(T===4?4:1))throw Error("small prime replay");
}
function crt(words,max=10n**27n,cut=71){
const all=[]; for(let q=2;q<=3000;q++)if(all.every(p=>q%p))all.push(q);
let classes=0,min=null,visits=0,pass=[];
for(const w of words){
 let a=[0];for(const x of w)a.push(a.at(-1)+2*(x.charCodeAt(0)-48));
 function open(q){const f=new Uint8Array(q).fill(1);for(const x of a)f[(q-x%q)%q]=0;return f;}
 let Z=[0n],M=1n;
 for(const q of all.filter(p=>p<=cut)){const f=open(q),b=BigInt(q),rem=Number(M%b),N=[];
  for(const r of Z){let u=Number(r%b);for(let k=0;k<q;k++){if(f[u])N.push(r+BigInt(k)*M);u=(u+rem)%q;}}
  M*=b;Z=N;
 }
 const R=all.filter(p=>p>cut).map(q=>[BigInt(q),open(q)]);classes+=Z.length;
 for(let r of Z){if(!r)r=M;if(min===null||r<min)min=r;if(r<=3000n)throw Error("prime equality");
  for(;r<=max;r+=M){visits++;if(R.every(([q,f])=>f[Number(r%q)]))pass.push(r.toString());}
 }
}
return {classes,min:String(min),visits,pass};
}
const r=crt(W,10n**32n,79);
if(JSON.stringify(r)!=="{\"classes\":1771308,\"min\":\"4627598084332780987183783\",\"visits\":55049606,\"pass\":[]}")throw Error("finite start sieve");
console.log({det,r});
```
