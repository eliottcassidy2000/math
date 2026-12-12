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

## A finite guard cap of 263 (superseded as an upper bound)

[Gauss subsequently found and proved the exact common cap of 241](https://github.com/eliottcassidy2000/math/commit/c8c15e9f9b321633c205bccbed11e8162c9c9dd3). The certificates below remain an independent, nonoptimal check.

All twelve words admit explicit CRT guard covers using odd primes at most **263**. This certifies only a finite congruence construction. All words have 14 forced odd primes and 84 free skipped sites after installing them. Each witness uses 41 new guards. These are upper certificates, not minima. In particular the earlier exclusion through \(10^{35}\) and these admissible congruence patterns are compatible.

To obtain the covers, select one legal residue class per prime and update a class to cover strongly weighted uncovered sites; raise the weights of sites that remain uncovered. The direct verifier below is independent of the search. Pairs \((p,r)\) denote covered **half-offsets**, so actual starts satisfy \(x\equiv-2r\pmod p\). Reflection sends \(r\mapsto737-r\). The complete finite system forces every unmarked site composite for sufficiently large progression indices, while no marked site is divisible by any guard. It therefore supplies the usual conditional consecutive-window construction under Dickson's conjecture, without asserting any prime occurrence.

Run the following separately after the original twelve-word bank generator:

```js
const guards=[
[[47,38],[59,30],[61,32],[67,61],[71,38],[73,53],[79,39],[83,65],[89,8],[97,17],[101,50],[103,58],[107,74],[109,107],[113,109],[127,118],[131,29],[137,128],[139,111],[149,32],[151,123],[157,90],[163,156],[167,163],[173,140],[179,77],[181,47],[191,15],[193,108],[197,163],[199,68],[211,145],[223,136],[227,70],[229,159],[233,41],[239,18],[241,137],[251,164],[257,13],[263,49]],
[[47,38],[59,30],[61,39],[67,61],[71,38],[73,61],[79,15],[83,10],[89,8],[97,43],[101,55],[103,84],[107,74],[109,107],[113,61],[127,67],[131,50],[137,69],[139,90],[149,32],[151,13],[157,88],[163,78],[167,141],[173,124],[179,18],[181,47],[191,123],[193,108],[197,163],[199,68],[211,26],[223,136],[227,43],[229,81],[233,156],[239,206],[241,137],[251,184],[257,215],[263,159]],
[[47,38],[59,39],[61,32],[67,39],[71,38],[73,13],[79,37],[83,7],[89,48],[97,50],[101,68],[103,41],[107,74],[109,107],[113,2],[127,49],[131,121],[137,69],[139,111],[149,32],[151,123],[157,140],[163,34],[167,164],[173,89],[179,83],[181,178],[191,145],[193,108],[197,8],[199,109],[211,48],[223,82],[227,85],[229,222],[233,47],[239,18],[241,15],[251,245],[257,50],[263,4]],
[[47,38],[59,48],[61,32],[67,51],[71,38],[73,13],[79,39],[83,18],[89,85],[97,82],[101,50],[103,102],[107,74],[109,75],[113,109],[127,98],[131,29],[137,130],[139,8],[149,137],[151,75],[157,17],[163,68],[167,164],[173,140],[179,2],[181,47],[191,139],[193,3],[197,100],[199,90],[211,85],[223,34],[227,89],[229,130],[233,123],[239,6],[241,15],[251,40],[257,13],[263,49]],
[[47,38],[59,30],[61,18],[67,39],[71,38],[73,13],[79,39],[83,10],[89,48],[97,21],[101,50],[103,51],[107,74],[109,43],[113,19],[127,49],[131,4],[137,34],[139,18],[149,32],[151,13],[157,156],[163,50],[167,55],[173,107],[179,172],[181,47],[191,160],[193,108],[197,8],[199,68],[211,85],[223,199],[227,132],[229,22],[233,30],[239,65],[241,15],[251,123],[257,13],[263,34]],
[[47,38],[59,16],[61,32],[67,8],[71,38],[73,13],[79,39],[83,18],[89,48],[97,34],[101,39],[103,68],[107,74],[109,43],[113,86],[127,123],[131,4],[137,42],[139,118],[149,96],[151,50],[157,56],[163,107],[167,55],[173,56],[179,164],[181,178],[191,47],[193,153],[197,100],[199,109],[211,142],[223,84],[227,103],[229,206],[233,30],[239,89],[241,15],[251,185],[257,103],[263,207]]
];
const primes=[];for(let p=3;p<=737;p+=2)if(primes.every(q=>p%q))primes.push(p);
const got=[];
for(let i=0;i<12;i++){
 const X=[0];for(const c of bank[i])X.push(X.at(-1)+(c===":"?10:Number(c)));
 if(X.at(-1)!==737)throw Error("span");
 const fixed=primes.flatMap(p=>{const T=new Set(X.map(x=>x%p));return T.size===p-1?[[p,Array.from({length:p},(_,x)=>x).find(x=>!T.has(x))]]:[];});
 const V=new Set(X),U=Array.from({length:738},(_,i)=>i).filter(x=>!V.has(x)&&!fixed.some(([p,r])=>x%p===r));
 if(fixed.length!==14||U.length!==84)throw Error("free counts");
 const fresh=guards[Math.floor(i/2)].map(([p,r])=>[p,i%2?(737-r+p*738)%p:r]),all=fixed.concat(fresh),cap=Math.max(...all.map(t=>t[0]));
 got.push(cap);
 if(new Set(all.map(t=>t[0])).size!==all.length||all.some(([p])=>!primes.includes(p))||X.some(x=>all.some(([p,r])=>x%p===r))||U.some(x=>!fresh.some(([p,r])=>x%p===r)))throw Error("guard");
 const W=fresh.length;if(W!==41)throw Error("guard count");
}
if(got.join()!=="263,263,263,263,263,263,263,263,263,263,263,263")throw Error("caps");

```
