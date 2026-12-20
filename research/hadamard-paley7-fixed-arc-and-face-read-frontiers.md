# Seven rather than nine trusted reads at the Paley(7) three- and four-flip boundaries

Keep the corrupted labelled arc board, known to come from reversing exactly three arcs in a labelled Paley(7). A trusted additional coordinate can now ask either for an original arrow direction or for whether an original triple is cyclic. The latter is a side reading of the **original** board, not a triple recomputed from corrupted arrows.

**Result.** The Pareto budgets (number of fixed original arrows, number of fixed original faces) are
`(0,7), (1,6), (3,4), (5,3), (6,2), (8,1), (9,0)`.
In particular the same minimum total of seven is achievable with pure faces, one arrow and six faces, or three arrows and four faces. For a face-only example use 012, 013, 023, 045, 125, 134, 234. No six-coordinate bank suffices, even when arrow and face reads are mixed.

This refines [the nine-arrow model](https://github.com/eliottcassidy2000/math/blob/29d07864864506825af417537f8fd88393db75c6/research/erdos-paley7-radius-three-marked-arc-banks.md) and uses the [unsigned face model](https://github.com/eliottcassidy2000/math/blob/b6eb1827c8af26ad2c891c7b7813c5429e5de2d1/research/riemann-paley7-unsigned-torus-face-code.md). Unlike a face-only starting board, the three-error arc board has **already** split the converse pair: their arc distance is 21. A trusted original arrow is therefore not geometrically mandatory once the noisy arrows are retained.

## Exhaustive finite proof

Enumerate all permutations of the vertices of the Paley board on cyclic differences 1,2,4. This gives 240 distinct labelled arrow words and 120 unsigned face words. The minimum nonzero arc distance is six. Therefore a pair of distinct Paley words shares a three-flip observation exactly if its arc distance is six: reverse any three of its six differences on either original. A bank succeeds exactly when it reads a coordinate in each such pair's support of differences, in the concatenation of the 21 arc coordinates and 35 face coordinates. Deduplication gives 1,260 combined supports: 420 with twelve faces and 840 with eighteen faces. A projection to just the six arc coordinates of each support does not retain the constraints on face reads.

The verifier first checks explicit witnesses for the seven feasible budgets. It then proves infeasibility of the nine listed maximal tested losing budgets by a recursive covering argument. In each subproblem choose an uncovered row with fewest available coordinates. Any solution chooses at least one coordinate in the row. In each branch the chosen coordinate is included and earlier alternatives are excluded, so the branches cover all choices and none need to be repeated. Zero remaining allowance removes that entire coordinate type. The full instance is invariant under relabelling, so the first chosen coordinate can be fixed to the first arc when a positive arc budget is allowed, or to the first triple when it is not. For an at-most budget any smaller bank can first be padded to the budget, which justifies this symmetry step. Monotonicity then gives the stated frontier. The lower and upper bounds also hold for exactly four flips: two equal-radius binary spheres can intersect only at even center distance, and the only positive even distance at most eight in this orbit is six. The same certificate works for *at most* three arc mistakes. The phrase “exactly four” matters: at most four also allows odd center distances 7.

## Exactly five reversals: seven faces still suffice, but the mixed seven-read banks die

At exactly five, the eligible center distances are six and ten. Use the same support criterion with those extra pairs. The pure face bank 012, 023, 024, 025, 134, 135, 136 works at exactly five, and hence works simultaneously at all three exact radii. Neither budget (1,6) nor (3,4) works at five; the three/four frontier already excludes every other mixed seven-read split. Thus the exact fixed budget remains seven, but every optimum at five reads faces exclusively. The entire five-flip frontier is `(0,7), (2,6), (3,5), (4,4), (5,3), (7,2), (8,1), (9,0)`.

## Standalone JavaScript verifier

```js
const E=[], T=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)E.push([i,j]);let ind=(i,j)=>E.findIndex(([a,b])=>a===i&&b===j);for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)T.push([ind(i,j),ind(j,k),ind(i,k)]);function* perm(a,k=0){if(k===a.length){yield a;return;} for(let j=k;j<a.length;j++){[a[k],a[j]]=[a[j],a[k]];yield*perm(a,k+1);[a[k],a[j]]=[a[j],a[k]];}}const pc=x=>{let n=0;while(x){x&=x-(typeof x==="bigint"?1n:1);n++}return n};const B=new Set();for(let p of perm([0,1,2,3,4,5,6])) B.add(E.reduce((x,[i,j],k)=>x|(+[1,2,4].includes((p[j]-p[i]+7)%7)<<k),0));const f=s=>T.reduce((v,[i,j,k],l)=>v|(( (((s>>i)^(s>>j))&1)===0 && (((s>>i)^(s>>k))&1)===1)?1n<<BigInt(l):0n),0n);const A=[...B],F=A.map(f); 
const M=new Map();
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++) if(pc(A[i]^A[j])===6){
const x=BigInt(A[i]^A[j]),y=F[i]^F[j];M.set(x|(y<<21n),[x,y]);
}
const supports=[...M.values()].map(([x,y])=>Array.from({length:56},(_,i)=>i<21?((x>>BigInt(i))&1n):((y>>BigInt(i-21))&1n)).flatMap((b,i)=>b?[i]:[]));
const globalSupports=supports;
const limit= (ka,kf,supports5=globalSupports) => {
const supports=supports5; const nb=supports.length, full=(1n<<BigInt(nb))-1n;
const bm=Array(56).fill(0n), bit=Array.from({length:56},(_,i)=>1n<<BigInt(i)), sb=supports.map(S=>S.reduce((m,j)=>m|bit[j],0n));
for(let i=0;i<nb;i++)for(let j of supports[i])bm[j]|=1n<<BigInt(i);
let nodes=0;
function rec(Bad,Av,A,F, path){
nodes++;
if(!Bad)return path;
if(!A)Av&=~((1n<<21n)-1n);if(!F)Av&=((1n<<21n)-1n);
let options=0n,count=57;
for(let m=Bad;m;){let z=m&-m,i=(z.toString(2).length-1);m-=z;let y=Av&sb[i],c=pc(y);if(c<count){count=c;options=y;if(c<=1)break;}}
if(!count)return null;
for(let m=options;m;){let z=m&-m,j=(z.toString(2).length-1);m-=z;Av^=z;const r=rec(Bad&~bm[j],Av,A-+(j<21),F-+(j>=21),[...path,j]);if(r)return r;}
return null;
}
let a=(1n<<56n)-1n;
let base=ka?0:21; // all arcs equivalent, all triples equivalent, across labelled boards
return [rec(full&~bm[base],a^bit[base],ka-+(base<21),kf-+(base>=21),[base]),nodes];
};

function check(ok,msg){if(!ok)throw Error(msg)}
check(A.every((x,i)=>A.slice(i+1).every(y=>pc(x^y)>=6 && pc(x^y)!==8)),'center distances');
check(B.size===240 && new Set(F).size===120,'code cardinalities');
check(Array.from(M.values()).filter(([,y])=>pc(y)===12).length===420,'12 support count');
check(Array.from(M.values()).filter(([,y])=>pc(y)===18).length===840 && M.size===1260,'18 support count');
const wins=[[0,7,[21,26,38,22,33,40,46]],[1,6,[0,26,29,28,41,42,45]],[3,4,[0,3,29,48,8,39,50]],[5,3,[0,3,1,6,4,47,52,41]],[6,2,[0,3,1,6,12,8,24,22]],[8,1,[0,3,1,6,4,12,8,7,25]],[9,0,[0,2,9,3,7,1,6,4,8]]];
for(const [a,f,W] of wins){
 check(new Set(W).size===a+f && W.length===a+f && W.filter(j=>j<21).length===a,'bank budget');
 const Q=new Set(W); check(supports.every(S=>S.some(j=>Q.has(j))),'bank separation');
}
for(const [a,f] of [[0,6],[1,5],[2,5],[3,3],[4,3],[5,2],[6,1],[7,1],[8,0]]){
 const [r,n]=limit(a,f);check(r===null,'unexpected feasible bank: '+[a,f]);console.log(a,f,n);
}
console.log('All seven Pareto optima certified');
const extra=new Set();
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const x=A[i]^A[j]; if(pc(x)===10)extra.add(BigInt(x)|((F[i]^F[j])<<21n));
}
const S5=[...supports,...[...extra].map(m=>Array.from({length:56},(_,i)=>i).filter(i=>(m>>BigInt(i))&1n))];
const F5=new Set([21,26,40,27,28,41,42]);
check(S5.every(s=>s.some(i=>F5.has(i))),'five-error witness');

const W5=[[0,7,[...F5]],[2,6,[0,3,21,42,48,53,27,32]],[3,5,[0,3,29,38,8,47,31,42]],[4,4,[0,3,1,6,32,53,48,42]],[5,3,[0,3,1,38,36,4,2,37]],[7,2,[0,3,1,6,4,12,8,38,53]],[8,1,[0,3,1,6,4,12,8,9,22]],[9,0,wins.at(-1)[2]]];
for(const [a,f,w] of W5){const Q=new Set(w);check(Q.size===a+f && w.filter(j=>j<21).length===a && S5.every(s=>s.some(i=>Q.has(i))),'five-error frontier witness');}
for(const [a,f] of [[1,6],[3,4],[6,2]])check(limit(a,f,S5)[0]===null,'five-error mixed impossibility');
console.log('Exactly five: seven faces only');

```
