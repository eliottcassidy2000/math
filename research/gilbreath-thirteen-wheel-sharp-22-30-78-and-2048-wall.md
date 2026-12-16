# Adding 13 gives exact alphabet caps 78, 30, 22 and a 2048-gap reset witness

The [sharp 5·7·11 wheel](https://github.com/eliottcassidy2000/math/blob/888e3c0f9e7709f8951bcd6b026e085d2dcaa026/research/gilbreath-wheel-minimal-gap-extensions-14-24-and-permanent-reset.md) keeps odd endpoints prime-to-wheel after the marked initial gaps 4,6. Add the prime 13, keeping 3 as well. With 6 and 12 available, the smallest achievable cap for a legal infinite continuation is:
```
new letters allowed      least cap    all minimizing additions
1                           78       {78}
2                           30       {18,30}
3                           22       {14,18,22} or {18,20,22}
```
At the smallest cap 22, a **2048-gap** wheel-periodic tail exists. Its wall merges at 1 after depth two, rises only at depths **3,8,10**, and then remains 1. The retained reheat signature exactly matches the earlier 256-gap witness, despite the larger wheel and alphabet. This is a wheel-compatible synthetic tape, not a consecutive-prime construction.

## Exact graph proof of the alphabet cutoffs

Divide each even step by two, so the wheel is modulo M=3·5·7·11·13=15015 and the old increments are 3 and 6. Keep residues coprime to M, and take all legal marked starts: residues immediately after a step of normalized length 2 followed by length 3. There are 960 different such states. For a proposed alphabet, a continuation exists iff the reachable directed graph has a directed cycle. The replay grows reachable vertices, then repeatedly removes in-degree-zero vertices; any vertices remaining witness a cycle. All steps are positive when lifted back to the integers. Thus failing this test rules out *every* legal continuation of the named collar.

The absolute cap lower bound is also visible without the graph: the allowed residues 2777 and 2788 bracket ten forbidden sites, with divisor labels (3,7,5,3,13,11,3,5,7,3) in order. Every smaller step ceiling fails to cross a periodic translate. More generally, if any even letters are allowed, the sharp cap is twice the largest successive allowed-residue gap. An upper witness simply visits all allowed sites in order after a legal collar. The same elementary wheel scan gives absolute caps **26** with prime 17 added and **34** with prime 19 also added, with witnessing normalized intervals [19051,19064] and [2394884,2394901]. These are unrestricted-letter caps, not sparse-alphabet tradeoffs at those larger wheels.

## One exact minimal-length dyadic tape

Use raw start residue 23 and alphabet {6,12,14,18,22}. A time-layered predecessor table finds a 2048-gap word beginning with 6 and returning to 23. Its sum is 30030, and its respective counts of those five gaps are 356,427,300,665,300. For any prime in the wheel, indefinite repetition of a gap word must translate by zero mod that prime, or repetition would land on every residue including zero. Since the total gap is also even, any nonempty infinitely repeated word has sum at least 30030. At cap 22 the shortest candidate dyadic length is therefore 2048, attained here.

Use half-gaps h in a cyclic row, the named seam a initially 4 and the odd wall w. One simultaneous step is h'_(j)=|h_j−h_(j+1)|, a'=|a−2h_0|, w'=|w−a|. The replay keeps all four original wall starts and verifies the entire first 2048 time steps. At the end h is identically zero, a=2, and the wall is 1. This proves permanence, not merely a finite string of safe outputs.

The [prime-ending circulation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) motivates keeping both graph reachability and its cyclic witness; the [positive movable pulse](https://github.com/eliottcassidy2000/math/blob/25d402a4f4dc1e617454d4a47705d17b9f8df509/research/gilbreath-single-positive-pulse-wall-clock-and-dyadic-period-test.md) motivates checking the observed reheat addresses separately from wheel legality; the [exact two-stage wall reset](https://github.com/eliottcassidy2000/math/blob/58b5d9eed8a881e315679f3b420101df2e7156d3/research/gilbreath-cap-eight-ordered-two-reset-and-wall-machine.md) supplies the distinction between merging and remaining at height 1. None of these criteria imposes primality or consecutiveness.

## Replay
```js
const M=15015,P=[3,5,7,11,13];
const ok=Uint8Array.from({length:M},(_,x)=>P.every(p=>x%p));
const starts=[];for(let x=0;x<M;x++)
 if(ok[x]&&ok[(x+M-2)%M]&&ok[(x+3)%M])starts.push((x+3)%M);
if(starts.length!==960)throw Error("starts");
function lives(A){
 const seen=new Uint8Array(M),Q=new Int32Array(M),indg=new Int16Array(M);
 let L=0;
 for(const x of starts){seen[x]=1;Q[L++]=x;}
 for(let i=0;i<L;i++)for(const a of A){
  const v=(Q[i]+a)%M;
  if(ok[v]){indg[v]++;if(!seen[v]){seen[v]=1;Q[L++]=v;}}
 }
 let k=0;for(let i=0;i<L;i++)if(!indg[Q[i]])Q[k++]=Q[i];
 for(let i=0;i<k;i++)for(const a of A){
  const v=(Q[i]+a)%M;if(ok[v]&&seen[v]&&--indg[v]===0)Q[k++]=v;
 }
 return k<L;
}
function minimizers(n,C){
 const s=[],A=[3,6];
 function f(i,h){
  if(!h){if(lives(A))s.push(A.slice(2).map(x=>2*x));return}
  for(let j=i;j<=C;j++)if(j!==3&&j!==6){A.push(j);f(j+1,h-1);A.pop();}
 }
 f(1,n);return s;
}
if(JSON.stringify([[1,39],[2,15],[3,11]].map(z=>minimizers(...z)))
 !=="[[[78]],[[18,30]],[[14,18,22],[18,20,22]]]")throw Error("alphabet");

const N=2048,s=23*(M+1)/2%M,A=[3,6,7,9,11];
const Q=new Int16Array((N+1)*M).fill(-1);
let cur=[(s+3)%M];Q[M+cur[0]]=s;
for(let t=2;t<=N;t++){
 const nxt=[];
 for(const x of cur)for(const d of A){const v=(x+d)%M;
  if(ok[v]&&Q[t*M+v]<0){Q[t*M+v]=x;nxt.push(v);}
 }
 cur=nxt;
}
let u=s,W=[];
for(let t=N;t>=1;t--){
 const z=Q[t*M+u];if(z<0)throw Error("closed word");
 W.push((u-z+M)%M);u=z;
}
W.reverse();
if(u!==s||W[0]!==3||W.reduce((a,b)=>a+b,0)!==M||
 A.map(a=>W.filter(b=>b===a).length).join()!=="356,427,300,665,300")
 throw Error("word data");
let h=W,a=4,w=[1,3,5,7],hot=[];
for(let t=0;t<N;t++){
 w=w.map(x=>Math.abs(x-a));
 if(t>=1){if(w.some(x=>x!==1&&x!==3))throw Error("wall");
  if(w[0]===3)hot.push(t+1);}
 a=Math.abs(a-2*h[0]);h=h.map((x,j)=>Math.abs(x-h[(j+1)%N]));
}
if(hot.join()!=="3,8,10"||a!==2||w.some(x=>x!==1)||h.some(Boolean))throw Error("reset");
```
