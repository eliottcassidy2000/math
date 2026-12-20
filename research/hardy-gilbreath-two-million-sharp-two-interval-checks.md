# Two modular interval checks certify the actual two-million-gap row 161

With the same ten baseline tests and coarse observations in [Shannon's exact six-pair theorem](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md), the actual integer row 161 at 2,097,152 half-gaps requires only **two interval checks**, not four exact named heights. This is sharp even if the queries return exact sums and may be adaptive. It answers the two-million-gap question in [the 47-wheel interval note](https://github.com/eliottcassidy2000/abstract-structures/blob/5992c9c6f47578735bb88926556356f77d0db37f/abstract-concepts/gilbreath-wheel47-sharp-three-interval-checks.md). It uses the larger fixture's ten prime tests, not all tests of a new wheel. There is no supplied final or checkpoint prime; the added observations are the two interval-sum equality bits.

## Two checks and why they suffice

For each interval below ask whether its sum of half-gaps is **1 mod 3**, and certify if both answers are yes:

```
[1094424, 1319943)
[1319933, 1319945)
```

Call the four cuts A=1094424, B=1319933, C=1319943 and D=1319945. The actual prime positions there are 17,051,981; 20,831,141; 20,831,323; 20,831,557. These give observed half-gap sums 1,889,671 and 208 respectively. In all reachable and co-reachable wheel paths, the half-displacements from the actual cut at A or B are in {0,−2}; at C or D they are in {0,+2}. Thus a query from one negative cut to one positive cut has difference in {0,2,4}. It agrees mod 3 precisely when both cut displacements vanish.

The cuts are in three independent sections. The full half-displacement path lists (including their zero endpoints) are as follows:
```
[1094423,1094425]: [0,-2,0], [0,0,0]
[1319932,1319936]: [0,-2,-2,-2,0], [0,-2,-2,0,0], [0,-2,0,0,0], [0,0,0,0,0]
[1319942,1319947]: [0,0,0,0,0,0], [0,0,0,2,0,0], [0,0,0,2,2,0],
                  [0,2,0,0,0,0], [0,2,0,2,0,0], [0,2,0,2,2,0],
                  [0,2,2,2,0,0], [0,2,2,2,2,0].
```
The two checks force all four cut displacements to vanish. In the third section, C and D suffice jointly; in each of the first two, one vanishing cut suffices. Thus all three section paths are actual. This pins more than a vertex cover of the six forbidden pairs. By the six-pair extraction, any compatible tape fixing those sections has the actual binary row. Other sections are not being read.

## Lower bound and the fixed one-erasure budget

Consider the four reported bad alternatives supported on (1094423,1094424), (1319932,1319935), (1319942,1319943), and (1319944,1319945), respectively. Their nonzero displaced cut supports are pairwise disjoint: {A}, [1319933,1319935], {C}, and {D}. A single interval sum, even exact, looks at only two cuts and cannot distinguish the actual tape from all four witnesses. This lower bound holds on the actual answer path of any adaptive strategy.

If a **fixed** bank must tolerate one erased answer, four checks are necessary: each of those four witnesses must be detected twice, and each interval detects at most two. Four also suffice: query all four negative-to-positive intervals {A,B} × {C,D}. Deleting any one query still forces all four cuts to agree. Every one of these four actual sums has residue 1. Adaptive acquisition can do better, as below.

## Feedback with one erased interval answer: three attempts, no interval repeated

Ask A–C first. If this answer is erased, ask A–D and B–C, which jointly enforce all four cut equalities. If A–C answers yes, ask B–D. If the latter is erased, use the distinct interval **[1319934,1319945)** (call its left cut B′). Its actual half-gap sum is 205≡1 mod 3, and B′ still has half-displacement in {0,−2}. Thus A–C and B′–D pin A,C,D and B′. Unlike B, B′ allows one other path in the middle section, [0,−2,0,0,0]. That path changes only raw sites 1319932 and 1319933; it does not contain the forbidden pair (1319932,1319935). The other two active sections are already actual and no other section carries a bad pair. Hence this fallback also certifies the target. Branches with a received no do not claim the actual tape is certified.

Two attempts cannot suffice against one allowed erasure: erase the first, leaving at most one exact interval, which cannot distinguish the four single-pair witnesses. So the one-erasure optimum is **3 adaptive attempts versus 4 fixed**, with no physically repeated interval. The objective is certification on the actual transcript, not identifying every alternative row or tolerating a silently wrong bit.

## Replay

The following code rebuilds the full wheel and the three independent section path lists. It uses the exact tape only to obtain the input colors and to report the four *actual* comparison residues. The query certificate itself only asks for the two yes answers.

```js
const N=2097152,Q=[3,5,13,43,47,67,193,761,1223,1409],P=[], sieve=new Uint8Array(36000001);
for(let p=2;p<sieve.length&&P.length<N+2;p++)if(!sieve[p]){P.push(p);for(let j=p*p;j<sieve.length;j+=p)sieve[j]=1}P.shift();if(P.length!==N+1||P.at(-1)!==34136077)throw Error("fixture");
const raw=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
const lo=raw.map(x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1));
const top=3+2*lo.reduce((a,x)=>a+x+2*(x>=3),0),M=new Uint8Array(top+1).fill(1);for(let p of Q)for(let i=p+p;i<=top;i+=p)M[i]=0;
const L=[Int32Array.of(0)],base=new Int32Array(N+1);base[0]=3;
for(let t=0;t<N;t++){const b=base[t+1]=base[t]+2*lo[t],a=[];
 for(const k of L[t]){if(a.at(-1)!==k&&M[b+4*k])a.push(k);if(lo[t]>=3&&M[b+4*(k+1)])a.push(k+1);}
 if(!a.length)throw Error(t);L.push(Int32Array.from(a));}
for(let t=N-1;t>=0;t--){const a=L[t+1],x=lo[t]>=3;L[t]=L[t].filter(k=>a.includes(k)||x&&a.includes(k+1));}
if(L[N].length!==1)throw Error("end nonunique");
const result=[];
for(const i of [1094423,1319932,1319942,1319944,1319945,1319946]){
 let a=i,b=i+1;while(L[a].length!==1)a--;while(L[b].length!==1)b++;
 if(result.some(q=>q.a===a&&q.b===b))continue;
 const opts=[],seq=[0],zs=[];function go(t,k){if(t===b){opts.push(seq.slice());zs.push(seq.map((x,i)=>P[a+i]+2*x));return;}
 for(let e=0;e<2;e++)if((!e||lo[t]>=3)&&L[t+1].includes(k+e)){seq.push((base[t+1]+4*(k+e)-P[t+1])/2);go(t+1,k+e);seq.pop();}}
 if(base[a]+4*L[a][0]!==P[a])throw Error("start mismatch");go(a,L[a][0]);result.push({a,b,opts,zs});
}
for(const cuts of [[1094424,1319943],[1319933,1319945],[1094424,1319945],[1319933,1319943]]) {
 if((P[cuts[1]]-P[cuts[0]])/2%3!==1)throw Error(cuts);
}
const [a,b,c]=result;
if(result.length!==3||String([a.opts.length,b.opts.length,c.opts.length])!=="2,4,8")throw Error("section counts");
let good=0;
for(const A of a.opts)for(const B of b.opts)for(const C of c.opts)
 if((C[1]-A[1])%3===0&&(C[3]-B[1])%3===0){
   if([...A,...B,...C].some(Boolean))throw Error("bad passing path");good++;
 }
if(good!==1)throw Error(good);
console.log({result,good});

```
