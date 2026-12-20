# Complete six-cut interval fault table at row 161

On the two-million-gap fixture with ten inherited primes, mark A,B1,B2,B3,C,D at (1094424,1319933,1319934,1319935,1319943,1319945). No interval is repeated. The task is accepting the true tape and rejecting every completion with a nonbinary row 161. Other correct tapes need not be accepted.

The six marks have 32 possible displacement vectors, in units of two half-gaps. The shared-variable replay identifies 26 permitting a bad completion and six forcing the desired row. In particular if A=0 and B=(-1,0,0), both C and D can have either shift without a bad completion. The only other benign nonzero vector is (0,−1,−1,0,0,0). Thus the exact bad-projection table is smaller than the product of otherwise plausible witnesses.

| Wrong | Erased | Sharp adaptive budget |
|---:|---:|---:|
| 0 | 0 | 2 |
| 0 | 1 | 3 |
| 0 | 2 | 5 |
| 0 | 3 | 6 |
| 0 | 4 | 7 |
| 1 | 0 | 5 |
| 1 | 1 | 7 |
| 1 | 2 | 8 |
| 2 | 0 | 9 |

| Distance demand 2t+e+1 | Sharp fixed budget | Number of optimum fixed banks |
|---:|---:|---:|
| 1 | 2 | 6 |
| 2 | 4 | 21 |
| 3 | 6 | 22 |
| 4 | 9 | 25 |
| 5 | 12 | 1 |

Demand six or more is impossible on these six cuts: only five intervals distinguish the pure A-witness from the true tape, and the two fault budgets can cover all of those differences on a single common, consistent transcript. The conclusion is restricted to these named cuts. [Hadamard's seven-cut analysis](https://github.com/eliottcassidy2000/math/blob/1e39fcc500f8b2ae16694775a2b9574b139239b6/research/gilbreath-two-million-seven-cut-adaptive-mixed-faults.md) independently gives several of the values; the exact six-cut projection shows the seventh cut is unnecessary for them.

## Exact projection

Use the initial graph and diagram routines from [Shannon's nine-wheel stream](https://github.com/eliottcassidy2000/math/blob/84a84b3705543626cb8f8a0f6fed2fbccd4742ce/research/shannon-gilbreath-streaming-nine-wheel-renewal-million-gaps-158.md), with his [two-million support extraction's](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md) ten primes. Replace the streamer from declaration of prev with the following block. The wheel restricts A and every B to 0 or −1, C,D to 0 or +1. The actual last two half-gaps between the B marks are lower band members, hence the B triple is nondecreasing. Those possibilities give the 32 displayed candidate vectors. Every vector has at least one option per wheel block after cut conditioning, proving attainability. All other cones were proved binary by the baseline run.
```js
const states=[[0,0,0,0,0,0],[-1,-1,-1,-1,0,0],[-1,-1,-1,-1,0,1],[-1,-1,-1,-1,1,0],[-1,-1,-1,-1,1,1],[-1,-1,-1,0,0,0],[-1,-1,-1,0,0,1],[-1,-1,-1,0,1,0],[-1,-1,-1,0,1,1],[-1,-1,0,0,0,0],[-1,-1,0,0,0,1],[-1,-1,0,0,1,0],[-1,-1,0,0,1,1],[-1,0,0,0,0,0],[-1,0,0,0,0,1],[-1,0,0,0,1,0],[-1,0,0,0,1,1],[0,-1,-1,-1,0,0],[0,-1,-1,-1,0,1],[0,-1,-1,-1,1,0],[0,-1,-1,-1,1,1],[0,-1,-1,0,0,0],[0,-1,-1,0,0,1],[0,-1,-1,0,1,0],[0,-1,-1,0,1,1],[0,-1,0,0,0,0],[0,-1,0,0,0,1],[0,-1,0,0,1,0],[0,-1,0,0,1,1],[0,0,0,0,0,1],[0,0,0,0,1,0],[0,0,0,0,1,1]];
const cuts=[1094424,1319933,1319934,1319935,1319943,1319945];
const cells=[1094274,1094275,1319782,1319783,1319790,1319791,1319814,1319815,1319818,1319822,1319823,1319846,1319847,1319850,1319851,1319854,1319855];
const root=cells.map(j=>{const a=Uint32Array.from({length:162},(_,i)=>source(j+i));for(let t=0;t<161;t++)for(let i=0;i<161-t;i++)a[i]=apply(a[i],a[i+1]);return a[0];});
let look=cuts.map(t=>{let v=owner[t-1],b=blocks[v];if(!b||t===b.b)throw Error("cut should be in active block");return {v,delta:b.opts.map(x=>{let h=0;for(let i=b.a;i<t;i++)h+=x[i-b.a]-raw[i];return h/2;})};});
let ans=[];for(let S of states){
 const valid=new Map();for(let c=0;c<cuts.length;c++){const {v,delta}=look[c],a=valid.get(v)??delta.map(()=>true);valid.set(v,a.map((f,i)=>f&&delta[i]===S[c]));}
 if([...valid.values()].some(row=>!row.some(Boolean)))throw Error("Impossible pattern.");
 const memo=new Map();function vals(id){if(id<256)return id;const old=memo.get(id);if(old!==undefined)return old;const [v,c]=nodes[id],a=valid.get(v);const z=Math.max(...c.filter((_,i)=>!a||a[i]).map(vals));memo.set(id,z);return z;}
 ans.push(root.map(vals));
}

if(JSON.stringify(ans.map(v=>Math.max(...v)))!==JSON.stringify([1,4,8,8,8,2,7,8,8,2,2,2,2,2,7,8,8,4,8,8,8,1,7,8,8,1,1,1,1,7,8,8]))throw Error("projected maxima");
return ans;
```

## Exact budgets

With a fixed bank the minimum Hamming distance to a bad transcript must be at least 2t+e+1. With feedback keep the set C[j] of hypotheses consistent with exactly j lies so far. The only states required are the actual mark and the bad projected marks. Check all remaining interval choices, both replies, and the erasure callback:
```js
const Q=[[0,1,536862720],[0,2,33553920],[0,3,2097120],[0,4,-644218882],[0,5,-1252655106],[1,2,503324160],[1,3,534781920],[1,4,-536895490],[1,5,-1073782786],[2,3,31457760],[2,4,-637560322],[2,5,-1241557506],[3,4,-643851874],[3,5,-1252043426],[4,5,1825361100]],exact=-505413633;
function possible(t,e,d){
 const memo=new Map();
 function f(C,M,r,h){
  const w=C.reduce((a,b)=>a|b,0);
  if(!(w&1)||w===1)return true;
  if(!r)return false;
  const k=[...C,M,r,h].join();if(memo.has(k))return memo.get(k);
  function branch(q){return C.map((a,j)=>(a&~q)|(j?C[j-1]&q:0));}
  for(let i=0;i<Q.length;i++)if(!(M>>i&1)){
   const q=Q[i][2],n=M|1<<i;
   if(f(branch(q),n,r-1,h)&&f(branch(~q),n,r-1,h)&&(!h||f(C,n,r-1,h-1))){
    memo.set(k,true);return true;
   }
  }
  memo.set(k,false);return false;
 }
 return f([exact,...Array(t).fill(0)],0,d,e);
}
for(let [t,e,d] of [[0,0,2],[0,1,3],[0,2,5],[0,3,6],[0,4,7],[1,0,5],[1,1,7],[1,2,8],[2,0,9]])if(!possible(t,e,d)||possible(t,e,d-1))throw Error("adaptive");
const pc=n=>{let k=0;while(n){n&=n-1;k++;}return k;};
const edges=Array.from({length:32},(_,s)=>Q.reduce((r,[a,b,q],i)=>r|((q>>s&1)<<i),0));
for(let [d,want,count] of [[1,2,6],[2,4,21],[3,6,22],[4,9,25],[5,12,1]]){
 let best=16,c=0;
 for(let M=1;M<1<<15;M++){
  const k=pc(M);if(k>best)continue;
  let ok=true;for(let s=1;s<32;s++)if((exact>>s&1)&&pc(M&edges[s])<d){ok=false;break;}
  if(ok){if(k<best){best=k;c=0;}c++;}
 }
 if(best!==want||c!==count)throw Error("fixed");
}
```
