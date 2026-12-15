# Wheel three has exactly two endpoint channels after eight steps

The [weighted endpoint collar replay](https://github.com/eliottcassidy2000/each-problem/blob/986eaeafc2fa54fc5cdd091bce55b920234df6b8/gilbreath/wheel-weighted-endpoint-collars-sharp-all-lengths.md) finds that the mod-3 wheel never splits as one entrance charge plus one exit charge. It does split as the minimum of **two** such sums, after retaining one additional clock bit. The onset is exactly **8 steps**, uniformly in entrance phase and in all labels, even if zero labels are allowed at endpoints. A zero arrival costs one; the initial state is not charged.

Lift the phase from mod 3 to mod 6. There are 54 vertices (phase, gap, label). For j=0,1 choose anchors A_0=(0,0,1), A_1=(3,0,1). Let D be the all-pairs shortest defect cost on this graph, with no fixed path length. If n≥8 and the source x and target y have phase difference n mod 6, the exact cost of length n is
```
min{ D(x,A_0)+D(A_0,y), D(x,A_1)+D(A_1,y) }.
```
Although an unrestricted shortest route can have the wrong length, the phase lift enforces the right congruence, and the exact onset below checks when this suffices everywhere.

## Why there are two channels

Modulo the original phase 3, the only directed clean cycle is
```
(0,0,1) → (1,1,2) → (2,0,2) → (0,0,2) → (1,2,1) → (2,0,1) → (0,0,1).
```
In the phase-6 graph it becomes two disjoint six-cycles, interchanged by phase translation 3. Within one cycle the anchor can be visited at zero cost; one may add any multiple of six steps there. No zero-cost path joins the cycles: otherwise phase translation gives the reverse path, contradicting their distinct zero-cost strongly connected components. In every fixed phase matrix the two cycle vertices on the input side and the two cycle vertices on the output side therefore give a 2×2 submatrix with matched entries zero and mismatched entries positive, so one additive channel cannot suffice. At entrance phase 0 and length 9, the submatrix in ascending label order is [[2,0],[0,2]].

## Sharp finite proof of the infinite onset
```js
const mod=x=>(x%3+3)%3,id=(c,g,l)=>9*c+3*g+l;
const F=Array.from({length:54},(_,i)=>Array.from({length:54},(_,j)=>i===j?0:300));
const E=F.map((_,i)=>[-1,1].map(s=>{
 const c=Math.floor(i/9),g=Math.floor(i/3)%3,l=i%3;
 const v=mod(g+s*(c+1)),t=mod(l+v),j=id((c+1)%6,v,t),w=+(t===0);
 F[i][j]=Math.min(F[i][j],w);return [j,w];
}));
for(let k=0;k<54;k++)for(let i=0;i<54;i++)for(let j=0;j<54;j++)
 F[i][j]=Math.min(F[i][j],F[i][k]+F[k][j]);
const A=[1,28],cost=(i,j)=>Math.min(...A.map(k=>F[i][k]+F[k][j]));
const cycles=A.map(i=>F[i].map((_,j)=>j).filter(j=>F[i][j]===0&&F[j][i]===0));
if(cycles.some(x=>x.length!==6)||cycles[0].some(x=>cycles[1].includes(x)))
 throw Error("zero cycles");
for(let i=0;i<54;i++)if(!cycles.flat().includes(i)&&E[i].some(([j,w])=>!w&&F[j][i]===0))
 throw Error("other zero cycle");
let witness=false;
for(let sx=0;sx<54;sx++){
 let v=Array(54).fill(300);v[sx]=0;
 for(let n=1;n<=14;n++){
  const a=Array(54).fill(300);
  for(let i=0;i<54;i++)for(const[j,w]of E[i])a[j]=Math.min(a[j],v[i]+w);
  v=a;
  const y=(Math.floor(sx/9)+n)%6*9;
  for(let j=y;j<y+9;j++){
   if(n>=8&&v[j]!==cost(sx,j))throw Error([n,sx,j]);
   if(n===7&&sx===19&&j===29&&v[j]===3&&cost(sx,j)===2)witness=true;
  }
 }
}
if(!witness||String([1,2].map(s=>[28,29].map(t=>cost(s,t))))!=="2,0,0,2")
 throw Error("sharpness");
```
The replay compares n=8 through 14 on every named state. In particular length 8 equals length 14 entrywise in the same lifted phases, and applying any further transition to equal cost vectors preserves equality. Since the proposed formula also depends only on the lifted phase, the proof extends to every n≥8. Length 7 has a literal counterexample at source (2,0,1), target (3,0,2): true cost 3, channel formula 2. This explains the alternating return in the earlier wheel-three replay without claiming an actual prime-gap construction.
