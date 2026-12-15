# Eight is the first edge distance to break the binary d+1 spike budget

The [all-depth binary certificate through edge distance seven](https://github.com/eliottcassidy2000/math/blob/71ce3efb592928001bb9f5b11ce7058f73e9659a/research/gilbreath-single-spike-seven-edge-binary-certificate.md) is sharp in edge distance. At edge distance eight, the first depth at which the uniform d+1 budget fails is **24**. At that depth the exact uniform budget for binary backgrounds at distance at most eight is **29** times the background range. This does not give an all-depth bound at distance eight.

Use range one, index the top row starting at zero, and add H at index eight of the background
```
0000000001000000000000011
```
There are 25 entries. The formal large-spike apex at depth 24 is H−29. Actual folds at H=25,26,27,28 give respectively 4,3,2,1, not the affine values. This is a literal binary input, not just an abstract neighbor word.

## Exact finite upper bound

Reflect to put the spike eight or fewer sites from the left. As in the previous certificate, number the columns leftwards from its rightmost live boundary and write a formal value as s(H+r_t)+e_j, with s the Lucas bit 1_{j & t=j}. The boundary intercept is r_0−Σ h_t, with r_0≥0 and the outside neighbor h_t binary. At unequal slopes the relative update subtracts the flat parent from the live parent and adds h_t; equal slopes take the absolute difference. Allowing every binary word h can only enlarge the search. A fixed relative state e need retain only its least δ=t−Σ h_t, since the transitions of e ignore δ and the next deficit grows by 1−h_t. The negative of a live intercept, minus time t, is at most −δ−e_j. A deficit bound on all live cells certifies the affine chart by induction on the absolute-value branches.

The relaxed state counts at depths 8, 16, 24 are 4742, 7680, 12246. The largest debt minus its time index is at most 1 through depth 23 and exactly 5 at depth 24. Thus no example at smaller depth can defeat d+1, and H≥29 suffices at depth 24. The literal example attains the upper bound, proving exactness rather than just an adversarial lower estimate.

## Replay

```js
const k=8, states0=new Map();
for(let w=0;w<1<<k;w++)
 states0.set(Array.from({length:k},(_,j)=>(w>>j)&1).join(","),0);
let states=states0, max=0, firstBad=0; const sizes=[];
for(let t=0;t<24;t++){
 const next=new Map();
 for(const [key,d] of states){
  const e=[0,...key.split(",").map(Number)];
  for(const h of [0,1]){
   const v=e.slice(), dd=d+1-h;
   for(let j=1;j<=k;j++){
    const a=(j&t)===j, b=((j-1)&t)===(j-1);
    v[j]=a===b?Math.abs(e[j]-e[j-1]):(a?1:-1)*(e[j]-e[j-1])+h;
    if((j&(t+1))===j){
     const loss=-dd-v[j];
     if(loss>1&&!firstBad)firstBad=t+1;
     max=Math.max(max,loss);
    }
   }
   const p=v.slice(1).join(",");
   if(dd<(next.get(p)??Infinity))next.set(p,dd);
  }
 }
 states=next;
 if((t+1)%8===0)sizes.push(states.size);
}
const bits=[..."0000000001000000000000011"].map(Number);
if(bits.length!==25||firstBad!==24||max!==5||String(sizes)!=="4742,7680,12246")throw Error("DP");
let a=bits.map((b,i)=>[+(i===8),b]);
while(a.length>1)a=a.slice(1).map(([s,b],i)=>{
 const [r,c]=a[i];return r===s?[0,Math.abs(c-b)]:[1,r?c-b:b-c];
});
if(String(a[0])!=="1,-29")throw Error("literal witness");
console.log({sizes,firstBad,max,apex:a[0]});
```

One way to translate the relaxed witness into a literal word is to invert the outside h trace by the binary Pascal transform, an involution over F₂. The only right-hand input bits relevant to the depth-24 apex are its first sixteen. The phenomenon concerns a perturbed binary tape, not unperturbed prime gaps.
