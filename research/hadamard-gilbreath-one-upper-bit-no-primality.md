# One upper-bound bit replaces all primality checks on a finite Gilbreath panel

Keep the 8,192 half-gap inputs starting at 3, positivity, cap 36, source residues mod 8, and the measured off-wall residues mod 8 in rows 1–8. Measure no wall colors, exact gaps or later off-wall colors. Instead of any primality predicates, take **one upper-bound bit: the fifth reconstructed endpoint is below 32**. On this panel that endpoint is 17. The bit and the measured residues do indirectly pin that endpoint; an exact endpoint value is not requested from the measuring device.

The bit forces every wall through depth 83 using just the first **seven** off-wall rows. Independently, eight off-wall rows force the entire off-wall portion of row 83 to be binary, with no arithmetic read. Therefore the complete row 83 is binary, and XOR certifies the remaining finite wall. This improves the number of supplied color rows in the [wheel-test model](https://github.com/eliottcassidy2000/math/blob/ea2d68f24594440a468919dbf6eb7ffc05a51816/research/gilbreath-ten-color-rows-sharp-wheel-reset-frontier.md) by changing the arithmetic oracle; it does not improve the optimum for wheel or primality predicates alone.

## Exact one-sided separation

The [three-site lower bound](https://github.com/eliottcassidy2000/math/blob/7bfc41b13f409dca0dd3beaa6e8e587dee828aab/research/hardy-gilbreath-three-primality-sites-sharp-through-65.md) uses bad tapes that splice into the true *difference diagonal*, but may not splice into the true running mark. Retain that distinction and minimize the earlier marked endpoint among histories that can still fail.

At append n use the right integer diagonal and a flag recording any prior wall value above 1. States agreeing in both registers have exactly the same future choices. Carry the minimum of the additive cost 2u over appended gaps through the named cut only; after that cut the cost freezes. Min-plus merging is exact since no wheel or other arithmetic constraint is in the automaton. At append 84 read the minimum plus 3 over the bad states. With seven measured rows the answer at cut five is **33**, and it remains 33 when the candidates are required to splice into the true diagonal at append 84. Hence the bad states are separated by a coarse threshold rather than an exact-prime identity.

- No single function of an endpoint at cuts 1–4 can certify the panel even with the off-wall colors through depth 83. A bad tape agrees with the actual mark 13 at cut four and splices into the exact depth-83 diagonal at append 84. The first four actual half-gaps (1,1,2,1) are each the minimum positive representative of their supplied residue, so equality of the sum forces all four marks to agree. After splice the true suffix preserves every later supplied color through depth 83. For this lower bound only, use the same model with arbitrary colors through depth 83 (not claims for higher supplied rows).
- With six measured rows, a bad splice agrees with the actual mark 17 at cut five. Thus seven is sharp for startup using that cut even with arbitrarily many later columns in the six supplied rows. This does not exclude a different cut when using six or fewer colors.
- The row-83 reset is the usual independent streaming scan with only eight supplied rows; 9,419 is the maximum state count. It never measures a wall color or the threshold bit.

All assertions concern measured inputs on this finite panel, not the unbounded prime sequence. Marking the cumulative sum is a distinct measurement from asking whether an endpoint is prime.

## Replay (JavaScript)

```js

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=83, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};


function prefix(H,cut,splice) {
 let data=[], states=new Map([["", {d:[],bad:false,cost:0}]]);
 for(let n=1;n<=84;n++){
  data=step(data,actual[n-1]);const next=new Map();
  for(const {d,bad,cost} of states.values())
   for(let u=data[0]%8||8;u<=36;u+=8){
    const f=step(d,u);
    if(f.some((v,j)=>j&&j<=H&&n!==j+1&&((v-data[j])&7)))continue;
    const b=bad||f.at(-1)>1,k=String.fromCharCode(...f)+(b?"!":"");
    const w=cost+(n<=cut?2*u:0);
    if(!next.has(k)||next.get(k).cost>w)next.set(k,{d:f,bad:b,cost:w});
   }
  states=next;
 }
 let answer=Infinity;
 for(const {d,bad,cost} of states.values())
  if(bad&&(!splice||d.every((u,j)=>u===data[j])))answer=Math.min(answer,3+cost);
 return answer;
}
const check=[
 [7,5,false,33],[64,5,false,33],[83,4,true,13],
 [6,5,true,17],[7,5,true,33]
];
for(const [H,cut,s,w] of check){
 const v=prefix(H,cut,s);if(v!==w)throw Error([H,cut,s,v,w]);console.log({H,cut,s,v});
}

function sparse(K,read,pred={},track=false,depth=64){
 let data=[],live=[{d:[],p:3,bad:false}],peak=1,hot=[],bad=0, witness=Array(depth+1).fill(null);
 const last=Math.max(0,...Object.keys(pred).map(Number));
 for(let n=1;n<=K;n++){
 data=step(data,actual[n-1]); const next=new Map(), values=new Set();
 for(const {d,p,bad:old} of live)for(let u=data[0]%8||8;u<=36;u+=8){
 const p2=p+2*u;if(pred[n]?.some(q=>p2!==q&&p2%q===0))continue;
 const f=step(d,u).slice(0,depth+1);
 if(f.some((v,j)=>j&&n!==j+1&&read(n,j)&&((v-data[j])&7)))continue;
 for(let j=0;j<=depth&&j<n-1;j++)if(f[j]>1&&!witness[j])witness[j]=[n,f[j]];
 const bad=track&&(old||(n<=depth+1&&f.at(-1)>1));
 const key=String.fromCharCode(...f)+(n<last?"|"+p2:"")+(bad?"!":"");
 if(!next.has(key))next.set(key,{d:f,p:n<last?p2:0,bad});
 }
 if(values.size)hot.push([n,[...values].sort((a,b)=>a-b),data[depth]]);
 live=[...next.values()];if(!live.length)throw Error("true tape lost");
 peak=Math.max(peak,live.length);
 }
 bad=live.filter(v=>v.bad).length;
 return {peak,hot,bad,witness};
}



const reset=sparse(N,(_n,j)=>j<=8,{},false,83);
if (reset.witness[83] || reset.peak!==9419) throw Error("row 83");
console.log({row83:"binary off wall",peak:reset.peak});
```
