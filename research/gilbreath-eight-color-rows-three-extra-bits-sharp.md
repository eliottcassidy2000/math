# Eight Gilbreath color rows and three isolated bits suffice

On the 8,192-half-gap panel, the fixed [eight wheel predicates](https://github.com/eliottcassidy2000/math/blob/6748db4c16741b4113446ddaf160da9c78d3d485/research/heraclitus-gilbreath-five-more-cuts-eight-tests-fifteen-rows.md) now certify the entire wall and the depth-83 binary reset with either:

| Full off-wall rows supplied | Extra measured bits: (row, zero-based column, value place) |
| ---: | --- |
| 8 | (10, 8, 2's), (11, 11, 2's), (13, 15, 4's) |
| 9 | (13, 15, 2's) |

The source residues mod 8, initial prime 3 and common cap 36 are still supplied. Neither bank measures any wall value, exact gap or extra prime anchor. The bits are coordinates of ordinary mod-8 residues, not pooled XOR reports. The extras are **optimal within rows above the base through row 13** for this fixed wheel bank. Neither statement applies to a different bank of divisibility tests or to the infinite prime tape.

This extends [the eight-test, thirteen-row reset](https://github.com/eliottcassidy2000/math/blob/dca50c63cf336d55362fcca71c92c674c5b67464/research/gilbreath-eight-tests-thirteen-rows-binary-reset.md), the [one-bit row-13 repair](https://github.com/eliottcassidy2000/abstract-structures/blob/922f84582a713795b392ac46e2cfabfaae7423d2/abstract-concepts/gilbreath-nine-wheel-predicates-thirteen-rows-full-binary-reset.md), and the [ten-row rectangular frontier](https://github.com/eliottcassidy2000/math/blob/ea2d68f24594440a468919dbf6eb7ffc05a51816/research/gilbreath-ten-color-rows-sharp-wheel-reset-frontier.md). The extra bits act on the startup only: the wheel-free bulk scan already certifies every off-wall row-83 entry with just the eight base rows and no isolated extras.

## Why the count is sharp

For each failed proposed startup bank, retain an actual incompatible right-diagonal history and its physical difference bits from the measured pad. Choose a minimum hitting set of the collected masks and rerun the wall test; repeat until the mask lower bound matches the successful schedule. The replay below validates 28 bad tapes for the eight-row lower bound and six for the nine-row lower bound. Every tape agrees with all its base inputs, passes the eight wheel checks, fails a wall height and ends with exactly the true right diagonal through depth 13. Thus splicing the original suffix preserves every later admissible observation, including any extra bit selected after the prefix. No pair hits all 28 masks in the eight-row case, whereas the displayed triple works for the entire input. For nine rows at least one bit is necessary and the displayed bit works.

The startup scan ends at append 84 and checks every leading height through depth 83. The separate bulk scan checks every other entry in that row. Once the whole row is binary every subsequent absolute difference is XOR, so the rest of the finite wall follows.

```js
console.log((()=>{
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}

const N=8192;let H=13,D=83,extra=new Map(),actual=primePanel();
const bank=new Map([[5,[3]],[7,[3]],[8,[5,7]],[10,[3]],[12,[3,5]],[13,[3]]]);
function step(old,u,limit){
 const d=[u];
 for(let i=0;i<Math.min(old.length,limit);i++)d.push(Math.abs(d[i]-old[i]));
 return d;
}
function scan(K,screen){
 let data=[], live=[{d:[],mark:3,bad:false}], peak=1, off=0;
 for(let n=1;n<=K;n++){
  data=step(data,actual[n-1],13);const next=new Map();
  for(const {d,mark,bad} of live)for(let u=(data[0]&7)||8;u<=36;u+=8){
   const p=mark+2*u;
   if(screen&&bank.get(n)?.some(q=>p!==q&&p%q===0))continue;
   const f=step(d,u,D);
   if(f.some((x,j)=>j>0&&j<=H&&n!==j+1&&((x-data[j])&7)))continue;
   if(extra.get(n)?.some(([j,b])=>(f[j]^data[j])&(1<<b)))continue;
   const danger=screen&&(bad||f.at(-1)>1);
   if(n>D+1)off=Math.max(off,f[D]);
   const phase=screen&&n<13?(p<=7?p:8+p%105):0;
   const key=String.fromCharCode(...f)+"|"+phase+"|"+Number(danger);
   if(!next.has(key))next.set(key,{d:f,mark:phase?p:0,bad:danger});
  }
  live=[...next.values()];if(!live.length)throw Error("empty frontier");
  peak=Math.max(peak,live.length);
 }
 return {bad:live.filter(s=>s.bad).length,peak,off};
}

const ans=[];
for(const [h,reads] of [[8,[[19,10,1],[23,11,1],[29,13,2]]],[9,[[29,13,1]]]]) {
 H=h;D=83;extra=new Map(reads.map(([n,j,b])=>[n,[[j,b]]]));
 const early=scan(84,true);extra=new Map();
 const bulk=scan(N,false);
 if(early.bad||bulk.off!==1)throw Error(JSON.stringify({h,early,bulk}));
 ans.push({h,early,bulk});
}

function obstructionMasks(h,words){
 const masks=[];for(const tape of words){
  let d=[],a=[],p=3,bad=false,m=0n;
  for(let k=0;k<tape.length;k++){
   const n=k+1,u=tape[k];p+=2*u;
   if(u<1||u>36||((u^actual[k])&7)||bank.get(n)?.some(q=>p!==q&&p%q===0))throw Error("input violation");
   d=step(d,u,83);a=step(a,actual[k],13);
   if(d.at(-1)>1)bad=true;
   for(let j=1;j<a.length;j++)if(n!==j+1){
    const dif=(d[j]^a[j])&7;
    if(j<=h&&dif)throw Error("base color");
    if(j>h)m|=BigInt(dif)<<BigInt(3*(13-h)*n+3*(j-h-1));
   }
  }
  if(!bad||!m||!a.every((x,j)=>x===d[j]))throw Error("missing splice");
  masks.push(m);
 }return masks;
}
function admits(masks,budget,chosen=0n){
 const m=masks.find(a=>!(a&chosen));if(m===undefined)return true;
 if(budget===0)return false;
 for(let s=m;s;s&=s-1n)if(admits(masks,budget-1,chosen|(s&-s)))return true;
 return false;
}
const witnesses=[[9,[[1,1,10,1,18,9,18,27,1,27,18,9,18,27,27,9,27,18,9,27,18,27,36,18,9,18,9,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,9,34,25,26,27,1,27,18,9,18,27,27,9,27,18,9,27,18,27,36,18,9,18,9,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,18,1,34,25,26,27,1,27,18,9,18,27,27,9,27,18,9,27,18,27,36,18,9,18,9,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,26,9,18,9,18,27,1,27,18,9,18,27,27,9,27,18,9,27,18,27,36,18,9,18,9,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,34,17,26,25,26,27,9,27,18,9,18,27,27,9,27,18,9,27,18,27,36,18,9,18,9,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,9,18,9,18,9,18,27,9,27,18,9,18,27,27,9,27,18,9,27,18,27,36,18,9,18,9,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2]]],[8,[[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,1,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,1,35,18,1,35,18,27,36,10,9,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,1,35,18,9,35,26,35,36,18,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,1,35,18,9,35,26,35,36,18,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,27,18,9,35,26,35,36,10,1,10,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,26,17,26,35,35,17,35,26,17,35,26,35,36,18,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,27,18,9,27,18,27,36,26,17,26,17,26,31,18,19,9,29,1,19,27,10,19,19,9,29,1,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,27,18,9,27,18,27,36,18,9,18,9,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,35,18,1,27,10,27,36,10,9,26,1,10,31,18,19,9,29,1,19,27,10,19,19,9,29,1,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,1,35,18,1,35,26,27,36,18,9,10,1,2,7,2,3,1,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,1,35,18,1,35,18,27,36,18,17,26,1,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,9,18,27,1,27,18,9,18,27,19,9,19,10,1,11,2,11,20,10,1,10,1,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,1,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,9,18,27,1,35,26,17,26,35,35,17,35,26,17,35,26,35,36,18,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,17,26,35,1,27,18,9,18,27,27,9,27,18,9,27,18,27,28,10,1,10,9,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,35,18,1,27,18,35,36,10,1,2,1,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,9,18,27,1,27,18,9,18,27,27,9,27,18,9,27,18,27,36,18,9,18,9,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,9,10,1,18,27,1,35,26,9,18,35,35,9,27,18,9,35,26,35,36,10,1,10,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,9,34,25,26,27,1,27,18,9,18,27,27,9,27,18,9,27,18,27,36,18,9,18,9,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,9,34,25,26,27,1,27,18,9,18,27,27,9,27,18,1,35,18,27,28,10,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,17,26,35,1,35,18,1,18,35,35,9,35,18,1,27,18,35,36,10,1,2,1,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,17,26,35,1,27,18,9,18,27,27,9,27,18,9,27,18,27,36,18,9,18,9,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,9,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,9,35,18,1,27,10,27,36,10,9,26,1,10,31,18,19,9,29,1,19,27,10,19,19,9,29,1,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,9,18,27,1,27,18,9,18,27,27,9,27,18,1,35,18,27,28,10,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,35,18,1,35,18,27,36,10,9,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,34,17,26,25,26,27,9,27,18,9,18,27,27,9,27,18,1,35,18,27,28,10,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,17,26,35,1,35,18,1,18,35,35,9,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2]]]];
for(const [h,tapes] of witnesses){
 const m=obstructionMasks(h,tapes);
 if(admits(m,h===8?2:0))throw Error("insufficient witness family");
}

return ans;
})());
```
