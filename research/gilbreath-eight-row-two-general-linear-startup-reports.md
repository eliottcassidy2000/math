# Exactly two linear startup reports for the eight-row Gilbreath panel

With the fixed eight wheel tests and eight supplied off-wall color rows, **two linear color reports** suffice and one is impossible, even if the report can touch arbitrary off-wall bits in rows 9–13. This reduces the three named raw reports of [the eight-row full-panel certificate](https://github.com/eliottcassidy2000/math/blob/7e684cd4b2cd96d1bf3bb90866d238d0447ea100/research/gilbreath-eight-color-rows-three-extra-bits-sharp.md) by widening the allowed addresses. It uses **nine physical bits**, so this saves transmission, not raw measurements. The supplied source residues, cap 36, and starting prime 3 are unchanged.

| Report | (append, depth, binary bit index; zero-based bit index) |
| --- | --- |
| A | (19, 10, 1) |
| B | XOR of (24, 12, 2), (24, 13, 1), (24, 13, 2), (25, 13, 1), (25, 13, 2), (28, 13, 2), (29, 13, 1), (30, 13, 2) |

The report check clears the wall through depth 83. The previously verified bulk reset at row 83 uses only the eight full supplied rows, so the reports certify the whole finite wall. If one report can be erased, exactly **three** reports suffice: append A XOR B. Conversely any two-report erasure-safe bank would provide a one-report clean bank after erasure, which is impossible.

## Lower bound across all eligible addresses

A candidate linear report clears a bad history only if its linear functional is 1 on that history's full bit difference. The 15 explicit bad tapes below pass the eight predicates, agree with every supplied base color, and have difference masks whose XOR is zero. A one-report certificate would have to map that zero to the XOR of fifteen ones. Each tape rejoins the measured right diagonal through depth 13 at append 84, so the true suffix can be spliced in. All later eligible bits then agree. Thus the lower bound allows reports even across the entire panel. This is stronger than the [lower bound restricted to the original three addresses](https://github.com/eliottcassidy2000/math/blob/7e6333f43d1e83aea67d45ac075af384afd61ee5/research/gilbreath-three-startup-bits-linear-report-lower-bound.md), though that original three-bit support is still more economical if physical reads matter.

## Standalone startup replay

The first check reconstructs the fifteen splices and verifies their odd dependence. The second searches for a surviving bad startup history under the two fixed reports. It merges only identical exact right diagonals, wheel phase, historical wall flag, and two accumulated report disagreements. This is a finite panel result, not a proof of Gilbreath's conjecture.

```js
const lower=(()=>{
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}

const N=8192,H=13,D=83,actual=primePanel();
const bank=new Map([[5,[3]],[7,[3]],[8,[5,7]],[10,[3]],[12,[3,5]],[13,[3]]]);
function step(old,u,limit){
 const d=[u];
 for(let i=0;i<Math.min(old.length,limit);i++)d.push(Math.abs(d[i]-old[i]));
 return d;
}
const z=[[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,27,18,9,35,26,35,36,10,1,10,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,27,18,9,27,18,27,36,26,17,26,17,26,31,18,19,9,29,1,19,27,10,19,19,9,29,1,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,9,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,1,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,1,35,18,9,35,26,27,36,18,9,10,1,2,7,2,3,1,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,9,35,18,1,27,10,27,36,10,9,26,1,10,31,18,19,9,29,1,19,27,10,19,19,9,29,1,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,26,17,26,35,35,17,35,26,17,35,26,35,36,18,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,9,10,1,18,27,1,19,18,9,10,19,19,9,27,18,1,27,10,19,20,10,9,18,1,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,9,10,1,18,27,1,35,26,9,18,35,35,1,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,9,10,9,18,19,1,35,26,9,18,35,35,1,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,17,26,35,1,35,26,17,26,35,27,17,27,18,9,19,10,19,28,18,9,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,9,10,9,18,19,1,35,26,9,18,35,35,9,35,18,1,27,10,27,36,10,9,26,1,10,31,18,19,9,29,1,19,27,10,19,19,9,29,1,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,18,1,10,1,18,35,1,35,26,17,26,35,35,17,35,26,17,35,26,35,36,18,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,34,33,34,17,26,27,1,35,26,9,18,35,35,1,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,18,1,34,17,26,35,1,35,18,1,18,35,35,9,35,18,1,27,10,27,36,10,9,26,1,10,31,18,19,9,29,1,19,27,10,19,19,9,29,1,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2]].map(t=>{let d=[],a=[],bad=false,mask=0n,p=3;for(let k=0;k<t.length;k++){const n=k+1;p+=2*t[k];if(t[k]<1||t[k]>36||((t[k]^actual[k])&7)||bank.get(n)?.some(q=>p!==q&&p%q===0))throw Error("base");d=step(d,t[k],83);a=step(a,actual[k],13);if(d.at(-1)>1)bad=true;for(let j=1;j<a.length;j++)if(n!==j+1){const b=(d[j]^a[j])&7;if(j<=8){if(b)throw Error("base");}else mask|=BigInt(b)<<BigInt(15*n+3*(j-9));}}return {valid:bad&&a.every((x,j)=>d[j]===x),mask};});return {valid:z.every(x=>x.valid),zero:z.reduce((acc,r)=>acc^r.mask,0n)===0n,n:z.length};
})();
const upper=(()=>{
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}

const N=8192,H=8,D=83,actual=primePanel();
const bank=new Map([[5,[3]],[7,[3]],[8,[5,7]],[10,[3]],[12,[3,5]],[13,[3]]]);
function step(old,u,limit){
 const d=[u];
 for(let i=0;i<Math.min(old.length,limit);i++)d.push(Math.abs(d[i]-old[i]));
 return d;
}

const K=84,G=3*(13-H),data=[[]],bits=Array.from({length:85},(_,n)=>Array.from({length:14},(_,j)=>j<=H?0n:1n<<BigInt(n*G+3*(j-H-1))));
for(let n=1;n<=K;n++)data.push(step(data.at(-1),actual[n-1],13));
const lowest=m=>m&(-m),W=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
function witness(left,right){
 const seen=new Set(),tape=[];
 function rec(n,d,p,bad,m,parity){
  if(n===K)return bad&&!parity?{m,tape:tape.slice()}:null;
  const i=n+1,obs=data[i],key=n+"|"+p+"|"+Number(bad)+"|"+parity+"|"+String.fromCharCode(...d);if(seen.has(key))return null;
  for(let u=(obs[0]&7)||8;u<=36;u+=8){
   const q=p+2*u,chk=bank.get(i);if(chk&&chk.some(k=>q!==k&&q%k===0))continue;
   const f=step(d,u,D);let difference=0n,ok=true;
   for(let j=1;j<obs.length;j++)if(i!==j+1){
    const x=(f[j]^obs[j])&7;
    if(j<=H){if(x){ok=false;break;}}
    else if(x)difference|=BigInt(x)*bits[i][j];
   }
   if(!ok)continue;
   tape.push(u);const z=rec(i,f,i>=13?0:q,bad||f.at(-1)>1,m|difference,parity^((W(left&difference)&1)|((W(right&difference)&1)<<1)));tape.pop();if(z)return z;
  }
  seen.add(key);return null;
 }
 return rec(0,[],3,false,0n,0);
}

return witness(BigInt("994646472819573284310764496293641680200912301594695434880927953786318994025066751066112"),BigInt("47634829518523903891865963509635804772996658363602095225063041230764384838496870381712911479986078244582609711625882487559355003863876763648"));
})();
if(!lower.valid||!lower.zero||lower.n!==15||upper!==null)throw Error("startup proof failed");
console.log(lower);
```
