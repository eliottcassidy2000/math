# Wall-free Gilbreath panel: 10 wheel predicates and a binary reset with no colors past row 15

December 19, 2026. On the panel of the first 8,192 half-gaps starting from 3, use cap 36, source residues modulo 8, and modulo-8 colors on positive rows 1–15 off the wall. The **ten-predicate wheel** certifies the wall through row 83; with **no wheel predicates at all**, these colors force every entry of row 83 *off* the wall to be binary. No measured wall color, later off-wall color, exact gap, or extra prime anchor is needed. This joins the [enlarged-menu wheel](https://github.com/eliottcassidy2000/math/blob/607cabe92371164a086bff13d27da72b67e7a112/research/littlewood-gilbreath-eleven-individual-wheel-tests.md) and the [fifteen-row wall-only frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/f6ad41b412788eca50a446393c1d362bab8612dd/abstract-concepts/gilbreath-wall-free-predicate-lookahead-frontier.md). Unlike a wall-only certificate this also verifies the stronger whole-row handoff. It uses exact shared-input states, not independent cell envelopes. In particular the stronger startup predicate lower bound from the pinned wheel note still applies to the weaker color bank here.

**Earlier reset option:** the same fifteen rows leave only 24 off-wall right-diagonal sites with a possible nonbinary row-64 value in the forward-prefix scan. Read 23 of those cells mod 8; at the remaining append 1,105, read depth 63 on that same diagonal instead of depth 64. That depth-64 site admits both the true value 1 and a candidate 9, so its own mod-8 color cannot distinguish them. The single depth-63 reading does. This replaces 399,399 later off-wall colors with 24 while keeping row 64 as the reset (the other option uses zero later colors at row 83). The explicit bank is sufficient, not asserted minimum.

For a positive capped tape, retain the exact right diagonal after each append. At append n the depth-j value is d^j_(n-1-j); therefore n=j+1 is always omitted from the color comparisons. Equality of retained diagonals determines all subsequent updates for any common continuation. The early scan additionally retains the running mark through the last chosen divisibility cut and an irreversible flag if a wall value ever exceeded 1. Only 1,672 states are simultaneously needed in that scan; none with a bad flag survives append 84. The no-wheel reset scan peaks at 8,556 states. Since it overapproximates *all* full tapes by accepting every locally legal prefix, an empty list of hot off-wall cells gives a valid reset. Combining the early wall with the binary row lets ordinary XOR take over on the remainder of the panel. These are finite supplied-color certificates, not a proof for unmeasured or arbitrarily large primes.

## Standalone replay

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
const N=8192, D=83, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);
function scan(K,bank,track) {
 let data=[], live=[{d:[],prime:3,bad:false}], max=1, row64=0;
 const last=bank.at(-1)??0, check=new Set(bank);
 for(let n=1;n<=K;n++){
   data=step(data,actual[n-1]); const next=new Map();
   for(const {d,prime,bad} of live) for(let u=data[0]%8||8;u<=36;u+=8) {
     const p=prime+2*u;
     if(check.has(n)&&rejects(p)) continue;
     const f=step(d,u).slice(0,depth+1);
     if(f.some((x,j)=>j!==0&&n!==j+1&&((x-data[j])%8!==0))) continue;
     const danger=track&&(bad||(n<=D+1&&f.at(-1)>1));
     if(n>D+1) row64=Math.max(row64,f[D]);
     const phase=n>=last?0:p<=7?p:7+p%105+1;
     const key=String.fromCharCode(...f)+"|"+phase+"|"+Number(danger);
     if(!next.has(key)) next.set(key,{d:f,prime:n>=last?0:p,bad:danger});
   }
   live=[...next.values()]; if(!live.length) throw Error("lost measured tape");
   max=Math.max(max,live.length);
 }
 return {bad:live.filter(s=>s.bad).length,max,row64};
}

const predicates={2:[5],3:[3],4:[3],5:[3,7],7:[3],8:[3,5,7],10:[3]};
const cell=(n,j)=>n*65+j;
function sparse(K,read,pred={},track=false,depth=64){
 let data=[],live=[{d:[],p:3,bad:false}],peak=1,hot=[],bad=0;
 const last=Math.max(0,...Object.keys(pred).map(Number));
 for(let n=1;n<=K;n++){
 data=step(data,actual[n-1]); const next=new Map(), values=new Set();
 for(const {d,p,bad:old} of live)for(let u=data[0]%8||8;u<=36;u+=8){
 const p2=p+2*u;if(pred[n]?.some(q=>p2!==q&&p2%q===0))continue;
 const f=step(d,u);
 if(f.some((v,j)=>j&&n!==j+1&&read(n,j)&&((v-data[j])&7)))continue;
 if(n>depth+1&&f[depth]>1)values.add(f[depth]);
 const bad=track&&(old||(n<=depth+1&&f.at(-1)>1));
 const key=String.fromCharCode(...f)+(n<last?"|"+p2:"")+(bad?"!":"");
 if(!next.has(key))next.set(key,{d:f,p:n<last?p2:0,bad});
 }
 if(values.size)hot.push([n,[...values].sort((a,b)=>a-b),data[depth]]);
 live=[...next.values()];if(!live.length)throw Error("true tape lost");
 peak=Math.max(peak,live.length);
 }
 bad=live.filter(v=>v.bad).length;
 return {peak,hot,bad};
}

const thin=(n,j)=>j<=15;
const failed=[486,487,488,490,984,986,1105,1254,1967,1968,4259,4263,4267,4421,4434,4436,4442,6061,6065,6069,6085,6087,6093,6209];
const baseline=sparse(N,thin);
const patch=new Set(failed.filter(n=>n!==1105).map(n=>cell(n,64)));
patch.add(cell(1105,63));
const repaired=sparse(N,(n,j)=>thin(n,j)||patch.has(cell(n,j)));
const early=sparse(84,thin,predicates,true,83);
const zero=sparse(N,thin,{},false,83);
if(baseline.hot.map(x=>x[0]).join()!==failed.join()||early.bad||zero.hot.length||repaired.hot.length||patch.size!==24)throw Error("certificate failed");
return {early,zero,repaired,patches:patch.size};

})());
```
