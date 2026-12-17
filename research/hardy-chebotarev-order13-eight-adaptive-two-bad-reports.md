# Order 13 in characteristic five: two errors need eight adaptive reports

Over the projective line of **F₂₅**, identifying the inverse multiplier class of a named order-13 orbit with up to two wrong point reports requires exactly **eight adaptive reads**, compared with the [sharp ten fixed reads](https://github.com/eliottcassidy2000/math/blob/f922ecdeeba1468423906fc52fc1c9e46808ae9c/research/chebotarev-order13-characteristic5-coherent-error-correction.md). This extends the [six-read one-error result](https://github.com/eliottcassidy2000/math/blob/e4f6203a85865b03ea4f4be2fcc8d5409bcb0c62/research/chebotarev-order-thirteen-characteristic-five-six-adaptive-reads.md). The computation below covers all projective charts and all wrong points in F₂₅, including repeated reports. It does not assert the two-error extension to larger observation fields.

**Lower bound.** For any adaptive strategy, the first three reports may be assigned distinct honest points. Projective three-transitivity allows two different inverse classes to realize those same three reports at whichever slots the strategy chose. The adversary can now keep both candidates alive for four more reports: when the models disagree, return a value of the model that has already received more mismatches (either when tied), so the two mismatch totals remain at most two. When they agree, return that agreed value. Thus no strategy stopping by seven can know the class.

**Upper bound and strategy.** Read slots 0,1,2. The ordered pattern of their outputs alone determines the type of normalization: map them to one of (0,1,∞),(0,0,1),(0,1,0),(0,1,1),(0,0,0). These cover all reports by three-transitivity, not by assuming any report is honest. Generate the six model classes as powers of the orbit generator in the earlier proof. A chart is uniquely specified by the images of its three distinct model points at slots 0,1,2, so enumeration of possible distinct images builds all candidates. Keep the candidates consistent with two or fewer mismatches against the **reports**, even when the latter repeat.

For each candidate store the class, the remaining mismatch allowance, and the possible honest outputs at the unread slots. For every contemplated slot, branch over all 26 reports, charging a mismatch exactly when the candidate's output differs. Stop when at most one inverse class remains; an empty state is an impossible transcript. Discard a state if the two largest remaining lie allowances from distinct classes sum to at least the remaining number of reads, by the same adversary balancing argument as in the lower bound. A slot wins only if all its possible reports lead to winning states. At the distinct root slot 4 wins; the code finds a winning slot in every repeated case as well. This is a constructive finite decision rule: at each step use the first slot passing the recursive test. There are 10,374 candidate charts/classes for the distinct root, 10,512 for each of the two-equal roots, and 10,800 for the all-equal root. The reproducible minimax below checked all five.

```js
const mod=x=>((x%5)+5)%5,Q=25,L=13;
const add=(x,y)=>mod(x%5+y%5)+5*mod((x/5|0)+(y/5|0));
const neg=x=>mod(-(x%5))+5*mod(-(x/5|0)),sub=(x,y)=>add(x,neg(y));
const mul=(x,y)=>{const a=x%5,b=x/5|0,c=y%5,d=y/5|0;return mod(a*c+2*b*d)+5*mod(a*d+b*c)};
const Y=Array.from({length:26},(_,i)=>i);
const inv=Y.map(x=>x&&x<Q?Y.find(i=>i<Q&&mul(x,i)===1):0);
const det=(a,b)=>a===Q?(b===Q?0:1):b===Q?4:sub(a,b);
const norm=(x,a,b,c)=>x===c?Q:mul(mul(det(x,a),det(b,c)),inv[mul(det(x,c),det(b,a))]);
const orb=[];let v=0;for(let i=0;i<L;i++){orb.push(v);v=v===Q?0:add(v,6)===0?Q:neg(inv[add(v,6)]);}if(v!==0||new Set(orb).size!==13)throw Error("orbit");
const tapes=[],classes=[],triples=[];
for(let cl=0;cl<6;cl++){
 const s=orb.map((_,i)=>orb[((cl+1)*i)%L]);const base=s.map(x=>norm(x,s[0],s[1],s[2]));
 for(const a of Y)for(const b of Y)if(a!==b)for(const c of Y)if(c!==a&&c!==b){
   let A=[];for(const x of Y)A[norm(x,a,b,c)]=x;
   triples.push([a,b,c]); classes.push(cl);tapes.push(...base.map(i=>A[i]));
 }
}
const C=Uint8Array.from(classes),T=Uint8Array.from(tapes);
function test(R,start,j0){
 const state=[];
 for(let i=0;i<triples.length;i++){
   const e=triples[i].reduce((z,t,j)=>z+(t!==start[j]),0);
   if(e<=R)state.push(i*(R+1)+e);
 }
 const calls=Array(9).fill(0),size=R+1;
 function rec(S,mask,left,depth){
   calls[depth]++;const min=Array(6).fill(R+1);
   for(const it of S){const i=Math.floor(it/size),e=it%size,c=C[i];if(e<min[c])min[c]=e;}
   let [a,b]=min.sort((x,y)=>x-y);
   if(b===R+1)return true;
   if(2*R-a-b>=left)return false;
   for(let j=0;j<L;j++)if(!(mask>>j&1)&&(depth!==3||j0===null||j===j0)){
     const B=Y.map(()=>[]);
     for(const it of S){const i=Math.floor(it/size),e=it%size,x=T[i*L+j];
       B[x].push(it);if(e<R)for(const y of Y)if(y!==x)B[y].push(it+1);}
     B.sort((x,y)=>y.length-x.length);
     if(B.every(sh=>!sh.length||rec(sh,mask|1<<j,left-1,depth+1)))return true;
   }
   return false;
 }
 return {start,n:state.length,ok:rec(state,7,5,3),calls};
}
const results=[[0,1,25],[0,0,1],[0,1,0],[0,1,1],[0,0,0]].map((a,i)=>test(2,a,i?null:4));
if(results.some(x=>!x.ok))throw Error(JSON.stringify(results));
console.log(JSON.stringify(results));
```

No rereads, no reliance on knowing the precise projective chart, and no identification from ordinary splitting data are assumed.
