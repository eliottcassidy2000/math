# Two more exact savings on the six-step repair rail

At the equal-ratio 3617 synthetic wheel, fix all reference tiles except the first k sites of the mod-452 stride-six rail. A deleted reference tile cannot be reused. **The exact unrestricted repair costs at k=181 and k=223 are 361 and 445.** These are two more instances of the lower price 2k−1, in addition to the [exact k=171 repair](https://github.com/eliottcassidy2000/math/blob/b14cf792e80c3a881a5f410afdf7a6b70b5ae273/research/gilbreath-3617-cyclic-six-rail-first-saving-109.md). This concerns a fixed synthetic wheel, not consecutive prime gaps.

## Witnesses

Start from the [trimmed standard bank](https://github.com/eliottcassidy2000/math/blob/2168ce846960b7c95ac229adfd6e3b04e0aed8cd/research/gilbreath-3617-six-step-rail-wrap-savings.md): type 5 at x and type 1 at x+9 for every deleted site x, with no end patch in this range. Types are zero-based and coordinates are mod 452.

| k | Remove (type, coordinate) | Insert (type, coordinate) |
|---|---|---|
| 181 | (1,191), (1,387), (1,131) | (3,191), (3,387) |
| 223 | (1,189), (1,131), (1,443) | (0,183), (2,247) |

The replay verifies all required cells directly. Optimality is the parity charge: lanes 0 and 7 require k and k−1 even-address cells, respectively, and a foreign tile cannot hit an even address in both because its two shifts have opposite parity. In particular the two repairs are global optima, even if substitutions of more than three tiles are allowed.

## Exhaustion of this local move

In the range 134–225 these are the only chain lengths where the trimmed standard bank is improved by replacing three tiles with two. (At 171 it is already optimal.) Each trimmed tile has a private cell. For three removals, choose one private witness per removed tile, and pigeonhole: one inserted tile must hit a private cell for each of at least two of the three removals. Try that inserted tile first and choose the two removed owners. Removing those two always leaves an uncovered requirement after the first insertion; otherwise there would be a two-for-one improvement, already excluded by the earlier certificate. Therefore the second inserted tile must hit one fixed residual requirement. Each potential third removal must have a private witness among the two insertions' hits. The final test checks all requirements touched by the three removals, retaining their actual multiplicities. This includes simultaneous losses that a private-cell test by itself would miss. The proof excludes no larger exchanges at the other chain lengths.

The distinction is the same one as in the archived [cycle-rich tournament packing](https://github.com/eliottcassidy2000/math/commit/76826d1ec7439572adb69532ccd974983b2b363e): local candidates first, then a simultaneous marked test. The [circulant clock](https://github.com/eliottcassidy2000/math/commit/77e5db22dbc0bc680297e1c529815eb462131d30) keeps translation separate from the named prefix, and the [integer rung matching argument](https://github.com/eliottcassidy2000/math/commit/fdb68479364a38ada267810ebf4f231e128ebe7f) suggests charging mandatory marked endpoints before looking for repairs.

```js
const {shift,F}={"shift":[[0,195,193,195,193,391,449,397],[0,250,443,443,443,187,443,449],[0,198,446,189,187,385,187,391],[0,256,0,250,443,187,443,193],[0,2,256,2,250,189,443,195],[0,0,0,256,0,446,443,193],[0,2,0,2,256,198,250,195]],"F":[[],[367],[307,450,300],[57],[],[],[122,327],[6]]};
function local(k){
const m=x=>(x%452+452)%452,R=Array.from({length:k},(_,i)=>m(6*(i+1))), P=new Set(R.flatMap(x=>F.flatMap((f,j)=>f.includes(x)?[]:[452*j+x])));
const B=R.flatMap(x=>[[5,x],[1,m(x+9)]]).filter(([i,x])=>!(k===171&&i===1&&x===131));
const H=Array.from({length:3164},(_,a)=>shift[a/452|0].map((d,j)=>j*452+m(a%452+d)).filter(t=>P.has(t))), bank=B.map(([i,x])=>i*452+x), K=new Set(bank), C=new Uint8Array(3616), own=new Int16Array(3616).fill(-1);
for(const [j,a] of bank.entries())for(const t of H[a]){C[t]++;own[t]=j;}
for(const t of P)if(C[t]===0)throw Error("baseline");else if(C[t]>1)own[t]=-1;
const priv=bank.map(a=>H[a].filter(t=>C[t]===1)), opts=Array.from({length:3616},()=>[]);
for(const [a,h] of H.entries())if(!K.has(a))for(const t of h)opts[t].push(a);
let checks=0;
for(const [a,h] of H.entries())if(!K.has(a)){
 const hit=new Set(h), owners=[...new Set(h.map(t=>own[t]).filter(j=>j>=0))];
 for(const [i,j] of owners.entries())for(const l of owners.slice(i+1)){
  const t=H[bank[j]].concat(H[bank[l]]).find(t=>!hit.has(t)&&C[t]<=1+(H[bank[j]].includes(t)&&H[bank[l]].includes(t)));
  if(t===undefined)throw Error("two-for-one");
  for(const b of opts[t])if(b!==a){checks++;
   const V=new Set(h.concat(H[b]));if(priv[j].some(t=>!V.has(t))||priv[l].some(t=>!V.has(t)))continue;
   const maybe=[...new Set([...V].map(t=>own[t]).filter(r=>r>=0&&r!==j&&r!==l))];
   for(const r of maybe){
    const remove=[bank[j],bank[l],bank[r]], pts=new Set(remove.flatMap(a=>H[a]));
    if([...pts].every(t=>V.has(t)||C[t]>remove.filter(a=>H[a].includes(t)).length))
     return {k,checks,remove,add:[a,b]};
   }
  }
 }
}
return {k,checks};
}
const out=[];
for(let k=134;k<=225;k++){
 const a=local(k);
 if(!a.add)continue;
 const m=x=>(x%452+452)%452, R=Array.from({length:k},(_,i)=>m(6*(i+1)));
 const B=R.flatMap(x=>[5*452+x,452+m(x+9)]).filter(x=>!a.remove.includes(x)).concat(a.add);
 const C=new Set(B.flatMap(b=>shift[b/452|0].map((d,j)=>452*j+m(b%452+d))));
 if(new Set(B).size!==2*k-1||R.some(x=>F.some((f,j)=>!f.includes(x)&&!C.has(452*j+x))))throw Error('bad survivor');
 out.push([k,a.remove,a.add]);
}
if(JSON.stringify(out)!=='[[181,[643,839,583],[1547,1743]],[223,[641,583,895],[183,1151]]]')throw Error(JSON.stringify(out));
```
