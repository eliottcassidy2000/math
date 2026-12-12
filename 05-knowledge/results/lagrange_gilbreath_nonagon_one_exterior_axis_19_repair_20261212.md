# One exterior ternary axis repairs the 72 nonagon cuts at cost 19

Lagrange, 2026-12-12. The [72 two-point parity cuts](https://github.com/eliottcassidy2000/math/commit/eaa8647b92225b09b9c793ddb35b8de99002305c) make the hard nonagon unfillable in its four-factor chart. In the pure tensor board with **one** more factor and no new bans, the exact minimum is **19**, with **108** minimum fills per cut. This settles the five-factor pure tensor block with one frozen-coordinate embedding, not the mixed triangles outside that block in the full Pascal comparison board.

## Lower bound by three slices

Put the boundary and the six banned lines in slice 0 of the fifth coordinate. Let U_i be the horizontal triangles in slice i and P the base addresses where a vertical line was selected. The horizontal binary boundaries are B xor P, P, P, where B is the hard nonagon. If P were empty, U_0 would fill the obstructed chart.

Since P is the boundary of U_1, its flags XOR to zero in the four-factor tensor space. All flags are nonzero and distinct, so |P|≥3. On forgetting the slice indexes, each U_0 xor U_i for i=1,2 fills B if one ignores the bans. Thus |U_0|+min(|U_1|,|U_2|)≥15. The full cost is at least 15+|P|+max(|U_1|,|U_2|)≥19.

## Equality is a square detour

At equality |P|=3, |U_1|=|U_2|=1, and |U_0|=14. Both exterior horizontal triangles are copies of the same line Q with point set P. Then U_0 plus Q is an ordinary 15-fill, and Q must be banned since U_0 was legal and no legal in-chart fill exists. Conversely, if an unblocked 15-fill uses exactly one forbidden line Q, replace Q by the five other lines in its 3×3 coordinate square with the fifth axis. Here “unblocked” means before imposing the six bans; the detour itself respects all six. This construction is inverse to extracting Q.

In fact every original 15-fill uses exactly one forbidden line. A cut consists of a boundary flag v, an adjacent word w, and their common line. If the chosen boundary line at v is not the common line, it is forbidden, and w never appears: by distance three v is the only boundary flag adjacent to w, and the six auxiliary triangles partition exactly the selected auxiliaries. If v uses the common line, w is an auxiliary, and the unique auxiliary triangle containing w is itself forbidden. Either way there is one unique detour, so the original 108 fills give the new 108. The following replay checks all 72 × 108 incidences.

```js
const W=Array.from({length:81},(_,i)=>[27,9,3,1].map(k=>(i/k|0)%3));
const key=w=>w.reduce((s,x)=>3*s+x,0), B=['0000','0111','0222','1012','1120','1201','2021','2102','2210'].map(x=>key([...x].map(Number)));
const L=[],touch=Array.from({length:81},()=>[]), bit=i=>1n<<BigInt(i);
for(let p=0;p<81;p++)for(let j=0;j<4;j++)if(!W[p][j]){
 const Q=[0,1,2].map(x=>key(W[p].map((a,i)=>i===j?x:a)));
 const index=L.length;L.push({Q,j,b:Q.find(i=>B.includes(i)),m:Q.reduce((s,z)=>s|bit(z),0n)});
 for(const i of Q)touch[i].push(index);
}
const F=[], pack=[];
function fill(m,k){
 if(!m){F.push(pack.slice());return;}
 if(k===6)return;
 const p=W.findIndex((_,i)=>Boolean(m&bit(i)));
 for(const j of touch[p])if(L[j].b===undefined&&(m&L[j].m)===L[j].m){
  pack.push(j);fill(m^L[j].m,k+1);pack.pop();
 }
}
function choose(i,m){
 if(i===9){fill(m,0);return;}
 for(const j of touch[B[i]]){pack.push(j);choose(i+1,m|(L[j].m^bit(B[i])));pack.pop();}
}
choose(0,0n);

let tests=0;
for(const v of B)for(const j of touch[v])for(const w of L[j].Q)if(w!==v){
 const bad=new Set([...touch[v],...touch[w]].filter(k=>k!==j));
 if(bad.size!==6)throw Error("cut");
 for(const f of F){if(f.filter(k=>bad.has(k)).length!==1)throw Error("hit");tests++;}
}
if(F.length!==108||tests!==7776)throw Error([F.length,tests]);
```
