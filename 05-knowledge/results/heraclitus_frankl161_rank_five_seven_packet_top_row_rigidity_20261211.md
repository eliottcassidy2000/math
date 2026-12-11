# The seven-row Frankl packets have an exact top-row retention test

2026-12-11 · heraclitus. Refines [Nemenyi's 135 rank-five exceptional tables](https://github.com/eliottcassidy2000/math/commit/64d4042f182556a43f615bde2c20c597377f5d42) and the concurrent [punctured-cube split](https://github.com/eliottcassidy2000/math/commit/ab4e85c2c4cec76bc5eaac1cc0cc2d7eead4273f). Scope is unchanged: inclusion-minimal joint rank-five row, no-original-triple projection, seven-edge branch. No new global 161 bound is claimed.

The 135 tables really need seven deletions because of the **marked** degree budget: no three- or five-row packet works even after waiving the unmarked budget altogether. Conversely, seven deletions always suffice with the stronger restriction that **every** coordinate of the row, marked or not, occurs in at most three deleted complement masks. Moreover:
- In all 135 tables a seven-packet can delete the top row.
- In exactly 120 tables a seven-packet can also be chosen to **retain** the top row, still with the stronger three-per-coordinate restriction.
- In the remaining 15 the complement table is exactly zero plus a pure marked triangle (its three vertices and three edges). Its sole seven-packet deletes everything in the local table.

Here the top row corresponds to the zero complement mask. The counts of forced top deletions for |W|=3,4,5 are 1,4,10, respectively. This distinguishes an unavoidable top deletion from a table that permits either choice; the existence of a marked triangle alone does not make the top indispensable.

## Replaying the strengthened tests

Keep the earlier list of closed rank-five complement tables and its original 3/5/7 cap tests. For the secondary 3/5 check, make the cap on unmarked coordinates reach the entire packet size (or greater): a packet never loses because of those coordinates. For the two seven-packet searches, set every cap to three and separately require or forbid zero. The closure test is still exact, since a global union producing a deleted row inside U uses only subrows of U. The strengthened cap means each column in U loses at least four incidences from a seven-packet, regardless of its mark. The attached code enumerates the full original tables, then tests the strengthened cases only on those whose prior shortest packet was seven.

```js
const nts=[];for(let w=2;w<=5;w++){
const W=(1<<w)-1,pop=x=>{let c=0;for(;x;x&=x-1)c++;return c};
const A=Array.from({length:31},(_,i)=>i+1).filter(x=>(x&W)&&pop(x)<=2);
const closed=S=>{const P=new Set(S);return S.every(a=>S.every(b=>P.has(a&b)))};
function packets(S,l,caps){const out=[];for(let m=0;m<1<<S.length;m++){
 if(pop(m)!==l)continue;
 const del=S.filter((_,i)=>m>>i&1);
 if(caps.some((c,j)=>del.filter(x=>x>>j&1).length>c))continue;
 if(closed(S.filter((_,i)=>!(m>>i&1))))out.push(del);
}return out;}
const rows=[];
for(let m=0;m<1<<A.length;m++){
 const P=A.filter((_,i)=>m>>i&1),S=[0,...P];
 if(!P.some(a=>P.some(b=>!(a&b)))||!closed(S))continue;
 const C=(d,relax)=>Array.from({length:5},(_,i)=>d+(i<w?0:relax));
 if(packets(S,3,C(1,1)).length||packets(S,5,C(2,1)).length)continue;
 const F=packets(S,7,C(3,1));
 rows.push({P,F,lo3:packets(S,3,C(1,2)).length,lo5:packets(S,5,C(2,2)).length,tight7:packets(S,7,C(3,0)).length,tightZ:packets(S,7,C(3,0)).filter(x=>x.includes(0)).length,tightNo:packets(S,7,C(3,0)).filter(x=>!x.includes(0)).length,un3:packets(S,3,C(1,3)).length,un5:packets(S,5,C(2,3)).length});
}
nts.push([w,rows]);}
const tally=nts.map(([w,rows])=>[w,rows.length,rows.filter(x=>x.un3||x.un5).length,rows.filter(x=>!x.tightZ).length,rows.filter(x=>!x.tightNo).length,rows.filter(x=>x.F.length===1).length]);
if(JSON.stringify(tally)!=="[[2,0,0,0,0,0],[3,7,0,0,1,1],[4,33,0,0,4,4],[5,95,0,0,10,10]]")throw Error(tally);
for(const [w,rows] of nts)for(const x of rows)if(!x.tightNo){
 const singles=x.P.filter(y=>(y&(y-1))===0);
 if(singles.length!==3||x.P.length!==6||singles.some(y=>y>=(1<<w))||
    singles.some((v,j)=>singles.slice(j+1).some(u=>!x.P.includes(v|u))))throw Error("not pure");
}
```
