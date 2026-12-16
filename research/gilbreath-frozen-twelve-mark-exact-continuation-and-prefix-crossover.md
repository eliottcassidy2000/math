# Frozen twelve-mark wheel: exact continuation and the first prefix crossover

[Littlewood’s frozen cutoff](https://github.com/eliottcassidy2000/math/blob/04e65562417a858623d8e219083a7306ac9be3ea/research/littlewood-gilbreath-twelve-marks-frozen-versus-joint-clearance.md) is 263. Keep the same leading cap-83 row, the same twelve protected endpoint residues, and require that the original eleven-mark span clears by 223. Count full residue classes through a variable later cutoff.

Exactly **eleven distinct masks** of newly cleared sites occur through 223. Only the four half-offsets 338, 350, 359, 362 can ever have been cleared in the new span at that point. The nested family is not a full Boolean cube: 338 and 359 never occur together. Here are all masks, in that four-address language:

```
none: 48550776
338: 1289040
350: 11634408
338,350: 225360
359: 2427384
350,359: 764856
362: 7704984
338,362: 201840
350,362: 763032
359,362: 512136
350,359,362: 78504
```

At 263, only three-hit prefixes can finish. At 269, two-hit prefixes first enter; at 271, one-hit prefixes first enter; at 277, zero-hit prefixes first enter. **The two-hit cohort first overtakes the three-hit cohort at 313; it still leads at 401.** This is an exact count, rather than an assertion that three-hit prefixes become individually worse. For example the former cohort has 2,467,224 prefixes, against only 78,504 in the latter.

```
cutoff | all frozen completions | completions from 2 hits | from 3 hits
263 | 2769621120 | 0 | 2769621120
269 | 6559857964800 | 750775495680 | 5809082469120
271 | 8731030664039040 | 1770579379054080 | 6893287057278720
277 | 8635498687626209280 | 2339102122803532800 | 6118667340558474240
311 | 1138370468057102985479663199246720 | 496234656741759524266845724784640 | 511162424672651546821291078704000
313 | 639930164877821572074888158980460160 | 287485162552610328379353971469609600 | 265990772468247959356098422772326400
```

Let S be a subset of the remaining eleven positions in the new-span window. At each q>223, those positions have distinct residues (their diameter is only 25). Let a_q be the number of legal residues, and L_q the set of sites whose residues are legal. Exactly ∏_q(a_q−|S∩L_q|) residue assignments avoid removing every specified site in S, i.e. leave all sites in S untouched. A signed subset zeta transform gives the count of assignments covering every site of each prescribed mask. Multiply by the frozen-prefix weights and sum. Protection and each frozen mask are exact; endpoint primality is not tested. It costs O((b+11)2^11) arithmetic for the suffix if using a product bank of b primes (update the product array per prime and run the transform at requested cutoffs); the early replay only needs the four equality skeletons from the 223 proof.

## Complete JavaScript replay

```js
function replay(){

const ps=[];for(let q=2;q<=401;q++){let ok=true;for(let d=2;d*d<=q;d++)if(q%d===0){ok=false;break}if(ok)ps.push(q)}
const Q=ps.filter(q=>q>83&&q<=223);
const E=[0,30,62,99,137,167,215,245,275,305,335,365];
const base=69797929287393764063439298823113n;
const R=Array.from({length:334},(_,i)=>i+1).filter(i=>!E.includes(i)&&ps.filter(q=>q<=83).every(q=>(base+2n*BigInt(i))%BigInt(q)!==0n));
const U=Array.from({length:29},(_,i)=>i+336).filter(i=>ps.filter(q=>q<=83).every(q=>(base+2n*BigInt(i))%BigInt(q)!==0n));
const D=new Set([2,20,50,68,104,119,140,170,194,209,218,224,257,308]);
const A=Q.map(q=>{const g=new Map();for(const r of R)if(!E.some(e=>(e-r)%q===0)){const k=r%q; if(!g.has(k))g.set(k,[]);g.get(k).push(r);}return [...g.values()]});
const B=[...D].map(u=>A.flatMap((b,j)=>b.filter(g=>g.length===2&&g.includes(u)&&g.some(v=>!D.has(v))).map(g=>[j,g.find(v=>!D.has(v))]))).sort((a,b)=>a.length-b.length);
const add=(j,r)=>U.reduce((m,u,i)=>m|(((u-r)%Q[j]===0?1:0)<<i),0);
const L=1<<U.length,full=L-1;
const cnt=Array(L).fill(0);let leaves=0;
const pop=s=>{let k=0;for(;s;s&=s-1)k++;return k};
function visit(k,qs,vs,mark){
 if(k<B.length){for(const [j,v] of B[k])if((qs>>j&1)===0&&!vs.has(v)){vs.add(v);visit(k+1,qs|1<<j,vs,mark|add(j,v));vs.delete(v)}return;}
 leaves++;
 const C=R.filter(x=>!D.has(x)&&!vs.has(x));
 const rows=A.flatMap((a,j)=>(qs>>j&1)?[]:[a.flatMap(g=>{const i=C.indexOf(g[0]);return g.length===1&&i>=0?[[i,add(j,g[0])]]:[]})]);
 const dp=Array.from({length:1<<C.length},()=>new Map());dp[0].set(mark,1);
 for(let s=0;s<dp.length-1;s++)for(const [i,m] of rows[pop(s)])if(!(s>>i&1)){const d=dp[s|1<<i];for(const [x,v] of dp[s])d.set(x|m,(d.get(x|m)||0)+v);}
 for(const [m,v] of dp[dp.length-1])cnt[m]+=v;
}
visit(0,0,new Set(),0);
const tail=ps.filter(q=>q>223);
const aOf=q=>q-new Set(E.map(e=>e%q)).size;
const legal=q=>U.reduce((m,u,i)=>m|((E.some(e=>(u-e)%q===0)?0:1)<<i),0);
let P=Array(L).fill(1n);const results=[];
for(const q of tail){const a=aOf(q),b=legal(q); P=P.map((n,s)=>n*BigInt(a-pop(s&b))); if(q<263)continue;
 const F=P.map((v,s)=>pop(s)%2?-v:v);
 for(let i=0;i<U.length;i++)for(let s=0;s<L;s++)if(s>>i&1)F[s]+=F[s^(1<<i)];
 const by=[0n,0n,0n,0n];for(let s=0;s<L;s++)if(cnt[s])by[pop(s)]+=BigInt(cnt[s])*F[full^s];
 results.push({q,by:by.map(String),sum:String(by.reduce((a,b)=>a+b,0n)),legal:b});
}
const masks=cnt.flatMap((v,s)=>v?[[s,v]]:[]);
return {R,U,masks,results,leaves,tail:tail.map(q=>[q,legal(q),aOf(q)])}

}
console.log(replay());
```
