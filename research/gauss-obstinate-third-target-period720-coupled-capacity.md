# Period 720 cannot repair the N+4 target of the fixed obstinate pair

Use the same [24 independently translated fixed pair templates](https://github.com/eliottcassidy2000/math/blob/07b5a15e7e549af0e7a7f28461812225bbbb2fad/research/hardy-brier240-third-obstinate-target-defect.md). Even granting every new guard with order dividing 720 and both unused period-240 primes, the third target N+4 still cannot cover all exponents. This closes one side of the [previously inconclusive threefold lift](https://github.com/eliottcassidy2000/math/blob/cdc840ed3c8a30e54ea55b937dd5b940efdbe634/research/euclid-obstinate-third-target-period480-capacity.md#other-refinements-with-the-same-projection). No conclusion here at N−2, or for other pair constructions.

For orders 9,18,36,45,72,90,144,180,360,720, the upper counts are respectively 1,1,2,2,2,1,2,3,2,2. Through order 180, these already follow by the cited two-million partial scan. At orders 360 and 720 use the published [Cunningham main table, 2+(4k)](https://homes.cerias.purdue.edu/~ssw/cun/pmain1126a.txt#L4996), at exponents 180 and 360 respectively. The listed prime parts at 180 are 168692292721 and 469775495062434961; at 360 the listed factor 8369281 and its P51 cofactor exhaust the cyclotomic quotient. These are table inputs, not an introduced factoring method.

For d new, g=gcd(240,d) and d=3g. Its chosen phase hits at most one of the three lifted cells for each old hole, and only within one residue mod g. First score each board by the independent capacity bound on the entire original hole set, charging the best two old spare phases separately. Among all 69,120 origin/template choices, after deduplicating by hole set and order of the second spare, exactly 32 boards remain inconclusive; they all tie. Now place the free orders 40 and D=80 or 240 first, subtract their **actual** hit sets, and recalculate the new-prime capacity on the holes that remain. Every tied board now has at least six uncovered lifted cells for all placements of the old spares. Elsewhere the original score was already positive. Coupling the two ledgers prevents both generations from claiming the same cells. Six is the refined margin on the tied boards, not a global sharp deficit.

```js
const W=()=>{const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]];
const bank=[...A.map(g=>g.slice(0,2)),[61681,40],...B];
const ok=(a,s,e)=>a.some(g=>e%g[1]===g[2+s]);
const cells=Array.from({length:480},(_,i)=>[i%240,i>=240?1:0]);
const F=cells.filter(([e,s])=>!ok(A,s,e));
const X=[];
for (const omit of B) {
  const L=B.filter(g=>g!==omit).map(([p,d])=>Array.from({length:d},(_,r)=>[p,d,r,(r+d/2)%d]).filter(g=>F.some(([e,s])=>ok([g],s,e))));
  function go(i,a,f) {
    if(i===L.length){if(!f.length)X.push(a);return}
    for(const g of L[i])go(i+1,[...a,g],f.filter(([e,s])=>!ok([g],s,e)));
  }
  go(0,A,F);
}
const bounds=[], boards=new Map();
const check=x=>{if(!x)throw Error("assertion")};
check(X.length===24);
const mod=(a,p)=>(a%p+p)%p;
for(const [t,goal,ways] of [[4,59,32]]){
 let best=240,co=0,n=0,marked=Infinity,ex=null;
 for(const a of X) {
  const sub=[1,0].map(s=>a.filter((g,j)=>cells.some(([e,k])=>k===s&&ok([g],s,e)&&!ok(a.filter((_,i)=>i!==j),s,e))));
  for(let j=0;j<2;j++)check(cells.every(([e,s])=>s!==1-j||ok(sub[j],s,e)));
  check(sub[0].length===13&&sub[1].length===7&&sub[0].filter(g=>sub[1].includes(g)).map(g=>g[0]).join()==="3");
  const free=bank.filter(([q])=>!a.some(g=>g[0]===q)).map(g=>g[1]).sort((a,b)=>a-b);
  const D=free[1]; check(free[0]===40&&(D===80||D===240));
  const M=sub.map((rows,j)=>Array.from({length:j?48:240},(_,s)=>{
    const z=new Uint8Array(240);
    for(const g of rows){
      const p=BigInt(g[0]),d=g[1],q=mod((1n<<BigInt((g[3-j]+s)%d))+BigInt(t-2*j),p);
      for(let r=0,v=1n;r<d;r++,v=v*2n%p)if(v===q){for(let e=r;e<240;e+=d)z[e]=1;break}
    }return z;
  }));
  for(let x=0;x<240;x+=2)for(let y=0;y<48;y+=2){
    n++;
    const C=new Uint8Array(40),E=new Uint8Array(D);let raw=0;
    for(let e=0;e<240;e++)if(!(M[0][x][e]||M[1][y][e])){raw++;C[e%40]++;E[e%D]++}
    const R=Array.from({length:40},(_,i)=>i).sort((r,s)=>C[s]-C[r]);
    let extra=0;
    for(let j=0;j<D;j++)extra=Math.max(extra,E[j]+C[R[j%40===R[0]?1:0]]);
    const G=[3,6,12,15,24,30,48,60,120,240], counters=G.map(g=>new Uint8Array(g));for(let e=0;e<240;e++)if(!(M[0][x][e]||M[1][y][e]))for(let i=0;i<G.length;i++)counters[i][e%G[i]]++;
    const potential=counters.reduce((a,H,i)=>a+Math.max(...H)*[1,1,2,2,2,1,2,3,4,9][i],0);
    let score=3*(raw-extra)-potential;if(score<=0){const H=[];for(let e=0;e<240;e++)if(!(M[0][x][e]||M[1][y][e]))H.push(e);boards.set([t,D,H],{t,D,H,x,y,raw,extra,score});} if(score<marked){marked=score;ex={x,y,raw,extra,H:Array.from({length:240},(_,i)=>i).filter(e=>!(M[0][x][e]||M[1][y][e]))};}
    const v=raw-extra;
    if(v<best){best=v;co=0} if(v===best)co++;
  }
 }
 check(n===69120&&best===goal&&co===ways);
 bounds.push({t,n,best,co,marked,ex});
}

return Array.from(boards.values());
};
const audit=(B)=>{
const G=[3,6,12,15,24,30,48,60,120,240],Q=[1,1,2,2,2,1,2,3,2,2], cap=H=>G.reduce((s,g,i)=>{let h=new Uint8Array(g);H.forEach(e=>h[e%g]++);return s+Q[i]*Math.max(...h);},0);
let mins={"4":Infinity,"-2":Infinity},cnt={},surv=[];
for(const b of B){const {t,H,D,extra}=b;let nominal=cap(H),v=3*(H.length-extra)-nominal,orig=v;if(v>0)continue;
 cnt[t]=(cnt[t]||0)+1;
 if(t===-2)continue;
 v=Infinity;
 for(let r=0;r<40;r++)for(let j=0;j<D;j++){
   const h=H.filter(e=>e%40!==r&&e%D!==j);
   const q=3*h.length-nominal;
   if(q>=v)continue;
   v=Math.min(v,3*h.length-cap(h));
 }
 mins[t]=Math.min(mins[t],v);if(v<=0)surv.push({t,D,H,orig,v});
}
return {mins,cnt,surv};
};
const out=audit(W());
if(out.cnt[4]!==32||out.mins[4]!==6||out.surv.length)throw Error("triple lift");
```
