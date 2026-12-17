# How much overlap a seven-phase quartic switch can afford

Refine [the unrestricted seven-phase counterexample](https://github.com/eliottcassidy2000/abstract-structures/blob/99c1c21e4153614e1319cd07dc1883b8888e0ed5/concepts/guarded-computation/gilbreath-quartic-palette-switch-least-period-seven.md). Work with the 81 legal maximal palettes and fixed intercept b. At a change from palette U to V at phase p, allow only one request-bit toggle (add or remove one request, together with its mandatory alias status). Require *both* palettes to be stop-free on phases p−h, …, p+k−1. At holds require only the chosen palette to be stop-free at p. Take k≥1. All phase addresses are mod 7; the guard concerns every actual checkpoint at that residue.

| Guard (h,k) | Full intercept residues admitting a guarded seven-clock |
| --- | ---: |
| (0,1), current phase only | 352 |
| (0,2), current and following | 96 |
| (1,1), previous and current | 96 |
| (0,3), (1,2), or (2,1) | 0 each |

In particular seven is still the least period if each change needs the previous as well as the current phase clear. At b=281, the original fully aliased core stops on phase 6 only; the +68 singleton stops on phase 2 only. Use +68 on phases 5,6,0, and the empty request on phases 1,2,3,4. Both charts are clear across each change. No seven-clock survives a contiguous three-phase guard including the first new phase, regardless of placement; any wider guard includes such a triple. This does not exclude larger periods with that guard.

## Exact transition computation

For fixed b and each palette, project its stop set to a seven-bit mask using the original CRT argument. The state graph is the product of four three-vertex paths (empty/left/right per pair). Adjacent states differ in exactly one request bit; left-to-right requires two steps. For each of seven phase transitions, keep a loop if the state survives at that phase; keep an edge only if both state masks avoid the relevant guard. A schedule exists exactly when the ordered product of the seven Boolean transition matrices has a nonzero diagonal. The replay propagates the same reachability sets with named vertices, so it also gives a schedule. The previously proved obstruction for all periods below seven applies to any stronger transport rule.

This adds a precise overlap distinction to the finite wheel, not a global shtuka construction or a statement about actual prime runs.

```js
const replay=()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const E=Array.from({length:256},(_,e)=>e).filter(e=>!(e&(e>>4)&15));
const banks=E.map(e=>shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).map(x=>x[0]));
const adj=E.map((e,i)=>E.map((x,j)=>[x^e,j]).filter(([x])=>x===0||(x&(x-1))===0).map(x=>x[1]));
const d=7,R=new Uint8Array(Q);for(let j=0;j<Q;j++)R[f[j]]|=1<<(j%7);
const B=[];
for(let b=0;b<Q;b++){
 const M=new Uint8Array(E.length);let both=127;
 for(let u=0;u<E.length;u++){for(const s of banks[u])M[u]|=R[norm(s-b)];both&=M[u];}
 if(!both)B.push([b,M]);
}
const outs=[];
for(const [h,k] of [[0,1],[0,2],[1,1],[0,3],[1,2],[2,1]]){
 const S=Array.from({length:7},(_,p)=>Array.from({length:h+k},(_,i)=>(p+i-h+7)%7).reduce((m,i)=>m|1<<i,0));
 let num=0,wit=null;
 for(const [b,M] of B){
  const next=Array.from({length:7},(_,p)=>adj.map((N,v)=>N.filter(z=>!((M[z]|M[v])&(z===v?1<<p:S[p])))));
  let found=false;
  for(let u=0;u<E.length&&!found;u++){
   if(M[u]&1)continue;
   let W=new Map([[u,[u]]]);
   for(let p=1;p<7&&W.size;p++){
    const V=new Map;
    for(const [v,w] of W)for(const z of next[p][v])if(!V.has(z))V.set(z,[...w,z]);
    W=V;
   }
   for(const [v,w] of W)if(next[0][v].includes(u)){
    found=true;num++;wit??=[b,w.map(i=>E[i])];break;
   }
  }
 }
 outs.push([h,k,num,wit]);
}
if(outs.map(x=>x[2]).join()!=="352,96,96,0,0,0")throw Error("guard census");
return outs;
};
replay();
```
