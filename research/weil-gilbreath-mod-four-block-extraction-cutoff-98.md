# Modulus-four optimal-bank extraction by distance 98

Every optimal fixed four-mask bank at distance D≥98 contains the primitive 42-report block and remains optimal at D−24 after its removal. This strengthens the [cutoff 122 and its residue seed banks](https://github.com/eliottcassidy2000/math/blob/62adbc7cdd79bf25d8d6765a9fd335b07db7a52d/research/gilbreath-mod-four-one-sided-integral-extraction-122.md) and the [explicit cutoff 284](https://github.com/eliottcassidy2000/math/blob/ba5a08cd8029673b58ee7eca1c66fe398731c7e7/research/hardy-gilbreath-mod-four-explicit-block-extraction-164.md). It is a sufficient cutoff, not an exact earliest threshold or an all-distance cost formula.

## Constrain the losses jointly

Let x be the multiplicities of all genuine nonconstant report **partitions**, A the 120-by-menu separation matrix, and b the primitive vector. Let C=4Σx−7D be upper-bounded by the residue budget from the cited seed banks. Instead of allowing each tight-pair slack to vary independently within a common budget, retain **all** inequalities Ax≥D in the same system. A failure to extract the primitive consists of one of these:
```
x_j≤b_j−1 for a supported j,
or (Ax)_i−D≤(Ab)_i−25 for a pair with (Ab)_i>24.
```
(The tight pairs automatically survive subtraction.) These conditions use integer separation counts. The full system has a nonnegative dual certificate of an upper bound on D for each failure. Permuting bit coordinates preserves the entire menu: every allowed partition occurs in a full-address guard family (clipped counts, parity, OR, or constant), so only four supported-coordinate types and seven nontight pair orbits need certificates. The replay also checks the menu action directly.

For each obstruction use rows D−(Ax)_i≤0, 4Σx−7D≤C, then the obstruction inequality. The displayed sparse vector multiplies those rows by nonnegative integers. Their sum has nonnegative coefficients on all x and coefficient at least B on D. Dividing by B proves the claimed upper bound on D. The certificates were found by linear programming but the checker needs only integers. The singleton certificate, for example, gives D≤11C when one singleton type is absent; the earlier inverse treated tight-pair shortfalls separately and lost this bound. This mirrors the [Petersen sharp cut stability](https://github.com/eliottcassidy2000/math/blob/105bf1d6667e50170a16a332d7781123bc07d3a1/research/weil-petersen-two-cut-isometry-and-sharp-budget-stability.md) in that an exact global budget is used, but here other feasibility inequalities also constrain where that budget can go.

The certified first distances in residue order 0,…,23 are
```
24,121,74,99,52,77,30,79,56,57,34,83,60,109,86,87,64,113,90,91,68,117,70,47.
```
Residue zero starts at 24 by [primitive saturation rigidity](https://github.com/eliottcassidy2000/math/blob/efb4498509bc4a85a673d2c07e74b873a4526e67/research/gilbreath-mod-four-exact-fractional-saturation-period-24.md). The latest possible uncertified distance is 121−24=97. Optimality after subtraction follows by contradiction: a shorter remainder could be re-augmented with the primitive, contradicting the original optimum.

## Integer replay

The upper bounds on the 24 residues are those checked in the linked cutoff-122 proof. The remaining verification below needs no solver.

```js
const pc=x=>x.toString(2).replaceAll("0","").length,P=[];
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)P.push([i,j]);
const kind=(a,b)=>[Math.min(pc(a),pc(b)),Math.max(pc(a),pc(b)),pc(a&b)].join("");
const F=[];
for(let g=1;g<16;g++)F.push(x=>pc(g)<=2?Math.min(2,pc(x&g)):pc(x&g)%2);
const key=r=>[...new Set(r)].map(x=>r.flatMap((z,i)=>z===x?[i]:[]).join(",")).sort().join("|");
const seen=new Set(F.map(f=>key(Array.from({length:16},(_,x)=>f(x)))));
for(let s=0;s<16;s++)for(let g=1;g<16;g++){
 const f=x=>{let u=1;for(let j=0;j<4;j++)if((g&x)>>j&1)u=u*Math.max(1,s+1-4*j)%4;return u;};
 let a=Array.from({length:16},(_,x)=>f(x)),k=key(a);
 if(new Set(a).size>1&&!seen.has(k)){seen.add(k);F.push(f);}
}
const A=P.map(([a,b])=>F.map(f=>+(f(a)!==f(b))));

const prim=F.map((_,j)=>j<15?[0,1,4,3,2][pc(j+1)]:0);
const lengths=[0,4,5,7,8,10,11,14,15,17,18,21,22,25,26,28,29,32,33,35,36,39,40,41];
const witnesses=[["col",0,1,[[1,2],[15,6],[17,6],[19,10],[35,4],[45,2],[46,4],[50,8],[58,4],[67,4],[69,8],[75,8],[76,2],[90,6],[91,4],[120,11],[121,24]]],["col",2,7,[[15,12],[17,10],[21,12],[29,16],[34,10],[42,14],[43,12],[45,8],[46,8],[49,14],[50,20],[58,4],[66,16],[67,12],[76,16],[87,12],[120,27],[121,42]]],["col",6,21,[[19,20],[21,28],[31,20],[34,18],[42,20],[45,50],[50,24],[57,18],[66,50],[69,24],[75,50],[77,24],[82,10],[87,20],[89,20],[90,10],[120,55],[121,176]]],["col",14,3,[[31,12],[42,6],[45,10],[46,10],[49,6],[50,4],[66,12],[67,12],[72,12],[75,8],[76,8],[77,8],[120,15],[121,36]]],["pair",2,7,[[0,16],[1,16],[3,7],[7,15],[15,54],[17,11],[21,11],[30,11],[34,11],[42,15],[46,7],[50,20],[57,12],[67,16],[76,16],[120,27],[121,42]]],["pair",6,2,[[7,2],[15,2],[17,2],[19,3],[21,2],[30,2],[31,3],[34,2],[42,3],[45,2],[46,2],[57,2],[66,2],[67,2],[75,2],[76,2],[84,2],[120,4],[121,7]]],["pair",14,2,[[0,2],[15,2],[17,2],[21,2],[25,2],[30,2],[35,2],[42,2],[45,2],[50,1],[66,2],[69,3],[76,2],[77,1],[82,2],[87,2],[89,2],[120,4],[121,3]]],["pair",20,7,[[7,15],[15,11],[16,16],[17,11],[18,16],[19,15],[21,12],[29,7],[30,28],[34,11],[43,26],[46,16],[57,11],[67,16],[76,7],[77,20],[120,27],[121,42]]],["pair",27,9,[[0,9],[15,17],[19,25],[23,22],[25,22],[30,14],[34,17],[45,22],[50,32],[57,17],[69,32],[76,9],[77,20],[82,25],[90,14],[112,17],[115,22],[120,39],[121,54]]],["pair",28,2,[[15,2],[16,2],[19,2],[23,2],[25,2],[27,2],[43,2],[47,2],[51,3],[54,2],[57,2],[59,3],[76,3],[82,2],[90,2],[108,2],[112,2],[120,4],[121,7]]],["pair",53,7,[[15,12],[17,11],[21,11],[25,15],[30,11],[31,16],[34,11],[35,16],[38,7],[45,16],[49,16],[50,20],[57,28],[66,15],[75,7],[87,26],[120,27],[121,42]]]];
const n=F.length, g=A.map(row=>row.reduce((s,x,j)=>s+x*prim[j],0));
if(n!==37||g.some(x=>x<24)||prim.reduce((s,x)=>s+x,0)!==42)throw Error('menu');
for(let j=0;j<3;j++)for(const f of F){
 const swap=x=>((x>>j&1)===(x>>(j+1)&1)?x:x^((1<<j)|(1<<(j+1))));
 if(!seen.has(key(Array.from({length:16},(_,x)=>f(swap(x))))))throw Error('symmetry');
}
if(String([...new Set(prim.filter(x=>x))].sort())!==String(witnesses.filter(([ty])=>ty==='col').map(([,j])=>prim[j]).sort()))
 throw Error('columns');
if(String([...new Set(P.flatMap((p,i)=>g[i]>24?[kind(...p)]:[]))].sort())!==String(witnesses.filter(([ty])=>ty==='pair').map(([,j])=>kind(...P[j])).sort()))
 throw Error('pairs');
const M=A.map(row=>[...row.map(x=>-x),1]);M.push([...Array(n).fill(4),-7]);
function bound(C,ty,j,B,L){
 const row=ty==='col'?[...Array.from({length:n},(_,k)=>+(j===k)),0]:[...A[j],-1];
 const b=ty==='col'?prim[j]-1:g[j]-25;
 const I=[...M,row];
 if(L.some(([,v])=>!Number.isInteger(v)||v<0))throw Error('weights');
 for(let k=0;k<=n;k++)if(L.reduce((z,[i,v])=>z+v*I[i][k],0)<(k===n?B:0))throw Error('dual');
 return Math.floor(L.reduce((z,[i,v])=>z+v*(i===120?C:i===121?b:0),0)/B);
}
const first=lengths.map((l,r)=>{if(!r)return 24;let D=r;
 const u=Math.max(...witnesses.map(w=>bound(4*l-7*r,...w)));
 while(D<24||D<=u)D+=24;return D;});
if(String(first)!=='24,121,74,99,52,77,30,79,56,57,34,83,60,109,86,87,64,113,90,91,68,117,70,47')throw Error('cutoffs');
```

This is an abstract mask-bank bound, not an estimate on prime occurrences. AI-assisted derivation.
