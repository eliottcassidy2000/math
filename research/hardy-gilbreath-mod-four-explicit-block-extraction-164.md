# Explicit modulus-four stabilization by distance 284

The [eventual extraction theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/00a011ca22118a6fa9ffe3557c06ad21004b935b/abstract-concepts/gilbreath-mod-four-eventual-primitive-block-extraction.md) does not specify how far to go. **Every optimal bank at D>=284 contains the primitive 42-report block and remains feasible at D-24 after its removal.** This is a sufficient threshold, not a claim of earliest onset. It reduces any remaining all-distance budget or optimal-bank catalog to a finite range below 284.

The [multiple-four banks](https://github.com/eliottcassidy2000/math/blob/d61f8a86e2ec9d4cfa2647a81c36a650e5a4e138/research/gilbreath-mod-four-exact-multiple-four-read-budgets.md) cost at most 7D/4+1. For remainders 1, 2, 3, use 4, 5, 7 reports respectively, with the exact banks verified below. Thus every D has excess at most 13/4 over 7D/4. The proof below works for any bank with that excess bound, not just an optimum.

## A strictly positive witness on all six tight orbits

Use per-pair weights (3,4,8,3,5,3) on the six tight orbits (110,120,220,232,332,343) of the [primitive saturation proof](https://github.com/eliottcassidy2000/math/blob/efb4498509bc4a85a673d2c07e74b873a4526e67/research/gilbreath-mod-four-exact-fractional-saturation-period-24.md). The weights total 168. Each supported row has weighted capacity 96, and each other informative partition loses a strictly positive integer gap. Let y_i be the distance surplus over D on each weighted pair i, and x_j the multiplicities of unsupported types. Their total budget is

    sum_i weight_i*y_i + sum_j gap_j*x_j <= 96*(7/4) = 168.

For the supported row deviations from D/24 times the primitive multiplicities, the tight-pair equations are a real linear system M z = y - A_out x_out. The replay constructs and verifies a rational left inverse B/10944. Any linear functional of the deviations, including the direct effect of the outside rows, is now bounded by 312 times the largest absolute ratio of an error coefficient to its budget weight.

For each supported coordinate the checked bound guarantees nonnegative multiplicity after extraction for D>=215. For each nontight pair, whose primitive-block distance is g>24, the verified error bound is at most (284-24)(g-24)/24. Thus its distance after extraction is at least (D-24)g/24 minus that error, at least D-24 for D>=284. Tight pairs lose exactly 24. Adding the block to a better bank at D-24 would contradict optimality, giving the claimed bijection.

## Exact checks

The only floating calculation below proposes a left inverse; integer matrix multiplication validates it before any bounds are drawn. All threshold inequalities are then integers.

```js
const pc=x=>x.toString(2).replaceAll("0","").length,P=[];
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)P.push([i,j]);
const kind=(a,b)=>[Math.min(pc(a),pc(b)),Math.max(pc(a),pc(b)),pc(a&b)].join("");
const W={110:3,120:4,220:8,232:3,332:5,343:3},F=[];
for(let g=1;g<16;g++)F.push(x=>pc(g)<=2?Math.min(2,pc(x&g)):pc(x&g)%2);
const key=r=>[...new Set(r)].map(x=>r.flatMap((z,i)=>z===x?[i]:[]).join(",")).sort().join("|");
const seen=new Set(F.map(f=>key(Array.from({length:16},(_,x)=>f(x)))));
for(let s=0;s<16;s++)for(let g=1;g<16;g++){
 const f=x=>{let u=1;for(let j=0;j<4;j++)if((g&x)>>j&1)u=u*Math.max(1,s+1-4*j)%4;return u;};
 let a=Array.from({length:16},(_,x)=>f(x)),k=key(a);
 if(new Set(a).size>1&&!seen.has(k)){seen.add(k);F.push(f);}
}
const A=P.map(([a,b])=>F.map(f=>+(f(a)!==f(b))));
const I=P.flatMap((p,i)=>W[kind(...p)]?[i]:[]);
const w=I.map(i=>W[kind(...P[i])]),M=I.map(i=>A[i].slice(0,15));
const den=10944;
const N=Array.from({length:15},(_,j)=>Array.from({length:30},(_,k)=>
 k>=15?+(k===j+15):M.reduce((z,r)=>z+r[j]*r[k],0)));
for(let i=0;i<15;i++){
 let R=N[i],z=R[i];for(let k=0;k<30;k++)R[k]/=z;
 for(let j=0;j<15;j++)if(j!==i){let c=N[j][i];for(let k=0;k<30;k++)N[j][k]-=c*R[k];}
}
const B=N.map(r=>M.map(row=>Math.round(den*row.reduce((s,x,i)=>s+x*r[15+i],0))));
for(let i=0;i<15;i++)for(let j=0;j<15;j++)
 if(B[i].reduce((s,x,k)=>s+x*M[k][j],0)!==(i===j?den:0))throw Error("inverse");
const gap=F.map((_,j)=>96-I.reduce((s,i,k)=>s+w[k]*A[i][j],0));
const prim=F.slice(0,15).map((_,j)=>[0,1,4,3,2][pc(j+1)]);
if(w.reduce((s,x)=>s+x,0)!==168||gap.some((x,j)=>j<15?x!==0:x<=0))throw Error("dual");
function test(v,z,num){ // require 24*maximum absolute deviation <= num
 for(let k=0;k<v.length;k++)
  if(24*312*Math.abs(v[k])>num*den*w[k])throw Error("pair coefficient");
 for(let j=15;j<F.length;j++){
  let t=v.reduce((s,x,k)=>s+x*A[I[k]][j],0);
  if(24*312*Math.abs((z[j]||0)*den-t)>num*den*gap[j])throw Error("row coefficient");
 }
}
const small=[[],[0,1,3,7],[8,5,2,12,9],[11,2,4,9,10,5,25]];
for(let d=1;d<=3;d++)if(A.some(z=>small[d].reduce((s,j)=>s+z[j],0)<d))throw Error('remainder');
for(let j=0;j<15;j++)test(B[j],[],(215-24)*prim[j]);
for(const z of A){
 let g=prim.reduce((s,x,j)=>s+x*z[j],0);
 if(g<24)throw Error("primitive distance");
 if(g>24)test(I.map((_,k)=>B.reduce((s,r,j)=>s+z[j]*r[k],0)),z,(284-24)*(g-24));
}
```

This is a finite optimization of the prepared mask audit, not an arithmetic estimate on primes.
