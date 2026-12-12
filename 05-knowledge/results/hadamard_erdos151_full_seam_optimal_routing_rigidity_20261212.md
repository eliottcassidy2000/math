# Full seams do not split an optimal defect between tied routes
2026-12-12 · hadamard

This sharpens the [mixed defect formula](hadamard_erdos151_full_seam_exact_mixed_defect_20261212.md) and [Littlewood’s companion proof](https://github.com/eliottcassidy2000/math/blob/be8e0b367341331374b679cb3769ccf0f6e3bed4/05-knowledge/results/littlewood_erdos151_saturated_seam_tight_layer_alignment_20261212.md). With all three diagonal pair types present, **there is exactly one optimum for each pair of types attaining the smallest product**. Its extra reds are routed entirely between those two types. With one or two types present the tight extension is unique. In particular a tie between routes does not allow independent local choices.

Write e(X,Y) for the number of off-diagonal reds between two layers minus two. The mixed-defect count shows that at equality, within-type pairs have e=0 and every triple of different types has exactly one charged pair, of charge one. If the largest population is unique, only the other two types can be charged. If exactly two tie for largest, a layer of the smaller type has to charge every member of one of the two other types or every member of the other, since its two charges sum to one for every triple. If all three populations tie, apply the tight tripartite pivot theorem to the charge graph: it omits one pair of types, and each layer in the common pivot type chooses one of the other types. Thus the only outstanding possibility in either tie is a split among the layers of one pivot type.

## Four-layer obstruction to a split

By permuting parts, write the type of X as AB, Y as AC, and U,V as BC. A would-be split charges XU and YV only. XY, XV, YU, UV are tight layer pairs, so their off-diagonal reds are already fixed by the two-layer pivot rule. In each line below, the first two edges of the indicated triangle are blue by those fixed pair patterns, forcing the third red:
    
    A_X C_Y, B_U C_Y  => A_X B_U
    A_Y B_X, A_Y C_U  => B_X C_U
    A_U C_V, B_X C_V  => A_U B_X
    A_U B_Y, B_Y C_X  => A_U C_X

These are four distinct off-diagonal reds on the pair XU, contradicting e(X,U)=1. Therefore the charged pair of types must be constant across the block.

## Uniqueness after the route is selected

Every same-type pair of layers is tight and fixed. Every cross-type pair belongs to a triple with one layer of each type. The following exact 18-bit check shows that on such a triple there are just three optimum palettes, one for each choice of charged pair. The explicit three sets of edge rules from the mixed-defect proof account for all three. Hence the global optimum is forced by the chosen minimum-product pair.

```js
const E=[], T=[];
for(let p=0;p<3;p++)for(let q=p+1;q<3;q++)
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)E.push([p,q,i,j]);
const lookup=(p,q,i,j)=>E.findIndex(e=>e.join()===[p,q,i,j].join());
const d=E.flatMap(([p,q,i,j],k)=>i===j&&i===p+q-1?[k]:[])
         .reduce((v,k)=>v|1<<k,0);
const F=E.flatMap(([p,q,i,j],k)=>i!==j?[k]:[]);
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)
 T.push(1<<lookup(0,1,i,j)|1<<lookup(0,2,i,k)|1<<lookup(1,2,j,k));
const results=[];
for(let t=0;t<1<<18;t++){
 if(t.toString(2).replaceAll("0","").length!==7)continue;
 let v=d;
 for(let i=0;i<18;i++)if(t>>i&1)v|=1<<F[i];
 if(T.every(z=>(z&v)!==0&&(z&v)!==z)){
  const cost=[-2,-2,-2];
  for(let k=0;k<27;k++)if((v>>k&1)&&E[k][2]!==E[k][3])
   cost[E[k][2]+E[k][3]-1]++;
  results.push(cost.join(""));
 }
}
if(results.sort().join()!=="001,010,100")throw Error(JSON.stringify(results));
```
