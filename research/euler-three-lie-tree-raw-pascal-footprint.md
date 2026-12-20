# One spare toggle is not one spare raw site

The [published twelve-query, three-lie policy](https://github.com/eliottcassidy2000/math/blob/04562943694afab7a5699ec59f33764db9d6c5de/research/shannon-gilbreath-pascal-three-lies-one-spare-twelve-sharp.md) uses the four marked toggles and one arbitrary spare toggle. Under the **actual lower-triangular** Pascal map its raw-coordinate footprints are as follows. This profiles that fixed decision tree across all placements of the one spare, not an optimum over other trees.

| Spare toggle | Distinct raw sites used by the tree | Max raw fan-in | Worst path coordinate incidences | Worst path total span |
|---:|---:|---:|---:|---:|
| 1 | 8 | 8 | 56 | 94 |
| 5 | 9 | 8 | 58 | 94 |
| 6 | 10 | 10 | 64 | 94 |
| 7 | 10 | 10 | 66 | 96 |
| 8 | 12 | 12 | 80 | 101 |
| 9 | 8 | 8 | 56 | 100 |
| 10 | 8 | 8 | 56 | 94 |
| 11 | 8 | 8 | 56 | 99 |

Spare 1 or 10 attains all four minima simultaneously for this tree. Both use just raw coordinates {1,2,3,4,9,10,11,12}. By contrast the apparently neighboring spare toggle 8 imports the entire middle block and forces 12 raw sites. Partial order on toggle indices is not a proxy for a cheap physical pool after lifting.

## Exact lift and replay

In one-based raw and toggle coordinates, a selected toggle t contributes the subset-ideal sum of raw positions j+1 with j a submask of t−1. XOR those supports, rather than taking their union, to obtain the physical pool corresponding to a toggle mask. This is the transpose on the *linear query*, not a transpose on the tape map. The table was computed by replaying all 300 marked/bad worlds and every fault subset of size at most three, stopping at each actual leaf. For brevity reuse the variable `tree` from the linked proof:
```js
const pop=x=>x?1+pop(x&(x-1)):0;
function lift(q,S){
 let a=0;
 for(let i=0;i<S.length;i++)if(q>>i&1)
  for(let j=S[i]-1;;j=(j-1)&(S[i]-1)){a^=1<<j;if(!j)break;}
 return a;
}
const P=d=>Array.from({length:12},(_,i)=>pop(lift(1,[i+1])&d)%2<<i)
 .reduce((a,b)=>a|b,0);
const W=Array.from({length:4096},(_,i)=>i).filter(d=>pop(d)<4).concat(2062);
for(let o of [1,5,6,7,8,9,10,11]){
 const S=[2,3,4,12,o],M=Array.from({length:32},(_,q)=>lift(q,S));
 let N=[0,0,0,0,0];
 for(let d of W){
  const X=P(d)^P(2062);
  function f(z,k,c,q,w,m,s,u){
   if(!z){
    if((c<=3)!==(d===2062))throw Error([d,o]);
    N=[N[0]|u,Math.max(N[1],q),Math.max(N[2],w),Math.max(N[3],m),Math.max(N[4],s)];
    return;
   }
   const v=M[z[0]],a=pop(v),b=(32-Math.clz32(v))-(31-Math.clz32(v&-v)),y=pop(X&v)%2;
   f(z[y+1],k,c+y,q+1,w+a,Math.max(m,a),s+b,u|v);
   if(k<3)f(z[2-y],k+1,c+1-y,q+1,w+a,Math.max(m,a),s+b,u|v);
  }
  f(tree,0,0,0,0,0,0,0);
 }
 console.log([o,pop(N[0]),N[1],N[3],N[2],N[4]]);
}
```
The result is geometrical bookkeeping on a proved parity decision tree, not a bound on raw prime-gap queries.
