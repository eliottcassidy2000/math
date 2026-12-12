# Rule 30: a spatial period drop is a synchronized collision in temporal pruning

On a fixed finite ring let the age of a row be the maximum length of its backward chain, with infinite age if it lies on a temporal cycle. Age zero rows are the initial Garden-of-Eden rows. If a mixed row has primitive period p, its inverse p-block is a map on four two-bit boundary states. A mixed period has both symbols, so at a 01 seam the two successive inverse maps leave at most two states in the image. Thus the cyclic states of the whole return are either fixed or form one transposition, never both. The fixed states give phase-distinct same-period parents. The transposition gives two labeled parents of primitive period 2p on an even multiple of p, exchanged by translation through p sites, and no parent on an odd multiple. In particular the parents of every genuine spatial-period drop with mixed output are precisely two phase twins. They have identical backward depth counts, not just equal age, since translation conjugates their rooted inverse graphs.

This connects [the zero-basin period tower](https://github.com/eliottcassidy2000/math/blob/49afafb58d3b1892250d9d5b376afc01fa2c2452/05-knowledge/results/shannon_rule30_zero_basin_exact_period_tower_20261212.md) with [the additive image-deficit law](https://github.com/eliottcassidy2000/math/blob/d710f79e891cb71c4fb9c32382460cdfa2da7504/05-knowledge/results/gauss_rule30_twelve_step_image_deficit_and_exact_second_correction_20261212.md). If a phase-twin pair has finite age t, it causes a simultaneous collision in the next deficit correction at that same t. Two Garden-of-Eden rows do not collide after one step, but that distinct statement does not persist through the pruning.

In fact, in any finite deterministic map let a_t be the number of age-t objects, and c_t(y) the number of age-t parents of y. Then
```
a_t - a_(t+1) = Σ_y (c_t(y)-1)_+ + #{ y : c_t(y)>0, age(y)>t+1 }.
```
Every age-(t+1) state has an age-t parent. Others reached from age t have higher age (including infinite age). The first sum measures simultaneous collisions, the second the loss of a short arm under a longer one. In particular increments of cumulative image deficit are nonincreasing.

## One phase pair at three scales

Read the displayed rows in site order. The period-four row `1100` has period-eight twin parents `01101000` and `10000110`, rotations four sites apart. Their common age is **1, 91, 346** on widths **8, 16, 32**. Each value holds on every *odd multiple* of that width. This is the same marked pair, not three independently optimized examples. At width 8 their unique parents are `00110000` and `00000011`, both missing, so the nonconstant synchronous collision is already present at age one.

The odd-multiple statement applies to all backward counts in this example. A mixed row's primitive period can only stay fixed or double backwards. All ancestry in a ring of width n thus uses only allowed periods p times a power of 2 dividing n. Repeating labeled rows between widths with the same allowed powers preserves all arrows and reverses by taking the shortest repeating block of the smaller ring's width. Equivalently, each primitive ancestor necklace contributes its primitive period many labeled copies to all such rings.

## Replay

Use the reverse local map with state (x_i,x_(i+1)), encoded by two bits: on reading target bit b, replace the state by (b XOR (x_i OR x_(i+1)), x_i). The displayed recurrence exhausts the inverse necklaces, dividing only by translations, which commute with Rule 30. If a reachable cycle occurred, the reported finite age would not follow; the replay explicitly checks that no seen necklace returns at another depth. Same-depth duplicate necklaces are harmless.

```js
function inv(y){
 const n=y.length,out=[];
 for(let a=0;a<2;a++)for(let b=0;b<2;b++){
  const x=Array(n);x[0]=a;x[n-1]=b;
  for(let i=n-1;i>=2;i--)x[i-1]=Number(y[i])^(x[i]|x[(i+1)%n]);
  if((x[0]^(x[1]|x[2]))!==Number(y[1]))continue;
  if((x[n-1]^(x[0]|x[1]))!==Number(y[0]))continue;
  out.push(x.join(""));
 }return out;
}
function normal(w){
 const n=w.length;
 for(let d=1;d<n;d++)if(n%d===0&&w===w.slice(0,d).repeat(n/d)){w=w.slice(0,d);break;}
 let a=w;for(let j=1;j<w.length;j++){const x=w.slice(j)+w.slice(0,j);if(x<a)a=x;}return a;
}
function search(w,n){
 let layer=new Set([normal(w)]),age=-1,seen=new Set();
 while(layer.size){
  const Q=new Set();
  for(const x of layer){if(seen.has(x))throw Error("cycle");seen.add(x);}
  for(const y of layer)for(const x of inv(y.length*2<=n?y+y:y))Q.add(normal(x));
  layer=Q;age++;
 }
 return [age,seen.size];
}
if(inv("11001100").sort().join()!=="01101000,10000110")throw Error("named twins");
for(const [n,h,b] of [[8,1,2],[16,91,92],[32,346,370]])
 if(search("01101000",n).join()!==[h,b].join())throw Error("pruning");
```

These are ring-row results, not a fixed single-seed center-column statement.
