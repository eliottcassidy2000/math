# Exact two-address Pascal mask when the exclusive blocks are separated

This extends the [one-versus-many exact frontier](https://github.com/eliottcassidy2000/math/blob/eb29054c4a9031fc6ea5b567e30620554c34d3b1/research/gilbreath-pascal-mask-incomparable-single-exception.md). Work at zero width phase (width divisible by the dyadic duration) and strip shared bits using the [fixed-address factor rule](https://github.com/eliottcassidy2000/math/blob/9a9c2514ef2638f0a55856b285d39e7392d87666/research/gilbreath-pascal-joint-mask-fixed-address-factor.md). Suppose two incomparable edit addresses have exclusive blocks A and B of sizes a≤b, a≥1. Put Q=2^a+2^b−2.

* Every mask below Q on both boundaries uses at least min(2^a,b+1) edits on **each**.
* If b≥2^a−1, the exact nondominated frontier is (Q,0), (2^a,2^a), (0,Q), omitting a dominated pair. In particular, two-versus-three and all larger two-versus-b cases have mixed point (4,4). The two-versus-two outlier can buy (3,4) or (4,3) instead.

## A column that still sees the origin

In the terminal basis, view the target as a Boolean grid (rows are subsets of A, columns subsets of B). It is one on the two coordinate axes with their common origin deleted. Thus its nonzero columns are copies of e₀, and its zero column is 1+e₀. An incoming correction at (s,t) toggles the rectangle of supersets of s and t.

Suppose fewer than 2^a incoming edits are used. In any column, the induced correction g is a sum of fewer than 2^a row-upsets, so g cannot equal e₀: the row Pascal transform is invertible, and expressing e₀ in that upset basis requires every one of the 2^a row addresses. Every nonzero column therefore makes a nonnegative contribution to the change of terminal residual weight, namely f(g)=wt(g)−2g₀ (the only negative case would be g=e₀). In the zero column the change is instead −f(g(0)).

If no edit has B-address empty then g(0)=0, so there is no gain. Otherwise, with at most b incoming edits, fewer than b nonempty B-addresses can be present. Some singleton column is not one of those addresses; no nonempty address is a subset of that singleton. Its correction is exactly g(0), hence its cost alone cancels the possible gain at the zero column. This proves the lower bound. The tensor Pascal involution swaps the bases and fixes this target, so the same bound holds with the two boundaries interchanged.

The pure cost is Q in either basis from the target's two punctured axes. The target is also the sum of one row-axis term costing 2^a in the incoming basis and one column-axis term costing 2^a in the terminal basis (take the better assignment of the two summands). Thus the bound is sharp in the claimed range. While a balanced exception can save a bit by using crossed matches between the exclusive blocks, a large enough block always has a singleton column that certifies the cost of the common seam. This concerns binary trace masks, not realization by integer carries or actual prime words.

## Small exact checks
```js
function small(a,b){const L=2**(a+b),A=(1<<a)-1,B=L-1-A,all=(1n<<BigInt(L))-1n;
const ar=[];let T=0n;for(let j=0;j<L;j++){if((!(j&A))!==(!(j&B)))T|=1n<<BigInt(j);let z=0n;for(let k=0;k<L;k++)if((j&k)===j)z|=1n<<BigInt(k);ar.push(z);}
const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};let out=[];
for(let k=0;k<=4;k++){let best=L,x=[];function f(start,depth,Z,ix){if(!depth){let w=pop(T^Z);if(w<best){best=w;x=ix;}return;}for(let j=start;j<L;j++)f(j+1,depth-1,Z^ar[j],[...ix,j]);}
f(0,k,0n,[]);out.push([best,x]);}return out;}
const actual=[2,3,4].map(b=>small(2,b).map(x=>x[0])); const expected=[[6,7,6,4,3],[10,11,10,10,4],[18,19,18,18,4]]; if(JSON.stringify(actual)!==JSON.stringify(expected))throw Error(JSON.stringify(actual)); console.log(actual);
```
