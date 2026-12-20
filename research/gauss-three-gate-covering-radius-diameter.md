# Covering radius of three binary bridge gates

In the independent comparison-cube model of [the three-gate detour tradeoff](https://github.com/eliottcassidy2000/math/blob/d703ad13cfac3918b0857577cad6f10139772af6/research/gauss-three-bridge-gates-no-detour-versus-radius.md), let S be any three gates in the m-cube and let d be their diameter in Hamming distance. **The worst detour is exactly twice the covering radius, and that radius is m−ceil(d/2).** This depends only on the longest pair distance, although the no-detour probability uses all three distances. In particular, a triple is minimax exactly when its diameter is m, or when m is even and its diameter is m−1 as well. 

## Proof

A worst face can be taken as a full assignment because replacing a face by any vertex in it cannot decrease its distance to any gate. The largest pair distance d alone supplies an upper bound: for any cube vertex its distances to the two endpoints of this pair sum to at most 2m−d.

For the reverse direction discard the h coordinates common to all three gates, setting them opposite to their common value for the eventual witness. Of the remaining coordinates, a>=b>=c isolate gates A,B,C, respectively, so d=a+b. Set every C-type coordinate to its singleton value (the value in C) and every B-type coordinate to its singleton value. In A-type coordinates, move floor((a−b)/2) bits away from their singleton value. Now the distances to A and B differ by at most one and sum to a+b+2c. The distance to C is a+b−floor((a−b)/2), at least floor((a+b+2c)/2) because b>=c. Restoring the h common coordinates proves the lower bound.

Consequently the worst-case optimizer cannot be inferred from the zero-detour optimizer, which balances the singleton counts. This is an abstract finite covering theorem, not an assertion that a larger Gold32 bridge chart exists.

## Replay
```js
for(let m=2;m<=7;m++){
 const N=1<<m,pop=x=>{let r=0;for(;x;x&=x-1)r++;return r};
 for(let a=1;a<N;a++)for(let b=a+1;b<N;b++){
  let d=Math.max(pop(a),pop(b),pop(a^b)),R=0;
  for(let x=0;x<N;x++)R=Math.max(R,Math.min(pop(x),pop(x^a),pop(x^b)));
  if(R!==m-Math.ceil(d/2))throw Error([m,a,b,d,R]);
 }
}
```
