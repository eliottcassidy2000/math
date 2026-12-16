# One guard and one linear mass pool certify an anchored Gilbreath prefix

The [two-guard inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/5c5d515ac737a2dc03c6cac3eabfd3f8701ded1c/abstract-concepts/gilbreath-pooled-loss-two-guards.md) reconstructs arbitrary integer walls, and one guard need not do that. For the **odd** wall of the prime-2 cone, one zero guard nevertheless detects every departure from one. The data can be pooled into one integer, without squaring and without a height cap.

Let x_t be the original left-edge value at fold t, starting from the first row of prime differences. All x_t are odd: the entries strictly to their right are even, and adjacent absolute difference preserves this pattern. Prepend 0 to a second copy of the initial row. The original rows remain suffixes of the guarded rows at all depths. Let M'_t and M_t be the two row masses, and g_t=M'_t−M_t the one extra guard cell. Then
```
g_0=0,  g_(t+1)=|x_t−g_t|,  g_t≡t (mod 2).
```
For N original wall entries define the pooled difference P_N=sum_(t=1 to N) (M'_t−M_t). The sharp bound and equality test are
```
P_N ≥ ceil(N/2),
P_N = ceil(N/2)  iff  x_0=x_1=...=x_(N−1)=1.
```
Indeed g_t≥t mod 2 term by term. Equality forces every guard to take its least nonnegative parity representative. Adjacent least representatives 0,1 in either order require x_t=1: the 0→1 direction is immediate, and the 1→0 direction gives equality of the operands. Conversely x_t=1 throughout produces precisely the alternating baseline. Thus any failure creates an **irreversible positive excess in the pool**, even when the guard later returns to baseline.

This is sharp also as a sampling statement for odd input tapes to the guard recurrence (without imposing prime or fold realizability). Put g_t=t mod 2 except for any single omitted depth s>0, where it is two larger. Set x_t=g_t+g_(t+1). These are positive odd inputs, realize that guard tape, and include a violation of one. So no proper subset of individually sampled guard depths certifies all odd inputs. The pool succeeds because every depth contributes with the same positive sign. It reads two pooled row masses and their difference, not one raw guarded mass with an unknown unguarded baseline.

The [quadratic staggered-overlap certificate](https://github.com/eliottcassidy2000/math/blob/3ba4809ce5172b1131454d316e1ebc690ba74830/research/gilbreath-staggered-quadratic-overlap-wall-certificate.md) uses no padded copy. This is a linear alternative when a single zero-padded copy is available. It gives no upper bound on P_N for the actual infinite prime array, so Gilbreath remains open.

```js
let checked=0;
for(let n=1;n<=8;n++){
 for(let k=0;k<4**n;k++){
  let u=k,g=0,total=0,safe=true;
  for(let t=1;t<=n;t++){
   const x=1+2*(u%4);u=Math.floor(u/4);safe=safe&&x===1;
   g=Math.abs(x-g);total+=g;
   if(g%2!==t%2)throw Error('parity');
  }
  if((total===Math.ceil(n/2))!==safe)throw Error('certificate');
  checked++;
 }
 for(let miss=1;miss<=n;miss++){
  const g=Array.from({length:n+1},(_,i)=>i%2+(i===miss?2:0));
  const x=g.slice(1).map((v,i)=>v+g[i]);
  if(x.every(y=>y===1)||x.some((y,i)=>Math.abs(y-g[i])!==g[i+1]))throw Error('omission');
 }
}
if(checked!==87380)throw Error(checked);
```
