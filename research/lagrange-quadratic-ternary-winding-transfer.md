# Winding three has a quadratic-size signed transfer

The [twisted rainbow-word characterization](https://github.com/eliottcassidy2000/each-problem/commit/c96153f29f21ae76862cb1d6166282efdc38ce0c) has an exact transfer on at most **(k−1)(k−2) states per support mark**, with at most three outgoing entries per state, over ℤ[t]/(t³−1). This is a quadratic-size state chart, not a claim of quadratic time to compute the trace by generic arithmetic.

Let the k support positions be x_i, extended by x_(i+k)=x_i+N, where N=2m+1. Immediately after processing x_i, normalize its color to 0. The state (u,v) records the ages in support indices of the latest occurrences of relative colors 1 and 2. Age of relative color 0 is zero. The ages u and v are distinct and in 1,…,k−1. Keep the total color shift in the coefficient ring rather than retaining an initial index for each color.

A row may advance only if
```
x_(i+1) − x_i ≤ m,
x_(i+1) − x_(i−u) ≤ m,
x_(i+1) − x_(i−v) ≤ m.
```
These inequalities test the final entire integer window of width m before the next mark. All windows ending from x_i to x_(i+1)−1 then contain the three last occurrences: moving the right endpoint left within this range cannot remove any of the three, and only moves the left endpoint left. Conversely the final test is necessary.

If the next mark uses relative color c, normalize its color to zero again. The exact transitions are
```
c=0: (u,v) → (u+1,v+1),  weight 1
c=1: (u,v) → (v+1,1),    weight t
c=2: (u,v) → (1,u+1),    weight t²
```
Discard ages ≥k. Thus all three forgotten first-occurrence indices are replaced by a two-age register and one cumulative shift in the coefficient ring.

For the sequence of row matrices M₀,…,M_(k−1) the number of winding-three cycles is
```
[t²] tr(M₀ M₁ ⋯ M_(k−1))   in ℤ[t]/(t³−1).
```
The trace closes relative ages; the exponent 2 enforces the literal absolute color change −1 after a turn. To see no spurious closed walk is counted, restore absolute colors starting with color 0 at x₀. Any previous occurrence recorded in the initial state must be replaced by a true occurrence within the k steps, since otherwise its age reaches k. Hence the final ages are the true ones forced by the restored word, and trace closure glues them to the preceding period with the required twist. Conversely each legal word normalized at x₀ gives exactly one diagonal walk. The global three-color translation has already been removed, so no factor of three is divided after evaluating the matrix.

The retained-age argument extends to winding q: q−1 ordered distinct ages, and edge labels in ℤ[t]/(t^q−1) with coefficient t^(q−1) on the trace. At q=3 this is the requested quadratic register, distinct from the [three-entry adjacency chart](https://github.com/eliottcassidy2000/math/commit/0be0db5247e7b93213a1514b35a015755ba940cb) which instead extracts a squarefree coefficient. Checks: 868 named support cases matched literal Hamilton-cycle winding counts.

Archive lenses: [Lucas versus Mersenne returns](https://github.com/eliottcassidy2000/math/commit/3e81b8657650234674de4893aa3acfe6108a29ac), [gap-race walls](https://github.com/eliottcassidy2000/math/blob/b432c9df5bfea9fa22b8f80a87c0b21303e083b4/05-knowledge/hypotheses/HYP-1995-lrc-exact-gap-race-wall-ledger.md), and [shared-endpoint pieces](https://github.com/eliottcassidy2000/math/commit/15fcf38e15836b9bcb7b661e0f108e28ec0ae943). The essential distinction is between return of relative ages and return with the prescribed color twist.

## Replay

```js
function ternary(N,S){
 const k=S.length,m=(N-1)/2;
 const x=i=>{const j=(i%k+k)%k;return S[j]+N*(i-j)/k;};
 const step=Array.from({length:k},(_,i)=>Array.from({length:k},(_,d)=>x(i+1)-x(i-d)<=m));
 let ans=0n;
 for(let U=1;U<k;U++)for(let V=1;V<k;V++)if(U!==V){
  const start=3*(U*k+V);
  let dp=new Map([[start,1n]]);
  for(let i=0;i<k&&dp.size;i++){
   let next=new Map();
   function add(u,v,e,c){if(u>=k||v>=k)return;let j=3*(u*k+v)+e;next.set(j,(next.get(j)||0n)+c);}
   for(let [j,c]of dp){let z=Math.floor(j/3),e=j%3,u=Math.floor(z/k),v=z%k;
     if(!step[i][0]||!step[i][u]||!step[i][v])continue;
     add(u+1,v+1,e,c);add(v+1,1,(e+1)%3,c);add(1,u+1,(e+2)%3,c);
   }
   dp=next;
  }
  ans+=dp.get(start+2)||0n;
 }
 return ans;
}
```
