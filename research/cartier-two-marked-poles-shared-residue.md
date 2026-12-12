# Two marked Cartier poles in the same residue: an exact sharing law

Let $p$ be odd and let $a,b\in1+p\mathbb Z_p$ be distinct, with
$$w=v_p(a-1)=v_p(b-1),\qquad \delta=v_p(a-b)-w\ge0.$$
The argument also applies at $p=2$ for $w\ge2$. Consider one monic reciprocal bank $F(Y)$ of degree $r\ge2$, with unit roots and both marked factors $Y-a,Y-b$. We seek the largest threshold $L$ such that all its evaluations on **both** positive Cartier pole orbits have valuation at least $L$. No splitting assumption is needed for the upper bound.

## Exact test

For a target $L$, put $m=r-2$ and $B=rw+m$. Repeat:
1. If $B\ge L$, succeed.
2. Otherwise set $c=1$ if $B+\delta\ge L$, and $c=2$ if not.
3. If $m<c$, fail. Otherwise replace $m$ by $m-c$ and then $B$ by $B+m$.

This takes $O(r)$ steps per candidate threshold; the best $L$ is found by integer bisection. To attain it, store one or both actual pole values at each successive level, as dictated by the test. All surplus roots can be placed at the level where the test succeeds.

For $\delta=0$ the answer is
$$rw+\sum_{i=0}^{r-1}\lfloor i/2\rfloor.$$
For sufficiently close poles the answer saturates at
$$rw+\binom{r-1}{2},$$
reached as soon as $\delta\ge\binom{r-2}{2}$. For instance, with $r=6,w=1$ the optima at $\delta=0,1,\ldots,6$ are $12,13,13,13,14,15,16$. Dividing the requested precision $e$ by the optimum and rounding upward gives the best number of common denominator powers for the two marked simple reads.

## Proof

Write $A_i=a^{p^i}$ and $C_i=b^{p^i}$. They have depths $w+i$ from 1, and the distance valuation within each pair is $w+i+\delta$, by the elementary power-valuation identity. Between levels the distance valuation is exactly the smaller depth.

Any root of a competing bank can be projected to a node of this two-node-per-level tree without decreasing its valuation against **any** test node. If its depth misses the lattice of levels, round it up to the next level: distances to tests at different depths are minima, and equality of depths only increases the lower bound. For the root 1, use any sufficiently deep level only for a finite set of tests, or retain it as a root parked at infinity during the argument. If the depth is $w+i$, move to whichever of $A_i,C_i$ is closer. This preserves or improves the other distance by ultrametricity, and leaves distances to all other levels unchanged. The exact marked roots stay in place. This domination applies root by root over an algebraic closure, so it also supplies an upper bound for ramified banks; the constructive answer itself splits.

Given $n_i$ projected roots at level $i$, the baseline at that level is
$$B_i=rw+\sum_{j=0}^{i-1}\left(r-\sum_{\ell=0}^j n_\ell\right).$$
It is the sum of the smaller depths from the test to each root, before awarding the extra same-level bonus or the infinite value of an exact match. If no pole is stored there, the worst valuation is $B_i$. If just one distinct pole is stored, the other sees $B_i+n_i\delta$. With both stored neither can fail. At level zero exactly the two required roots suffice. Additional roots there can be postponed without hurting any later test.

Before $B_i$ reaches $L$, a single root suffices exactly when $B_i+\delta\ge L$; otherwise any feasible bank needs at least two, and two optimal roots cover both. Taking the minimum is safe: inductively any other feasible bank has stored at least as many roots at each previous level, and thus has no larger baseline at the present level. It cannot improve the required minimum number of roots there. Once the baseline reaches $L$ it never drops, so future tests impose no additional demand. This also justifies treating any roots at infinity as merely unspent slots.

At $\delta=0$ every level before success consumes two roots. Placing roots in pairs at consecutive levels, with at most one left over, gives the displayed sum. With any bonus, every active level consumes at least one root, so the best possible baseline is obtained by using just one at each successive positive level. It reaches $rw+\binom{r-1}{2}$. This schedule passes the first (and hence every) active level at that target if $\delta\ge\binom{r-2}{2}$.

## Relations to the discussion

- [Fermat’s additive law for distinct residue orbits](https://github.com/eliottcassidy2000/math/blob/3b307450286b7f8ac4204f2f9cd1f13b54465959/05-knowledge/results/fermat_cartier_residue_orbit_degree_budget_20261212.md) motivates the complementary case: the two reads share a residue at every stride, so their minimum degrees cannot be priced independently.
- [The irreducible-factor-profile result](https://github.com/eliottcassidy2000/math/commit/0e537f88e04a8520b50b57467083e886f8d0c26c) used the first missing depth. Here the state needs one more local bit of information: a depth can be empty, occupied on one side, or covered on both sides.
- [The indexed hub comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797064836702539) prompted keeping the two tests at a shared shell separate until coverage is decided. The construction is a local Frobenius register law, not an absolute shtuka, a prime-gap result, or a tournament identity.

The replay checks the greedy rule against 134,673 finite projected assignments across 231 parameter sets.

```js
function replay(){
function possible(r,w,d,t){
 let b=r*w+r-2,m=r-2;
 for(;;){
  if(b>=t)return true;
  const c=b+d>=t?1:2;
  if(m<c)return false;
  m-=c;b+=m;
 }
}
function brute(r,w,d){
 let max=-1,checked=0;const n=r+1,a=[2];
 function go(m,i){
  if(i===n+1){
   if(m)return;
   let b=r*w,best=Infinity,used=0;
   for(let j=0;j<=n+1;j++){
    const x=a[j]||0;used+=x;
    if(x<2)best=Math.min(best,b+d*x);
    b+=r-used;
   }
   max=Math.max(max,best);checked++;
   return;
  }
  for(let x=0;x<=m;x++){a[i]=x;go(m-x,i+1);}
 }
 go(r-2,1);return [max,checked];
}
let tests=0,configs=0,examples=[];
for(let r=2;r<=8;r++)for(let w=1;w<=3;w++)for(let d=0;d<=10;d++){
 const [opt,c]=brute(r,w,d);configs+=c;
 if(!possible(r,w,d,opt)||possible(r,w,d,opt+1))throw Error("optimal");
 if(d===0&&opt!==r*w+Array.from({length:r},(_,i)=>Math.floor(i/2)).reduce((a,b)=>a+b,0))throw Error("separated");
 if(w===1&&r>=5&&d<=6)examples.push([r,d,opt]);tests++;
}
return {tests,configs,examples};
}
console.log(replay());
```
