# Exact mixed-fault adaptive budgets for the actual-prime shallow apex

For the promised [eight actual prime windows mod 30,030](https://github.com/eliottcassidy2000/math/blob/1e22a1df4d59ee21d531ddc0bdd0edb6d84916d2/research/cauchy-gilbreath-actual-prime-switch-cube-common-mod30030.md), the following costs recover the depth-six apex from named cells of depth at most four. No cell is queried twice. Wrong replies are silent; erasures are announced. Each row lists exact worst-case **adaptive** costs, starting with zero erasures.
```
silent wrong replies | adaptive costs (in order of announced erasures)
0                    | 2, 3, 4, 5, 7, 8, 9, 10
1                    | 5, 6, 8, 9, 10, 11
2                    | 8, 10, 11, 12
3                    | 12, 13
```
Higher budgets than those listed in each row are impossible. In particular one wrong reply plus one erasure costs **six adaptive cells versus eight fixed**. This extends [Weil's erasure-only shallow-cell result](https://github.com/eliottcassidy2000/math/blob/9d4e3bd91540ff8e1207be0fc6e74bbf89be052a/research/weil-gilbreath-actual-prime-cube-shallow-apex-fault-budgets.md), not the separate 1440 synthetic phase-column problem.

The Lucas array gives 2,4,3,4,3,3 available cells with masks 1,…,6. A cell returns its mask-product with the input word over F₂, after subtracting a known affine offset. A constant cell is useless; out-of-palette values can be mapped to bits and cannot increase the number of lies against the true input. The target mask is 7. Keep for each word its remaining lie budget b[w] (−1 if impossible), along with the common erasure budget and the count of unused cells of each mask. An answer reduces remaining budget by one exactly for the words whose bit disagrees; an erasure updates only the common budget.

Any opposite-parity pair of still possible words w,v is inseparable if at most e+b[w]+b[v] unused cells distinguish it. Erase up to e disagreements and divide the remaining ones between their two lie budgets. This builds a common transcript on the whole unused bank, valid against any adaptive strategy. If no pair satisfies this obstruction, reading the entire remainder succeeds. A query with a feasible non-erased answer leaving every word budget unchanged can be discarded from the minimization: the adversary can give that answer, using up a cell without changing the state, and retaining that cell unused cannot hurt.

## Exact replay

```js
const par=x=>(x^(x>>1)^(x>>2))&1,C=[2,4,3,4,3,3],memo=new Map();
function F(c,b,e) {
  let P=0;
  for(let w=0;w<8;w++) if(b[w]>=0) P|=1<<par(w);
  if(P!==3)return 0;
  const ds=Array.from({length:8},(_,u)=>c.reduce((s,n,i)=>s+n*par((i+1)&u),0));
  for(let w=0;w<8;w++)if(b[w]>=0)for(let v=w+1;v<8;v++)
    if(b[v]>=0&&par(v^w)&&ds[v^w]<=e+b[w]+b[v])return 99;
  const key=c.join("")+":"+b.map(x=>x+1).join("")+":"+e;
  if(memo.has(key))return memo.get(key);
  let best=99;
  for(let i=0;i<6;i++)if(c[i]){
    const cc=c.slice();cc[i]--;
    const a0=b.map((x,w)=>Math.max(-1,x-par(w&(i+1))));
    const a1=b.map((x,w)=>Math.max(-1,x-(1^par(w&(i+1)))));
    if(String(a0)===String(b)||String(a1)===String(b))continue;
    let cost=e?F(cc,b,e-1):0;
    if(cost+1>=best)continue;
    for(const a of [a0,a1])if(a.some(x=>x>=0)){
      cost=Math.max(cost,F(cc,a,e));
      if(cost+1>=best)break;
    }
    best=Math.min(best,cost+1,99);
  }
  memo.set(key,best);
  return best;
}
const want=[[2,3,4,5,7,8,9,10],[5,6,8,9,10,11],[8,10,11,12],[12,13]];
for(let t=0;t<4;t++) {
  const got=Array.from({length:want[t].length+1},(_,e)=>F(C,Array(8).fill(t),e));
  if(String(got)!==String(want[t].concat(99)))throw Error(String(got));
}
if(F(C,Array(8).fill(4),0)!==99)throw Error("four lies");
```

The fixed comparison is 2(e+2t+1) cells whenever e+2t+1≤8: each query separates exactly two of the four odd contrasts, and each complementary Fano pair separates all four once. There are eight disjoint complementary pairs in the actual named bank. The worst opposite parity distance on the entire bank is eight.

The [Fano routing carrier](https://github.com/eliottcassidy2000/math/blob/0a6e958bb50ecff1e6d4f9e2b66f4c62b43d308b/05-knowledge/results/creation_fano_20260925.md) supplies the six visible addresses; the [named phase-erasure repair](https://github.com/eliottcassidy2000/math/blob/cc6dc34dacf15dbd9ab355d56196e96f10aa1774/research/gilbreath-1440-apex-single-residue-erasure-eight-vs-sixteen.md) motivates keeping the transcript rather than averaging over fixed banks; [mixed quadratic-apex faults](https://github.com/eliottcassidy2000/math/blob/a7bd7223546973abdbd718ac4308ab5942e45678/research/gilbreath_quadratic_apex_mixed_error_erasure_exact_budget_20261214.md) separates silent faults and erased coordinates. A shallow cell is one supplied read under the promise, not one prime query, and the leading-one conjecture is untouched.
