# A fixed extra sieve cannot erase the depth-six two-offset component

The [one-parity depth-six result](https://github.com/eliottcassidy2000/math/blob/ae716cbd4a0b83c0400a39588c044bdde33f88bf/research/littlewood-gilbreath-depth-six-one-parity-bit-two-offset-bound.md) shows that 60 exceptional mod-15 components require two possible offsets in its potential read. One can force a progression when the stride misses a fixed prime. But there is also a useful negative result: **for any finite collection of additional sieve primes, one and the same exceptional component can survive intact**, with two genuinely distinct offsets at every cyclic phase. Even the numerical hot-cutoff test can be retained. This is a wheel obstruction, not a prime-run counterexample or a lower bound about actual primes.

## Where a fixed prime does help

Suppose sampled marks have the form a+jS+e_j with two allowed offsets. If p∤S, one of the offsets is eliminated on one full phase modulo p, except when the marked prime equals p itself. If both offsets are eliminated there, then long runs are impossible. Otherwise that phase gives an actual prime arithmetic progression of stride pS after dropping the possible exceptional mark. Its length is O(log(2+pS)): use the smallest prime not dividing pS and the fact that any residue-zero index must represent that prime itself to survive. Thus this improves the quadratic logarithm to one logarithm on a two-offset phase whose stride avoids any one bounded prime. It does not cover the case in which the stride is divisible by every fixed sieve prime that has been chosen.

## A component in which this second case can always occur

In the exact mod-15 replay from the linked note, at B=0 and H=13 modulo 15 and output parity index 0, one 237-state, 374-edge component has period 8 and cycle means (1/2,1). Here parity index is the replay's label computed at H=100: the actual output parity for this component is H modulo 2. Each of its eight phases has two pair potentials, and the upper-band potential is constant within each phase; the two within-band potentials are distinct. The full labeled component uses 366 different seven-gap windows. For sufficiently large H their sixth absolute differences are H plus one of

    −18, −16, −14, −12, −10, −8, −6, −4, −2, 0, 2.

In particular every window is hot and the output parity is common. To check the symbolic assertion it is enough to evaluate at H=10000: the upper-band coefficient at every intermediate row is 0 or 1, the integer offset remains bounded in absolute value by 2^(6+1), and each comparison with unequal band coefficients then has fixed sign for every H>256.

Now fix arbitrarily many further primes p≥7. For each choose B=−1 and H=0 modulo p, retaining the original B,H modulo 15. In the replay write a gap letter g∈{0,…,5}; the true prime increment is 2(B+H [g≥3]+g mod 3). It reduces to 2(g mod 3)−2 at these extra primes. On this component that increment is an integer potential difference. Relative to one root, its values form the five-element set {−6,−4,−2,0,2}; changing the root just translates it. Because p≥7, one can choose the root mark modulo p to avoid every forbidden translate. All vertices and internal edges now survive the p sieve, not just some cycle. CRT chooses common positive B,H and starting mark, with H arbitrary large and the start odd. Every walk then gives an increasing tape of marked integers coprime to the finite prime bank. The full component survives each extra wheel, including both offsets in every cyclic phase. This obstructs arguments that would eliminate all exceptional components by adding a *fixed* finite bank and demanding a singleton phase of the same potential read.

## Reproduce the component check

In the linked JavaScript replay, insert this hook immediately after computing m. The same note gives all graph conventions. No independent SCC enumeration or prime search is required beyond its code.

```js
if(m===2 && b===0 && h===13 && rr===0 && list.length===237){
  const index=new Map(Z.map((v,i)=>[v,i]));
  const E=Z.map(v=>{
    const targets=[];
    for(let j=head[v];j>=0;j=nx[j])if(id[arc[j]]===i)
      targets.push(index.get(arc[j]));
    return [(v/(firstDiv*Q))|0,targets];
  });
  const pot=new Map([[0,0]]), queue=[0], offsets=new Set(), words=new Set();
  for(let k=0;k<queue.length;k++){
    const v=queue[k];
    const q=pot.get(v)+2*(E[v][0]%3)-2;
    for(const u of E[v][1]){
      if(!pot.has(u)){pot.set(u,q);queue.push(u);}
      else if(pot.get(u)!==q)throw Error("not a potential");
      let w=[E[v][0],E[u][0]],z=u;
      while(w.length<7){z=E[z][1][0];w.push(E[z][0]);}
      words.add(w.join(""));
      let a=w.map(x=>x%3+10000*(x>=3));
      for(let d=6;d>0;d--)for(let k=0;k<d;k++)a[k]=Math.abs(a[k+1]-a[k]);
      offsets.add(a[0]-10000);
    }
  }
  const V=[...new Set(pot.values())].sort((x,y)=>x-y);
  const O=[...offsets].sort((x,y)=>x-y);
  if(T1===8 && ph.every(x=>x.size===2 &&
       new Set([...x].map(z=>z.split(",")[0])).size===1) &&
     E.reduce((n,v)=>n+v[1].length,0)===374 && words.size===366 &&
     JSON.stringify(V)==="[-6,-4,-2,0,2]" &&
     JSON.stringify(O)==="[-18,-16,-14,-12,-10,-8,-6,-4,-2,0,2]")
       acc.finiteWheelWitness=true;
}
```

Assert that the flag is set. In the replay the letter at each state is its first letter; neighboring states shift by one letter, so every internal arc has been checked on its seven-letter window even though an arbitrary further tail is used to reconstruct it. This proof distinguishes local mod-prime admissibility from actual consecutivity and does not derive the two-band or parity hypotheses from Gilbreath's leading wall.
