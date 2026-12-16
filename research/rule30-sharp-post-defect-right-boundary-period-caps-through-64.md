# Sharp post-defect Rule 30 right-boundary clock cutoffs through 64

**Proved by a finite exhaustive graph with sharp witnesses, uniform over all finite seeds.** Align on the rightmost live site and write u_t(j) for the bit j cells to its left, measured in the moving frame. Let d≥2 be the first depth where the time-zero bits at depths d−1,d are equal. For every P in the table, the prefix through depth d+h can still return after P ticks, but no seed with first defect d can return after P ticks through depth d+h+1.

| P | reachable ordered temporal column pairs | exact h | one initial continuation attaining h (phase fixed) |
|---:|---:|---:|:---|
| 2 | 1 | 0 | empty |
| 4 | 3 | 1 | 0 |
| 8 | 15 | 3 | 000 |
| 16 | 31 | 4 | 0000 |
| 32 | 1055 | 14 | 00100100011110 |
| 64 | 85887 | 103 | 0010001110101001001010111000100110110000000000011111001101011111111100101011111111110010111100101001110 |

In particular the 128-tick phase bit occurs by depth d+104 even if arbitrary other seed bits are supplied beyond d. The 64-tick maximum is attained, with least period 64 at the last permitted depth. These caps allow arbitrarily long alternating stretches *before* d. They do not rule out persistent periods above 64 for an infinite seed or address the fixed center. For the single-live seed, the same statement applies with d=2, though the sharp witness for the extremal class need not be that seed.

## Exact graph reduction

The right-moving update is u_(t+1)(j)=u_t(j) XOR (u_t(j−1) OR u_t(j−2)). Depth zero is constantly one; depths one and two always toggle. Inductively each next column toggles whenever its two alternating parents are complementary. Thus every column from one through d toggles. The two columns at d−1,d are the same alternating temporal word, not complements. Its phase is irrelevant to the graph: rotating time by one conjugates the two starts and preserves path lengths.

Fix an even P. Given the last two temporal columns (a,b), regarded as P-bit words, the next column c must solve c(t+1) XOR c(t)=(a OR b)(t) cyclically. It has no solution when the right side has odd parity, and exactly two complementary solutions otherwise, indexed by the next seed bit c(0). This is both necessary and sufficient: propagation with the chosen starts reproduces the periodic columns exactly, and any finite prefix may be completed by zeros without changing its columns. Thus the longest legal continuation of the defect is the longest directed path from (a,a), a alternating. The six reachable graphs are acyclic by topological deletion. The maximum path witnesses give the lower bounds. At maximal permitted depth the actual period is P: if it were ≤P/2 adding one more bit could at most double it, contrary to impossibility of P at the next depth. The actual period at that next depth is 2P by the same triangular rule.

The [right-boundary odometer](https://github.com/eliottcassidy2000/math/blob/c1ce711ca33a30fb6fe18f376628256419f386df/research/rule30_fixed_finite_seed_right_boundary_odometer_20261215.md) gave a bound from the opposite physical edge, in terms of total seed span. Here the reference is the first local defect, so adding arbitrary distant seed bits cannot delay these phase marks. The [Pascal transfer](https://github.com/eliottcassidy2000/math/blob/bd562cddd6af05ba2e38f2c9fa3433616714bc19/research/rule30_phase_mark_density_half_pascal_transfer_20261215.md) gives lower bounds on distance between bursts; this graph gives exact finite upper caps on waiting after the first defect.

## Reproduction (Node.js)
```js
// Exact right-moving Rule 30 temporal-column graph; Node.js, no imports.
function run(P) {
  const n=BigInt(P), mask=(1n<<n)-1n, a=mask/3n;
  const pair=(u,v)=>(u<<n)|v;
  const start=pair(a,a), todo=[start], ids=new Map([[start,0]]), adj=[];
  for(let i=0;i<todo.length;i++) {
    const z=todo[i], v=z&mask, f=(z>>n)|v;
    let w=0n, b=0n;
    for(let j=0n;j<n;j++){w|=b<<j;b^=(f>>j)&1n;}
    const a=[];
    for(const c of b?[]:[w,w^mask]){
      const q=pair(v,c);
      if(!ids.has(q)){ids.set(q,todo.length);todo.push(q);}
      a.push(ids.get(q));
    }
    adj.push(a);
  }
  const incoming=Array.from(todo,()=>0);
  for(const out of adj)for(const v of out) incoming[v]++;
  const queue=incoming.flatMap((v,i)=>v===0?[i]:[]);
  const distance=Array.from(todo,()=>-Infinity), parent=Array.from(todo,()=>-1);
  distance[0]=0;
  for(let i=0;i<queue.length;i++)for(const j of adj[queue[i]]){
    const h=queue[i];
    if(distance[h]+1>distance[j]){distance[j]=distance[h]+1;parent[j]=h;}
    if(--incoming[j]===0)queue.push(j);
  }
  if(queue.length!==todo.length) throw Error("reachable cycle");
  let v=distance.reduce((best,x,i)=>x>distance[best]?i:best,0);
  const depth=distance[v], witness=[];
  for(;v!==0;v=parent[v])witness.push(Number(todo[v]&1n));
  return {P,states:todo.length,depth,witness:witness.reverse().join("")};
}

for(const p of [2,4,8,16,32,64]) console.log(run(p));
```
