# Exact return grammar in the 29-address Gilbreath carrier

[Lagrange's 56-step return](https://github.com/eliottcassidy2000/math/blob/2e71809a8586123e95f8ced6dc8fd8fc19138304/research/gilbreath-all-prime-admissible-56-step-return.md) provided one new primitive in an all-prime-admissible support S of size 29. In exactly the same S, the full return language has **one additional primitive at every length 56+4j, j≥0**. These are all extras: the paths staying in S have one primitive at every positive length divisible by 4, plus the second at every such length ≥56.

Follow (a,b,p)→(b,2b−a+σ,1−p), σ=±1 and p the parity of the index, retaining only vertices reachable from and returning to (0,0,0). There are 62 such vertices and 66 edges. Suppressing outdegree-one paths except at the base gives the following complete weighted adjacency (lengths here count signs):

    base → A : 1
    A → base : 3       A → B : 1
    B → C : 3          B → D : 27
    C → base : 3       C → C : 4
    D → base : 27      D → D : 4

Here A=(0,1,1), B=(1,3,0), C=(4,3,1), D=(154,153,1). The primitive series, with t counting four signs, is
`t + t²/(1−t) + t¹⁴/(1−t) = (t+t¹⁴)/(1−t)`.
The full language has series `(1−t)/(1−2t−t¹⁴)` by unique splitting at first returns. Its growth per sign is **1.189225246068177…**, using the unique positive root of 2t+t¹⁴=1. This is the exact rate *in this carrier*, not an upper bound for all admissible carriers.

**Integer lift.** On the full returning component, the total sign increment telescopes to b−a, always in [−11,11]. The sign increment on odd steps is also an exact vertex potential: start at 0 and impose V(y)=V(x)+pσ along every retained edge. The finite replay verifies consistency and the range [−7,4]. Thus both increments reset at the base for any return, not only for sampled words. Lagrange's integer half-gap lift G₀=11Q and G_(i+1)−G_i=σ_i(1+Q·1_[i odd]) works without change: half-gaps stay in [4Q−11,15Q+11], and the next row after alternating 1,1+Q is exactly Q. For an odd primorial wheel Q≥3 reaching the number of marked positions, all residue obstructions are controlled by the same S. This gives an admissible prime-tuple pattern, not an unconditional consecutive-prime realization or an estimate on Gilbreath's leading prime-2 column.

**Exact replay (Node.js).** The reverse reachability cut matters: dead-end prefixes need not satisfy the potential or be countable as first returns.

```js
const w=[7,-3,7,-22,7,-3,7].flatMap(v=>Array(Math.abs(v)).fill(Math.sign(v)));
let a=0,b=0;
const S=new Set([0,1,3,4]);
for(const c of w){[a,b]=[b,2*b-a+c];S.add(b);}
const key=(a,b,p)=>[a,b,p].join(",");
const v=new Map(),back=new Map(),todo=[[0,0,0]];
for(let i=0;i<todo.length;i++){const [a,b,p]=todo[i],x=key(a,b,p);if(v.has(x))continue;
let adj=[];
for(const s of [-1,1]){const t=2*b-a+s;if(!S.has(t))continue;let y=key(b,t,1-p);adj.push([y,p?s:0,s]);todo.push([b,t,1-p]);if(!back.has(y))back.set(y,[]);back.get(y).push(x)}
v.set(x,adj);}
const root='0,0,0', Z=new Set([root]), q=[root];for(let i=0;i<q.length;i++)for(const y of back.get(q[i])??[])if(!Z.has(y)){Z.add(y);q.push(y);}
const g=new Map([...v].filter(([x])=>Z.has(x)).map(([x,adj])=>[x,adj.filter(([y])=>Z.has(y))]));
const pot=new Map([[root,0]]);let disagree=[];const Q=[root];for(let i=0;i<Q.length;i++)for(const [y,c] of g.get(Q[i])){let m=pot.get(Q[i])+c;if(!pot.has(y)){pot.set(y,m);Q.push(y)}else if(m!==pot.get(y))disagree.push([Q[i],y,m-pot.get(y)])}
const assert=require("node:assert/strict");
assert.equal(S.size,29);
assert.deepEqual([3,5,7,11,13,17,19,23,29].map(p=>new Set([...S].map(x=>x%p)).size),
                 [2,4,6,9,11,15,15,20,22]);
assert.equal(g.size,62);
assert.equal([...g.values()].reduce((a,b)=>a+b.length,0),66);
assert.deepEqual(disagree,[]);
assert.deepEqual([Math.min(...pot.values()),Math.max(...pot.values())],[-7,4]);
const deltas=[...g.keys()].map(x=>{const [a,b]=x.split(",").map(Number);return b-a});
assert.deepEqual([Math.min(...deltas),Math.max(...deltas)],[-11,11]);
const nodes=[root,...[...g].filter(([x,A])=>A.length>1).map(([x])=>x)], Y=new Set(nodes);
const arcs=nodes.flatMap(x=>g.get(x).map(([y])=>{let d=1;while(!Y.has(y)){y=g.get(y)[0][0];d++}return [x,y,d]}));
assert.deepEqual(arcs,[["0,0,0","0,1,1",1],["0,1,1","0,0,0",3],
 ["0,1,1","1,3,0",1],["1,3,0","4,3,1",3],["1,3,0","154,153,1",27],
 ["4,3,1","0,0,0",3],["4,3,1","4,3,1",4],["154,153,1","0,0,0",27],["154,153,1","154,153,1",4]]);
```
