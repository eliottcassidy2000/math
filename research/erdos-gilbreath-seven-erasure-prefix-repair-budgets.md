# Known erasures cut prefix-repair cost from six to three

**FINITE-EXACT.** Extend [the erasure hypergraph through seven](https://github.com/eliottcassidy2000/abstract-structures/blob/0bbb217449d9d2d9efc1a210d47257c568e6ffa4/concepts/local-update-global-read/gilbreath-cap-ten-erasure-hypergraph-through-seven.md). Use the same 46 even gaps in [2,10], trusted span 292, and full prime wheel. All unerased third-row entries are known and exact. Additional trusted reads return an offset at a named position (not membership of a value). The question is recognition of the two reference tapes against every admissible rival, not distinguishing the reference tapes from each other.

| Maximum number of erased row-three reads | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Fixed extra offset bank chosen before seeing erasures | 0 | 0 | 3 | 3 | 4 | 6 | 6 | 6 |
| Extra offset reads allowed to depend on erasure pattern | 0 | 0 | 1 | 2 | 2 | 3 | 3 | 3 |

The second line of budgets is optimal even when later reads can depend on earlier offset answers. To attain it, however, knowing the erasure pattern is enough: no branching on the offset answers is needed. This contrasts with [wrong reports and trusted span](shannon-gilbreath-frontier-one-wrong-read-three-checks.md), where the possible targets of the repair depend on the actual report values.

## Certificates

For each rival record both its row mismatch support and its two offset mismatch supports, one against each target tape. For a fixed erasure E, only rivals with row support contained in E matter. A bank must hit both offset supports of each such rival (otherwise that rival agrees with an accepted offset transcript). This is also sufficient. For a bank chosen before E, use every rival of row distance at most k for the k-erasure budget.

For all seven erasures, the inclusion-minimal offset supports are
```
{12}, {16,17,18}, {26}, {30}, {45}, {18,19,20,21,22,23}, {10,11}
```
(indices zero-based). The four singletons are compulsory; the only way to hit both middle overlapping intervals with one read is at 18. The last pair gives two choices. Thus the only two optimal fixed banks are `{10 or 11,12,18,26,30,45}`, i.e. reference offsets `{46 or 52,60,100,166,186,282}`.

For the known-pattern upper bounds it suffices to enumerate unions of row supports of size at most seven. Indeed replace any E by the union of supports of all the rivals it allows; that union admits exactly the same rivals, and is contained in E. There are 54 such unions including empty, with per-pattern fixed-offset minimum distribution 1,24,24,5 at costs 0,1,2,3. For the adaptive lower bounds, take the accepting transcript for the reference tape containing 78. At erasures `{8,12}`, `{8,12,16}` and `{8,12,16,41,42}`, respectively, there are 1, 2 and 3 admitted rivals differing from this *same* reference only on pairwise disjoint sets of offsets. The latter three sets are `{12}, {16,17,18}, {45}`. The accepting path must read each set, even with feedback.

## Standalone replay (JavaScript)

```js
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292], T=O.map(x=>x===78?82:x);
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=D(D(D(D(O).map(x=>x/2)))), P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const g=[],pos=[0],R=[], ab=Math.abs;
const out=(a,b,c,d)=>ab(ab(ab(d-c)-ab(c-b))-ab(ab(c-b)-ab(b-a)));
const bit=i=>1n<<BigInt(i);
function dfs(s,m,e,k){
  let i=g.length;
  if(i===46){
    if(!P.some(p=>new Set(pos.map(x=>x%p)).size===p)) R.push([e,k,pos.slice()]);
    return;
  }
  for(let x=1;x<=5;x++){
    const z=s+2*x,r=45-i,j=i-3;
    if(z+2*r>292||z+10*r<292)continue;
    const b=i>=3&&out(g[i-3],g[i-2],g[i-1],x)!==W[j];
    if(b&&k===7)continue;
    const n=m.map((a,h)=>a&~(1<<(z%P[h])));
    if(!n.every(Boolean))continue;
    g.push(x);pos.push(z);dfs(z,n,b?e|bit(j):e,k+Number(b));g.pop();pos.pop();
  }
}
dfs(0,P.slice(0,4).map(p=>((1<<p)-1)^1),0n,0);
if(R.length!==77||R.filter(x=>!x[0]).length!==2)throw Error("census");
const I=Array.from({length:45},(_,i)=>i+1), B=I.map(bit);
const F=R.filter(([e])=>e).flatMap(([e,k,p])=>[O,T].map((t,j)=>({e,k,j,
   b:I.reduce((a,i)=>p[i]===t[i]?a:a|bit(i),0n)})));
function can(A,k){
    if(!A.length)return true;
    if(!k)return false;
    const x=A.reduce((a,b)=>pop(a)<pop(b)?a:b);
    return B.some(b=>(b&x)!==0n&&can(A.filter(a=>!(a&b)),k-1));
}
function pop(a){let n=0;for(;a;a&=a-1n)n++;return n;}
function cost(L){const A=[...new Set(L.map(w=>w.b))];let k=0;while(!can(A,k))k++;return k;}
const s=Array.from({length:8},(_,k)=>cost(F.filter(w=>w.k<=k)));
const U=new Set([0n]);
for(const e of new Set(F.map(w=>w.e))) for(const u of [...U]) if(pop(u|e)<=7)U.add(u|e);
const scores=[...U].map(u=>[pop(u),cost(F.filter(w=>(w.e&u)===w.e))]);
const a=Array.from({length:8},(_,k)=>Math.max(...scores.filter(([n])=>n<=k).map(([,c])=>c)));
if(String(s)!=="0,0,3,3,4,6,6,6"||String(a)!=="0,0,1,2,2,3,3,3"||U.size!==54)throw Error("budgets");
for(const [E,S] of [[[8,12],[[12]]],[[8,12,16],[[12],[16,17,18]]],[[8,12,16,41,42],[[12],[16,17,18],[45]]]]){
  const m=E.reduce((a,i)=>a|bit(i),0n);
  for(const v of S){
    const b=v.reduce((a,i)=>a|bit(i),0n);
    if(!F.some(w=>w.j===0&&w.b===b&&(w.e&m)===w.e))throw Error("adaptive lower");
  }
}
```

This classifies read budgets for a finite congruence-admissible fiber. It gives no prime-adjacency claim.
