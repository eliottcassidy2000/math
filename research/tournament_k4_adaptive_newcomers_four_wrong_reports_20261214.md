# Adaptive K4 newcomer reports: exact budgets through four lies

The [one-wrong-report theorem](https://github.com/eliottcassidy2000/math/commit/dcc3335083b51562553b27f5bbb7e33554153adb) treats one newcomer's vector as the fault unit. On the empty four-vertex unsigned cyclic deck, there are 24 transitive orders. A contact bipartition reads every cross comparison at once; an adversary may replace up to s entire vectors (not merely s individual bits).

For 0≤s≤4 and up to e known whole-report erasures, the exact worst-case **adaptive budget is 2+2s+e**. In particular the new two-, three-, and four-lie cases require six, eight, and ten usable newcomers. The corresponding **fixed** budgets are 8, 11, and 14 with no erasures. This does not claim the adaptive formula for unbounded s or K5. The [paired boundary marks](https://github.com/eliottcassidy2000/math/commit/ac07cad0b08561f2513aad2d78502f1e4d359fe0) count individual noisy cells on a cyclic relative order; here both the unknown object (a linear order) and the fault unit (an entire cut vector) are different.

## Lower bound for every s

Spend e erasures first. The first usable cut has a color class of at least two sites. Choose two sites in that class as consecutive in a transitive order and retain both versions of their adjacent swap: they have the same first report. With at most 2s further queries, retain both by alternating their replies whenever a query distinguishes them, and giving the shared response otherwise. Both orders remain within s lies of the observed adaptive transcript. Thus 2+2s+e is necessary. This argument captures the unresolved pair at K4 without information-theoretic assumptions about the size of each report.

For the fixed budget, each pair of labels must be separated at least D=2s+e+1 times (it can be adjacent), and any cut separates at most four of the six pairs. Thus at least ceil(3D/2) reports are required. The three balanced K4 cuts each separate four pairs and every pair belongs to exactly two of the cuts. Repeat the three cuts floor(D/2) times; if D is odd add two distinct balanced cuts. This meets the lower bound.

## Exact recurrence for the adaptive upper bounds

The state A_j is a bitmask of total orders disagreeing with exactly j observed vectors, j=0,…,s. The seven nonconstant cuts up to complement are all available moves. For a chosen cut, its response alphabet can be collapsed to the masks M of orders producing each valid vector, plus the mask zero for every impossible vector. On receiving M, replace
```
A_j ← (A_j ∩ M) ∪ (A_(j−1) \ M).
```
The base state wins exactly when at most one order survives (zero means the branch cannot happen). Search the seven queries for one whose every successor wins with one fewer step. The only lower-bound pruning checks two surviving orders: if their remaining lie allowances sum to at least the remaining horizon, split the disagreeing replies between them to keep both alive. A self-loop query can be skipped because if its unchanged successor wins at d−1, the original state already has a shorter strategy. Ordering moves and branches by their weighted state size is a search heuristic, not a rule for the mathematical game.

The replay finds winning first cut {0,1}|{2,3} at horizons 2,4,6,8,10. At s=4 it uses 196,270 memoized states. Erasures add only e queries to the adaptive upper bound: retry the same question whenever a report is erased. The starting old Hamiltonian count is one for all orders; this recovers their arrows for later gluing.

```js
function budget(s,d){
 const P=[];function gen(p,left){if(!left.length)P.push(p);for(const u of left)gen([...p,u],left.filter(v=>u!==v));}gen([], [0,1,2,3]);
 const E=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E.push([i,j]);
 const codes=P.map(p=>E.reduce((b,[u,v],i)=>b|((p.indexOf(u)<p.indexOf(v)?1:0)<<i),0)),Q=[];
 for(let w=1;w<8;w++){
  const e=E.reduce((m,[i,j],k)=>m|((((w>>i)^(w>>j))&1)<<k),0),G=new Map();
  codes.forEach((u,i)=>G.set(u&e,(G.get(u&e)||0)|(1<<i)));Q.push([w,[...G.values(),0]]);
 }
 const init=[(1<<24)-1,...Array(s).fill(0)], M=new Map();
 const one=x=>(x&(x-1))===0;
 const pc=x=>{let p=0;for(;x;x&=x-1)p++;return p;};
 function go(d,A){
  if(one(A.reduce((a,b)=>a|b,0)))return true;if(!d)return false;
  let ranks=[];for(let j=0;j<=s&&ranks.length<2;j++)if(A[j]){ranks.push(s-j);if(!one(A[j])&&ranks.length<2)ranks.push(s-j);}
  if(d<=ranks[0]+ranks[1])return false;
  const a=A.join(","),k=d+":"+a;if(M.has(k))return M.get(k);
  const queries=[];
  for(const [w,G] of Q){
   const work=[],seen=new Set();let skip=false;
   for(const m of G){
    const B=A.map((x,j)=>(x&m)|(j?A[j-1]&~m:0)),h=B.join(",");
    if(h===a){skip=true;break;}if(seen.has(h))continue;seen.add(h);
    let score=0;for(let j=0;j<=s;j++)score+=pc(B[j])*(1+(s-j)*(d+1));work.push([B,score]);
   }
   if(skip)continue;
   work.sort((a,b)=>b[1]-a[1]);queries.push([w,work]);
  }
  queries.sort((a,b)=>a[1][0][1]-b[1][0][1]);
  for(const [w,work] of queries)if(work.every(([B])=>go(d-1,B))){M.set(k,w);return w;}
  M.set(k,false);return false;
 }
 return [go(d,init),M.size];
}

const got=Array.from({length:5},(_,s)=>budget(s,2*s+2));
console.log(got);
if(got.some(([w])=>w!==3))throw Error("wrong minimax answer");
```
