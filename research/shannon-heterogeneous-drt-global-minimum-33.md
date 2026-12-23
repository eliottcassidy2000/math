# Sharp heterogeneous strong DRT inflation: global minimum 33, coprime 3/7 minimum 45

Extends [Hadamard's weighted integral Smith chart](https://github.com/eliottcassidy2000/math/commit/5ac6a50fb5c372019f7943fe38132a40a7c4a971) and independently matches his coprime minimality theorem. An outer tournament has named block sizes q_i≥3, all 3 mod4, inner DRTs, and volume divisibility q_i|Σ_{i→j}q_j. We consider strongly connected outer tournaments (and hence strongly connected inflated tournaments), with at least two distinct sizes.

**Theorem.** For two distinct sizes a<b with g=gcd(a,b), the least total physical order is 2ab/g+a. Among all nontrivial mixed strongly connected inflations under these rules, including arbitrarily many different sizes, the global minimum is **33**, attained by six size-3 blocks and one size-15 block. Restricting to prime-power DRT sizes gives minimum 45, attained by eight size-3 blocks and three size-7 blocks. These are exact named-volume thresholds, not minimum orders of arbitrary heterogeneous tournaments without the divisibility rule.

## Two sizes
Put a'=a/g,b'=b/g. If A denotes the small-size shore count and B the large-size shore count, a small block sends to a multiple of a' large blocks, and a large block sends to a multiple of b' small blocks. Strong connectivity requires at least one cross arrow in each direction, hence B≥a', A≥b'. At equality every row of the cross matrix is empty or full, and every column is empty or full, so it is constant and all arrows go one way. Thus the total physical cost is at least 2ab/g+a. Equality construction: A=b'+1, B=a'; mark one small block S with arrows to every large block R, every large block points to every remaining small block U, and every U points to S. Choose arbitrary internal tournaments of the groups U and R. The directed three-shore cycle makes the outer tournament strongly connected even if U or R is a singleton and regardless of their internal orientation. The cross outgoing sums are exactly a'b or b'a or zero, satisfying all named divisibility.

## Global lower bound for all numbers of sizes
For two sizes with b≥19, the bound is ≥2b+a>33. For b<19 the possible sizes are 3,7,11,15; the only pair below 45 is (3,15), giving 33. For three or more distinct sizes and total ≤32, let M be the largest. Some M-block must point to a different-size block because the type-M class has an outgoing edge by strong connectivity. The total weight of all smaller types is therefore ≥M, so M≤16. Hence M=11 or15. If M=11, smaller types have sizes 3 and7, with total ≤21; a positive multiple of 11 in the outgoing subset must be 11, but 3x+7y=11 has no nonnegative solution. If M=15, smaller types include at least two of {3,7,11} and total ≤17. The combination 7+11+15 already exceeds32. So they are (3,7) or (3,11); to send a positive multiple of 15, their outgoing subset must total15, forcing five size-3 blocks, which together with the required other smaller type exceed17. No such outer tournament exists. This proves the global minimum analytically.

For prime-power sizes the pair (3,15) is unavailable. To get total ≤44, M≤22, so the eligible distinct prime-power sizes are 3,7,11,19 (size 15 not available). For two distinct eligible prime-power sizes, (3,7) is the only pair with bound 45; all others have larger cost (gcd=1). For ≥3 types and M=11, smaller types 3,7 have total ≤33. Positive multiple 11 may be 11,22,33; 11 has no solution, 22=3·5+7, 33=3·11 or 3·4+7·3. If there is outgoing subset 22 or33, examine smaller-type conditions: the 7-type must have at least one outgoing edge to others with total divisible by7. A separate short finite cross-type census is provided below to avoid assuming these subset sums independently can be assembled. For M=19, smaller types include at least two of 3,7,11; total ≤25, outgoing sum19 admits several possibilities; again the joint condition is checked. The finite exclusion uses a superset of all DRTs and all orientations and retains every named cross arc.
 
## 33-site exact critical group
A size-15 DRT exists via skew Hadamard doubling H → [[H,H],[-H^T,H^T]] starting H=(1), normalized by simultaneous row/column signs to give first row all +1. At order16 remove first row and column and set A=(J−C)/2 on the 15-core C. Direct checks give score7 and exactly three common out-neighbors of any pair.
Use S one size-3 block, U five size-3 blocks arranged as cyclic regular tournament with steps1,2 mod5, R one size-15 block. The actual outer weighted matrix is
```
[[45,0,0,0,0,0,-45],[-9,27,-9,-9,0,0,0],[-9,0,27,-9,-9,0,0],[-9,0,0,27,-9,-9,0],[-9,-9,0,0,27,-9,0],[-9,-9,-9,0,0,27,0],[0,-45,-45,-45,-45,-45,225]]
```
D_S=5,D_U=3,D_R=1. Hadamard's local factors are 91,37,34 respectively; the 15-core has C3^6 and C5^6 as its bad-primary factors. Weighted W has Smith primaries C9^6, C5, C181. Therefore the full 33-site group is
```
C2^7 × C3^6 × C9^6 × C5^7 × C7 × C13 × C17^7 × C37^5 × C181.
```
Direct modular Smith elimination on all 33 physical sites independently gave:
{
 "2": {
  "W": {
   "0": 6,
   "free": 1
  },
  "inner15": {
   "0": 7,
   "2": 7,
   "free": 1
  },
  "L": {
   "0": 25,
   "1": 7,
   "free": 1
  }
 },
 "3": {
  "W": {
   "2": 6,
   "free": 1
  },
  "inner15": {
   "0": 8,
   "1": 6,
   "free": 1
  },
  "L": {
   "0": 20,
   "1": 6,
   "2": 6,
   "free": 1
  }
 },
 "5": {
  "W": {
   "0": 5,
   "1": 1,
   "free": 1
  },
  "inner15": {
   "0": 8,
   "1": 6,
   "free": 1
  },
  "L": {
   "0": 25,
   "1": 7,
   "free": 1
  }
 },
 "7": {
  "W": {
   "0": 6,
   "free": 1
  },
  "inner15": {
   "0": 14,
   "free": 1
  },
  "L": {
   "0": 31,
   "1": 1,
   "free": 1
  }
 },
 "13": {
  "W": {
   "0": 6,
   "free": 1
  },
  "inner15": {
   "0": 14,
   "free": 1
  },
  "L": {
   "0": 31,
   "1": 1,
   "free": 1
  }
 },
 "17": {
  "W": {
   "0": 6,
   "free": 1
  },
  "inner15": {
   "0": 14,
   "free": 1
  },
  "L": {
   "0": 25,
   "1": 7,
   "free": 1
  }
 },
 "37": {
  "W": {
   "0": 6,
   "free": 1
  },
  "inner15": {
   "0": 14,
   "free": 1
  },
  "L": {
   "0": 27,
   "1": 5,
   "free": 1
  }
 },
 "181": {
  "W": {
   "0": 5,
   "1": 1,
   "free": 1
  },
  "inner15": {
   "0": 14,
   "free": 1
  },
  "L": {
   "0": 31,
   "1": 1,
   "free": 1
  }
 }
}
One free slot is omitted from each torsion list. The exact cofactor deleting an R vertex is 1815739837442411044382090644590000000 = 2^7·3^18·5^7·7·13·17^7·37^5·181. The normalized left kernel has constant entries 5 on S and U and 1 on R, so this cofactor is the gcd of all cofactors (rank 32), verifying no missing prime. No assumption that the weighted outer Laplacian is Eulerian is made.

### Prime-power finite exclusion code
Enumerate all mixtures of sizes 3,7,11,19 with sum ≤44 and at least 3 types. Other possible q≤44=27,31,43 are excluded by M≤22. A strong type quotient is necessary: ignoring internal same-size arcs loses no volume information because each contributes a multiple of its own size. The following complete backtracking selects all unequal-type pair orientations, processing largest first. At the end require strong connectivity of the type quotient.
```js
const max=44,weights=[3,7,11,19];
let stats={multisets:0,eligible:0,states:0,complete:0,strongType:0};
function mult(i,left,arr){if(i===weights.length){if(new Set(arr).size>=3){stats.multisets++;solve(arr);}return}let w=weights[i];for(let k=0;k*w<=left;k++)mult(i+1,left-k*w,arr.concat(Array(k).fill(w)));}
function solve(asc){let q=asc.slice().reverse(),n=q.length,types=[...new Set(q)],S=q.reduce((a,b)=>a+b,0);if(types.some(w=>S-q.filter(x=>x===w).length*w<w))return;stats.eligible++;let out=Array(n).fill(0),mat=Array.from({length:n},()=>Array(n).fill(0));let future=q.map((w,i)=>q.map((x,j)=>j>i&&x!==w?j:-1).filter(x=>x>=0));function strong(){let z=types.length,g=Array.from({length:z},()=>Array(z).fill(false));for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(mat[i][j])g[types.indexOf(q[i])][types.indexOf(q[j])]=true;for(let a=0;a<z;a++){let seen=new Set([a]);for(let k=0;k<z;k++)for(let i of [...seen])for(let j=0;j<z;j++)if(g[i][j])seen.add(j);if(seen.size<z)return false;}return true;}
function dfs(i){stats.states++;if(i===n){stats.complete++;if(strong())stats.strongType++;return;}let js=future[i],m=js.length;for(let mask=0;mask<2**m;mask++){let t=out[i];for(let k=0;k<m;k++)if(mask>>k&1)t+=q[js[k]];if(t%q[i])continue;for(let k=0;k<m;k++){let j=js[k],v=mask>>k&1;mat[i][j]=v;mat[j][i]=1-v;if(!v)out[j]+=q[i];}let ok=true;for(let j=i+1;j<n;j++){let mx=out[j];for(let k=i+1;k<n;k++)if(k!==j&&q[k]!==q[j])mx+=q[k];if(Math.ceil(out[j]/q[j])*q[j]>mx){ok=false;break}}if(ok)dfs(i+1);for(let k=0;k<m;k++){let j=js[k],v=mask>>k&1;if(!v)out[j]-=q[i];mat[i][j]=mat[j][i]=0;}}}dfs(0);}
mult(0,max,[]); console.log(stats);
// Exact result: {multisets:46,eligible:36,states:331,complete:3,strongType:0}
```

## Roots
The [Gram defect/Hadamard completion](https://github.com/eliottcassidy2000/abstract-structures/commit/aa6bdf72c48d29d5ba83a73a94616938cb5df42e) distinguishes a genuine integral Hadamard lift from a coprime field chart; the order-16 skew lift is what lowers the minimum from45 to33. The [row-column conditional Smith register](https://github.com/eliottcassidy2000/abstract-structures/commit/d06f1b807dee7b1d3e081d47690a6888fd91d365) distinguishes individual marginal divisibility from actually glued named charts; here the shared cross rectangle has a sharp one-unit defect. The [named successor wheel](https://github.com/eliottcassidy2000/abstract-structures/commit/3a57624e6d0454ef5363f676a0d4138bde6a431d) similarly uses reachable physical edges rather than independently checked aggregate constraints. This does not construct an absolute shtuka, but establishes an exact minimal non-field strongly connected weighted comparison chart.
