# Four adaptive fourth-cell probes suffice for either seam task

The [fixed physical budgets](https://github.com/eliottcassidy2000/math/blob/7041e14071dba5f733da3d323ff5a248ae57127f/research/lonely-runner-four-coset-seam-physical-probe-budgets.md) are six for the seven decision signatures and eight for the seventeen exact count signatures. When one may choose the next *actual fourth cell* after seeing the previous response, **both optimal worst-case budgets drop to four**. The Boolean decoder receives just yes/no at each probe. The count decoder receives the actual count 0,16,32,96. It is not limited to one encoded bit per query, so the comparison is in physical reads, not message bits.

For example, the following decision tree starts with fourth cell 00:
* If 00 succeeds, query 13; its answer distinguishes the two remaining signatures.
* If 00 fails, query 01. A success distinguishes its signature immediately.
* If both fail, query 11. After a failure query 03; after a success query 02. In each branch this last answer determines the signature.

For exact counts the optimal first probes are precisely 00,11,22,33, i.e. the four identical-gain cells; the child policy is available from the memoized recurrence below. For decision the optimal first probes are all cells except 02 and 13, even though both those probes are mandatory in every **fixed** optimal roster. This is a concrete instance of what can be left out until the context calls for it: a mandatory fixed probe can be a bad first adaptive probe.

## Exact finite minimax proof

Memoize a set S of possible distinct signatures, not the raw three-cell inputs. A singleton needs zero reads. For each of the ten probe coordinates j, split S into fibers of the reported value. Ignore a coordinate constant on S because it cannot improve any strategy. The value is the minimum over probes of one plus the largest value of a strict child. This proves the upper and lower bounds together by induction on |S|; it is the stopping certificate, not a consequence of assigning a Kleene self-index to the verifier. The exact replay visits 51 nonsingleton states for counts and 37 for decision.

```js
const P=[];for(let a=0;a<4;a++)for(let b=a;b<4;b++)P.push([a,b]);
function count(a){
 const w=Array(4).fill(0);
 function dfs(i){
  if(i===8)return 1;
  const j=i>>1,l=j>>1,r=2+(j&1);let z=0;
  for(let x=0;x<4;x++){
   const s=1<<x,t=1<<((x+a[i])%4);
   if((w[l]&s)||(w[r]&t))continue;
   w[l]^=s;w[r]^=t;z+=dfs(i+1);w[l]^=s;w[r]^=t;
  }
  return z;
 }
 return dfs(0);
}

const A=[];for(const a of P)for(const b of P)for(const c of P)A.push(P.map(d=>count([...a,...b,...c,...d])));
const min=function min(A){const U=[...new Map(A.map(a=>[a.join(),a])).values()];const memo=new Map();function f(s){if(!(s&(s-1)))return [0,[]];if(memo.has(s))return memo.get(s);
let best=[Infinity,[]];for(let j=0;j<10;j++){let p=new Map();for(let i=0;i<U.length;i++)if(s>>i&1)p.set(U[i][j],(p.get(U[i][j])||0)|(1<<i));if(p.size<2)continue;let v=1+Math.max(...[...p.values()].map(x=>f(x)[0]));if(v<best[0])best=[v,[j]];else if(v===best[0])best[1].push(j);}memo.set(s,best);return best;}return [U.length,f((1<<U.length)-1),memo.size];};
const a=min(A),b=min(A.map(r=>r.map(x=>+!!x)));
if(JSON.stringify([a,b])!=="[[17,[4,[0,4,7,9]],51],[7,[4,[0,1,3,4,5,7,8,9]],37]]")throw Error("minimax");

```

The [marked overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes fixed reports from contextual marks; the [Kleene compiler](https://github.com/eliottcassidy2000/math/blob/60d44134e4eadbbb34c8eaf41988ba412e5c284e/research/lonely-runner-four-coset-tensor-seam-recursion.md) distinguishes a recursive description from the finite state measure that verifies it. This is an exact observer budget within the four-coset model, not a closure of the Lonely Runner prime gate.
