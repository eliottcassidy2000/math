# Four class states suffice for the robust binary selector

The [one-bit packet theorem](https://github.com/eliottcassidy2000/math/blob/f869795a9d8385341a94a4a951b60b44d26f9c3b/research/gilbreath-shift-thirty-four-class-binary-report-law.md) tracks twelve full worlds. Restrict queries to predicates that are already constant on each of the four marked classes, regardless of the unpinned residue. This restriction **does not increase the optimum adaptive report count in any of the seven published fault regimes**. One can ignore the free residue entirely while retaining the physical packet stock. In the restricted model the extra regimes (lies,erasures)=(0,3),(1,3),(2,1) have exact budgets **5,8,9**; no unrestricted lower bound is claimed for these three additions.

The quotient cannot simply forget which packet was consumed. Two residue worlds with the same class are merged, but physical packets are grouped by the *set of class predicates they support*. In bitmask encoding with the A-class output normalized to zero, the five useful stock rows are:
```
allowable cuts             stock
{4}                          7
{4,8,12}                     2
{2,4,6}                      5
{8}                          3
{2,4,6,8,10,12,14}           1
```
Three other packets have no class-constant nontrivial predicate and may be discarded. For example the last row, the only arbitrary four-class cut, remains a one-use resource. Giving every binary cut an independent stock would change the problem.

To verify the stock, a class cut is measurable from a packet iff no truthful residue cell straddles the cut. Then at a state store one four-bit mask per number of lies already spent and the five remaining stock counts. A chosen cut updates two possible answers via the usual lie recurrence. Erasure consumes its stock entry but does not change the compatible-world masks. This yields the same optima on the common rows and gives the extra three values. This is a finite conditional readout, not a way of assigning prime residues to a new start.

```js

const A=[[10,14,10,20,29,null],[10,14,10,16,33,null],[4,14,28,3,null,13],[10,2,10,20,null,19]];
const W=[];
for(let i=0;i<4;i++) {const j=A[i].indexOf(null);for(const x of new Set(A.map(v=>v[j]??"*"))){const u=A[i].slice();u[j]=x;W.push({i,u});}}
const X=A[0].flatMap((_,i)=>[[i],...A[0].slice(i+1).map((_,j)=>[i+j+1,i])]);
const Y=X.map(Q=>{const H={};W.forEach(({u},i)=>{const k=Q.map(q=>u[q]).join(",");H[k]=(H[k]??0)|(1<<i)});return [0,...Object.values(H)];});

const allowed=X.map((_,j)=>Array.from({length:7},(_,i)=>(i+1)<<1).filter(c=>Y[j].every(q=>{
 const k=W.reduce((s,w,i)=>s|((q>>i&1)?1<<w.i:0),0);return !(k&c)||!(k&~c);
})));
const V=[...new Set(allowed.map(k=>k.join()).filter(Boolean))].map(j=>({C:j.split(",").map(Number),n:allowed.filter(k=>k.join()===j).length}));
if(JSON.stringify(V)!=='[{"C":[4],"n":7},{"C":[4,8,12],"n":2},{"C":[2,4,6],"n":5},{"C":[8],"n":3},{"C":[2,4,6,8,10,12,14],"n":1}]')throw Error("stock");
function calc(L,E,D){const memo=new Map();
 function go(S,U,e,d){
  const a=S.reduce((s,x)=>s|x,0);if((a&(a-1))===0)return true;if(d<=e)return false;
  const key=[...S,...U,e,d].join();if(memo.has(key))return memo.get(key);
  for(let j=0;j<V.length;j++)if(U[j]){
   const u=U.slice();u[j]--;if(e&&!go(S,u,e-1,d-1))continue;
   for(let c of V[j].C){
    const f=x=>S.map((s,i)=>(s&x)|(i?S[i-1]&~x:0));
    if(go(f(c),u,e,d-1)&&go(f(15^c),u,e,d-1)){memo.set(key,true);return true;}
   }
  }
  memo.set(key,false);return false;
 }
 return go([15,...Array(L).fill(0)],V.map(x=>x.n),E,D);
}
for(const [l,e,d] of [[0,0,2],[0,1,3],[0,2,4],[1,0,5],[1,1,6],[2,0,8],[1,2,7],[0,3,5],[1,3,8],[2,1,9]])
 if(calc(l,e,d-1)||!calc(l,e,d))throw Error("budget "+[l,e,d]);
```
