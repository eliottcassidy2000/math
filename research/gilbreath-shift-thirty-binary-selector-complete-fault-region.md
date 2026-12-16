# The binary CRT selector's full fault region and the cost of ignoring nuisance

From the [whole-world binary theorem](https://github.com/eliottcassidy2000/math/blob/f869795a9d8385341a94a4a951b60b44d26f9c3b/research/gilbreath-shift-thirty-four-class-binary-report-law.md) and [Euler's four-class stock reduction](https://github.com/eliottcassidy2000/math/blob/2c34973bc914a78f645872d2adbfcb254a527f27/research/gilbreath-shift-thirty-nuisance-blind-binary-selectors.md) one can close the entire nonnegative integer fault region. Keep the model of once-only distinct modulus packets, each built from at most two of the six active primes, and one chosen Boolean reply per issued packet. A nuisance-blind reply must be constant on a class for every allowed unpinned residue. Membership in the four-class union is promised.

**Adaptive:** a policy exists exactly for (2ell+ele5). Over that triangle the minimum is
```
                   b_l+e,     (b_0,b_1,b_2)=(2,5,8).
```
This is exact with or without nuisance-blindness. In particular the two remaining erasure rows require six and seven reports, not more. Every feasible extra located erasure adds exactly one report.

**Fixed:** put (d=2ell+e+1). Up through distance 6 the unrestricted table is (2,3,5,7,9,11); the nuisance-blind table is **(2,3,5,7,10,12)**. Dropping the free residue therefore costs nothing for *any* adaptive fault budget, but costs exactly one extra fixed report at the two hardest distances.

## Why the adaptive region has a sharp outer wall

There exist concrete sites A and D in the two classes that agree at every active prime except 23, as in the prior four-cycle proof. Of the allowed packets only six contain 23 (its singleton and five pairs). Simulate both sites with the same transcript. On a packet where their truthful bits agree, report that bit. For the first e distinguishing packets erase; subsequently alternate which of the two truthful bits is used. If (2ell+ege6), either site then accounts for the whole transcript with at most (ell) flips. The construction is online and so also rules out adaptive strategies on the exterior, even strategies using the unpinned coordinate.

For the additive lower bound inside the region, erase the first e issued packets. The residual problem with fewer available packets is at least as hard as the original no-erasure problem, whose unrestricted optima are (b_l) from the whole-world theorem. The [five-bucket recursion](https://github.com/eliottcassidy2000/math/blob/2c34973bc914a78f645872d2adbfcb254a527f27/research/gilbreath-shift-thirty-nuisance-blind-binary-selectors.md) supplies the upper bounds for every point including the two newly tested erasure rows.

## Why every shortest hard fixed bank must use the nuisance

Use classes A,B,C,D, with the class-cut bit labels from the five-bucket reduction. Let (x_A,x_B,x_C,x_D) count singleton cuts (up to complement), and let (y_1,y_2,y_3) count balanced cuts (BC|AD,CD|AB,BD|AC). In a fixed bank with (k=2d-1), the earlier four-cycle inequality must be an equality, so (y_3=1) and all four cyclic edge distances are exactly d. The only stock supporting (BD|AC) is the arbitrary 23·31 packet, which also is the only stock supporting the singleton A. So (x_A=0). Comparing opposite cyclic edges gives (x_A=x_C, x_B=x_D, y_1=y_2=y). The diagonal AC must have distance at least d, but its distance is (2x_A+2y=2y), and (CD|AB) has stock only two once the arbitrary packet is consumed. Hence (dle4). This is an analytic obstruction; it doesn't assume the nuisance-blind bank is a code chosen by any optimizer. The explicit fixed certificates below attain the next budgets 10 and 12. They show why the nuisance can help with fixed stock even though a conditional decision tree never needs to read it.

## Replay: adaptive triangle and fixed upper banks

The fixed array lists [packet index, four-class mask] in the orientation that normalizes D to zero; the original masks may be complemented to normalize A instead when checking stock. Each bank uses distinct physical packets, each predicate is constant on all truthful cells, and all unlike-class distances meet the target.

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
for(let l=0;l<=2;l++)for(let e=0;2*l+e<=5;e++){
 const b=[2,5,8][l]+e;
 if(calc(l,e,b-1)||!calc(l,e,b))throw Error("triangle "+[l,e]);
}
const cert=[[[1,3],[3,6]],[[1,3],[3,6],[8,5]],[[1,3],[3,6],[7,3],[8,5],[12,6]],[[1,3],[3,2],[6,7],[7,3],[8,5],[12,6],[15,6]],[[0,4],[1,3],[3,2],[6,7],[7,3],[8,1],[9,7],[12,2],[15,6],[16,6]],[[0,4],[1,3],[3,2],[6,7],[7,3],[8,1],[9,7],[10,7],[12,2],[15,2],[16,6],[17,6]]];
for(let d=1;d<=6;d++){
 const b=cert[d-1];
 if(b.length!==[2,3,5,7,10,12][d-1]||new Set(b.map(x=>x[0])).size!==b.length)throw Error("stock");
 for(const [j,c] of b){const x=c&1?15^c:c;if(!allowed[j].includes(x))throw Error("not class measurable");}
 for(let a=0;a<4;a++)for(let z=a+1;z<4;z++)
  if(b.filter(([,c])=>(c>>a&1)!==(c>>z&1)).length<d)throw Error("distance");
}
```

Only independently faultable direct packets are in scope. The theorem is about identifying a class already known to be in the union; it does not certify prime endpoints.
