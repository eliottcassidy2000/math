# Exact modulus caps for every nuisance-blind binary fault budget

Combine the [complete one-bit fault triangle](https://github.com/eliottcassidy2000/math/blob/dfe406f813627b69e8832c94e82302ccb1e2c15a/research/gilbreath-shift-thirty-binary-selector-complete-fault-region.md) with the [four-state, five-stock quotient](https://github.com/eliottcassidy2000/math/blob/2c34973bc914a78f645872d2adbfcb254a527f27/research/gilbreath-shift-thirty-nuisance-blind-binary-selectors.md). A direct packet has one or two of the informative primes 17,23,29,31,37,41. After thresholding to one bit, its predicate is required to be constant on each marked class. For (ell) lies and (e) located erasures, stay at the optimal adaptive count (2+3ell+e), with (2ell+ele5).

The least possible worst-branch modulus cap is
```
2ℓ+e:            0    1    2    3    4     5
cap:            31  527  713  899 1147  1271
```
It depends only on the pairwise distance (2ell+e+1), **even though the optimal number of reports does not**. For all positive fault budgets this is sharp for nuisance-blind policies.

Proof of the cap lower bound: choose concrete representatives for the A,D pair that agree everywhere except 23. To distinguish them in the worst case, a strategy must have (2ell+e+1) available physical packets containing 23, no matter how many other packets can be read. Their moduli in increasing order are 23,391,527,667,713,851, since the informative prime list is 17,23,29,31,37,41. This yields a general lower bound. The sharper nuisance-blind bound in the table comes from running the exact four-class stock recursion with only packets below each candidate cutoff. The replay tests the previous cutoff as well as the first successful one across all twelve fault budgets. It therefore proves the table without claiming these sharper lower bounds for arbitrary predicates depending on free residues. The zero-fault cap 31 is immediate: the two raw reads 23 and 31 separate the classes, and below 31 no raw read separates A from B.

```js

const A=[[10,14,10,20,29,null],[10,14,10,16,33,null],[4,14,28,3,null,13],[10,2,10,20,null,19]];
const W=[];
for(let i=0;i<4;i++) {const j=A[i].indexOf(null);for(const x of new Set(A.map(v=>v[j]??"*"))){const u=A[i].slice();u[j]=x;W.push({i,u});}}
const X=A[0].flatMap((_,i)=>[[i],...A[0].slice(i+1).map((_,j)=>[i+j+1,i])]);
const Y=X.map(Q=>{const H={};W.forEach(({u},i)=>{const k=Q.map(q=>u[q]).join(",");H[k]=(H[k]??0)|(1<<i)});return [0,...Object.values(H)];});

const P=[17,23,29,31,37,41],prod=a=>a.reduce((m,j)=>m*P[j],1);
const caps=[...new Set(X.map(prod))].sort((a,b)=>a-b);
const calc=function calc(L,E,D,cap){const allowed=X.map((x,j)=>prod(x)<=cap?Array.from({length:7},(_,i)=>(i+1)<<1).filter(c=>Y[j].every(q=>{const k=W.reduce((s,w,i)=>s|((q>>i&1)?1<<w.i:0),0);return !(k&c)||!(k&~c)})):[]);const V=[...new Set(allowed.map(k=>k.join()).filter(Boolean))].map(j=>({C:j.split(",").map(Number),n:allowed.filter(k=>k.join()===j).length}));
const memo=new Map();function go(S,U,e,d){const a=S.reduce((s,x)=>s|x,0);if((a&(a-1))===0)return true;if(d<=e)return false;const key=[...S,...U,e,d].join();if(memo.has(key))return memo.get(key);
for(let j=0;j<V.length;j++)if(U[j]){let u=U.slice();u[j]--;if(e&&!go(S,u,e-1,d-1))continue;for(let c of V[j].C){let f=x=>S.map((s,i)=>(s&x)|(i?S[i-1]&~x:0));if(go(f(c),u,e,d-1)&&go(f(15^c),u,e,d-1)){memo.set(key,true);return true;}}}memo.set(key,false);return false;}
return go([15,...Array(L).fill(0)],V.map(v=>v.n),E,D);};
const want=[31,527,713,899,1147,1271];
for(let L=0;L<=2;L++)for(let E=0;2*L+E<=5;E++){
 const d=2+3*L+E,c=want[2*L+E],prev=caps[caps.indexOf(c)-1];
 if(!calc(L,E,d,c)||calc(L,E,d,prev))throw Error([L,E,c]);
}
```

For comparison, [whole-residue caps](https://github.com/eliottcassidy2000/math/blob/3db13ba13d8a4f1dcb45275912ffa848ec5d8f0a/research/gilbreath-shift-thirty-four-class-direct-packet-sharp-modulus-caps.md) can be lower: one erasure uses cap 391 there but 527 under this restricted one-bit rule. All remain finite conditional wheel selectors, not prime tests.
