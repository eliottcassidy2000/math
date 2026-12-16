# Branch-local binary selection attains the optimal cap and sum together

In the [branch-local one-bit model](https://github.com/eliottcassidy2000/math/blob/fce8e713bcb53ee0ac3f4f064b42e6039fc76923/research/gilbreath-four-class-packet-adaptive-local-nuisance-cap.md), a packet predicate must ignore each live class's free coordinate, but need not do so on eliminated classes. At the minimum adaptive report count, charge the sum of issued moduli on the worst branch, as in the [whole-residue additive model](https://github.com/eliottcassidy2000/math/blob/272ac59bf1313d5fdf3623c14eb474bdac538a55/research/gilbreath-shift-thirty-four-class-packet-additive-work-budget.md). Each sharp sum below is attained at the independently proved minimum largest modulus. Rechecking with the full 21-packet stock does not improve it.

```
lies erasures reports cap  sum
0 0 2 31 54
0 1 3 391 459
0 2 4 667 1112
0 3 5 713 1825
0 4 6 851 2676
0 5 7 943 3619
1 0 5 667 1127
1 1 6 713 1840
1 2 7 851 2693
1 3 8 943 4146
2 0 8 851 3018
2 1 9 943 3869
```

Notably with one lie the five-report one-bit policy has worst sum 1127, *below* the four-report whole-residue optimum 1158. This does not contradict the greater informativeness of a whole residue: forcing the whole-residue policy to use at most four reports was part of its optimization. In the other direction two lies at the eight-bit optimum cost 3018, compared with 2676 at six whole-residue reports.

For exact replay, for each live four-class mask and each physical packet enumerate the cuts whose two outputs never share a truthful residue cell. Outside the live set there is no restriction. The dynamic recursion adds the modulus cost to the worst of both reply branches and the optional erasure. Grouping marked worlds by class is exact here because the chosen bit is constant on every live class. A predicate constant on the entire live set cannot improve the result: it supplies no information on a correct reply, and spending a report only to consume one possible fault cannot help a minimax policy (the adversary can always return the known truthful bit). The recursion keeps each physical packet's identity, not just its current cuts. This prices conditional classification, not primality.

```js

const A=[[10,14,10,20,29,null],[10,14,10,16,33,null],[4,14,28,3,null,13],[10,2,10,20,null,19]];
const W=[];
for(let i=0;i<4;i++) {const j=A[i].indexOf(null);for(const x of new Set(A.map(v=>v[j]??"*"))){const u=A[i].slice();u[j]=x;W.push({i,u});}}
const X=A[0].flatMap((_,i)=>[[i],...A[0].slice(i+1).map((_,j)=>[i+j+1,i])]);
const Y=X.map(Q=>{const H={};W.forEach(({u},i)=>{const k=Q.map(q=>u[q]).join(",");H[k]=(H[k]??0)|(1<<i)});return [0,...Object.values(H)];});

const P=[17,23,29,31,37,41],prod=a=>a.reduce((m,j)=>m*P[j],1);
const calc=function calc(L,E,D,cap){const cl=[7,56,448,3584], stock=X.map((a,j)=>({p:prod(a),k:Y[j].slice(1).map(q=>cl.reduce((s,m,i)=>s|((q&m)?1<<i:0),0))})).filter(o=>o.p<=cap);
let cuts=[];for(let live=0;live<16;live++)cuts[live]=stock.map(o=>{let list=[];for(let q=0;q<16;q++)if(!(q&~live)&&q&&q!==live&&!(q&(live&-live))&&o.k.every(k=>!(k&q)||!(k&live&~q)))list.push(q);return list;});const M=new Map();function go(S,U,e,d){let a=S.reduce((s,x)=>s|x,0);if(!(a&(a-1)))return 0;if(d<=e)return Infinity;const key=[...S,U,e,d].join();if(M.has(key))return M.get(key);let z=Infinity;for(let j=0;j<stock.length;j++)if(!(U>>j&1)&&cuts[a][j].length){const u=U|1<<j, p=stock[j].p;let w=e?go(S,u,e-1,d-1):0;if(p+w>=z)continue;for(let c of cuts[a][j]){const f=q=>S.map((s,i)=>(s&q)|(i?S[i-1]&~q:0));let x=p+Math.max(w,go(f(c),u,e,d-1));if(x>=z)continue;z=Math.min(z,Math.max(x,p+go(f(15^c),u,e,d-1)));}}M.set(key,z);return z;}
return go([15,...Array(L).fill(0)],0,E,D);};
const rows=[[0,0,2,31,54],[0,1,3,391,459],[0,2,4,667,1112],[0,3,5,713,1825],[0,4,6,851,2676],[0,5,7,943,3619],[1,0,5,667,1127],[1,1,6,713,1840],[1,2,7,851,2693],[1,3,8,943,4146],[2,0,8,851,3018],[2,1,9,943,3869]];
for(const [l,e,d,c,s] of rows)if(calc(l,e,d,c)!==s||calc(l,e,d,1517)!==s)throw Error([l,e,d,c,s]);
```
