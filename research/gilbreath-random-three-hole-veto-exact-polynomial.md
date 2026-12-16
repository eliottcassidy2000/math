# Exact three-hole random-fringe polynomial

Apply the [all-hole gain-arrangement method](https://github.com/eliottcassidy2000/math/blob/6733d4705e1ebb5b22b8b278701754d5658d2aa6/research/gilbreath-random-fringe-all-hole-gain-arrangement.md) to the six active slots 0,…,5, with holes 3,4,5. There are 71 admissible labeled assignment stars. The exact no-veto count for q=p−1 is
`q⁶ − 71q⁴ + 299q³ + 113q² − 1575q`
for every prime p>31,250. Thus the veto probability is **71/q² − 299/q³ − 113/q⁴ + 1575/q⁵** there. The prime cutoff is merely a uniform theoretical bound: each edge gain is a ratio of integers of absolute value ≤5, and a simple cycle has at most six edges. The numerator of a nonzero balance difference is at most 2·5⁶. This does not claim that every smaller prime is exceptional.

The replay keeps a coefficient on each closed marked partition, merging or dropping canceled identical intersections. It tops out at 3100 states and uses exact (small, reduced) rational arithmetic for gains and BigInt for the signed coefficients. Each closed ratio is a product along a simple path of at most five edges of the original labeled graph, so the rational operations shown remain safely exact in integer-valued JS numbers.

```js
function count(){
const n=6,H=[3,4,5],g=(a,b)=>b?g(b,a%b):Math.abs(a);
const unit=(n,d)=>{if(d<0){n=-n;d=-d;}const G=g(n,d);return [n/G,d/G]};
const mult=(a,b)=>unit(a[0]*b[0],a[1]*b[1]), inv=a=>[a[1],a[0]], eq=(a,b)=>a[0]*b[1]===b[0]*a[1];
const E=[];
function make(A){if(A.length===H.length){E.push(A.slice(1).map((j,k)=>[A[0],j,unit(j-H[k+1],A[0]-H[0])]));return;}
 for(let j=0;j<n;j++)if(j!==H[A.length]&&!A.includes(j))make(A.concat(j));}
make([]);
const key=(p,V)=>p.join("")+';'+V.map(a=>a.join(',')).join(';');
const p0=Array.from({length:n},(_,i)=>i), V0=p0.map(()=>[1,1]);let D=new Map([[key(p0,V0),[p0,V0,1n]]]);const sizes=[];
function add(p,V,c,es){
 p=p.slice();V=V.slice();
 for(const [i,j,a]of es){
  const I=p[i],J=p[j]; if(I===J){if(!eq(V[j],mult(V[i],a)))return null;continue;}
  const R=mult(mult(V[i],a),inv(V[j]));
  if(I<J){for(let k=0;k<n;k++)if(p[k]===J){p[k]=I;V[k]=mult(V[k],R);}}
  else{const Q=inv(R);for(let k=0;k<n;k++)if(p[k]===I){p[k]=J;V[k]=mult(V[k],Q);}}
 }return [p,V,c];
}
let k0=0;
for(const es of E){
 const B=new Map(D);
 for(const v of D.values()){
  const a=add(...v,es);if(!a)continue;const [p,V,c]=a,K=key(p,V);
  let w=(B.get(K)?.[2]??0n)-c;if(w)B.set(K,[p,V,w]);else B.delete(K);
 }
 D=B;sizes.push(D.size);if(D.size>360000)return {aborted:true,at:k0,size:D.size}; k0++;
}
const C=Array(7).fill(0n);
for(const [p,V,c]of D.values())C[new Set(p).size]+=c;
return {stars:E.length,size:D.size,max:Math.max(...sizes),C:C.map(String)};
}
const R=count();
if(R.stars!==71||R.C.join()!=="0,-1575,113,299,-71,0,1")throw Error(JSON.stringify(R));
```

Archive parallels: [the exact two-hole gain polynomial](https://github.com/eliottcassidy2000/math/blob/74c1bf6b9dd142ad26cf7170159f04f31da48d29/research/gilbreath-two-hole-gain-graph-exact-veto-polynomial.md) uses single edges, [shift-30 quartet conflicts](https://github.com/eliottcassidy2000/math/blob/f20e9c705f2de124f0d370e65525f562742066cb/research/ramanujan-gilbreath-twelfth-mark-opens-mod13-quartet-family.md) use whole named sets, and [Ferrers-style marked CRT completions](https://github.com/eliottcassidy2000/abstract-structures/blob/989d152d05632480800485f5750503d145267164/abstract-concepts/forced-double-buckets-and-nonindependent-crt-completions.md) retain a closure state. These are finite-field head assignments, not actual prime packets.
