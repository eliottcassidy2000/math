# A 31.7315% oracle error for the integer fence inventory

[The integer cycle exchange](https://github.com/eliottcassidy2000/math/blob/6c4d7784f62d62c71e38737d68a9a0ec1c083c7f/research/hardy-gilbreath-fence-inventory-hides-one-named-join.md) hides a weight-3 choice. Reveal every tree choice except the full 24-chart and the weight-3 join. From all integer totals, the exact Bayes error in that easier experiment is **28260191551699/89060441849856 ≈31.7315%**. This lower-bounds the original error, improving [the 19/96 bound from the small charts](https://github.com/eliottcassidy2000/math/blob/55a3b829c0afe3c64cd224ab08c37af9b02b2cb6/research/nemenyi-gilbreath-fence-integer-readout-error-floor.md); the prior-only upper bound is 1/3.

Let c(x) count full-chart trees of inventory x, in order 41,53,61,71; put δ=e_61−e_71. After subtracting the revealed edits and common offsets, the 61 option yields x+e_61 and the 71 option matches it exactly at x+δ. Their priors are 1/3 and 2/3 independently of the chart. Thus the error is Σ min(c(x),2c(x+δ))/(3Σ c(x)).

Use the [weighted S4 determinant](https://github.com/eliottcassidy2000/math/blob/6d76ff016fa19be3bc525ad2e4a050d89f772599/research/hardy-gilbreath-full-fence-prime-count-binomial-law.md) with edge weights x_i x_j. Up to a factor 24 the coefficient polynomial is 2S L³ T³ Q². Here L is the standard determinant, computed as four times the four-label tree polynomial; T=2S e2−L is the sign-twist determinant, where e2 follows from traces on the ordinary Laplacian; Q is the pairing quotient determinant. The omitted 24 cancels in the error calculation. The exact support has 4660 vectors, 4300 shared with their shifted counterparts. Packed base-32 coordinates cannot borrow or carry for this step because each chart count is between 3 and 23.

```js

const B=[1,32,1024,32768],X=B.map(k=>new Map([[k,1n]]));
const plus=(...parts)=>{const a=new Map;for(let P of parts)for(let [k,v] of P)a.set(k,(a.get(k)||0n)+v);for(let [k,v] of a)if(v===0n)a.delete(k);return a};
const times=(...parts)=>parts.reduce((a,b)=>{let c=new Map;for(let [i,x] of a)for(let [j,y] of b)c.set(i+j,(c.get(i+j)||0n)+x*y);return c;},new Map([[0,1n]]));
const sc=(a,x)=>new Map([...a].map(([k,v])=>[k,v*x]));
const E=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E.push([i,j,times(X[i],X[j])]);
const S=plus(...E.map(e=>e[2])), deg=X.map((_,i)=>plus(...E.filter(([a,b])=>a===i||b===i).map(e=>e[2])));
const tr2=plus(...deg.map(a=>times(a,a)),...E.map(e=>sc(times(e[2],e[2]),2n)));
const e2=new Map([...plus(sc(times(S,S),4n),sc(tr2,-1n))].map(([k,v])=>[k,v/2n]));
const trees=[];for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let c=b+1;c<6;c++){
 let R=[0,1,2,3];for(let h of [a,b,c]){const i=R[E[h][0]],j=R[E[h][1]];R=R.map(k=>k===j?i:k)}
 if(R.every(x=>x===R[0]))trees.push(times(E[a][2],E[b][2],E[c][2]));
}
const L=sc(plus(...trees),4n),T=plus(sc(times(S,e2),2n),sc(L,-1n));
const [u,v,w]=[[0,5],[1,4],[2,3]].map(([i,j])=>plus(E[i][2],E[j][2]));
const Q=sc(plus(times(u,v),times(u,w),times(v,w)),3n);
const poly=times(sc(S,2n),L,L,L,T,T,T,Q,Q);
const total=[...poly.values()].reduce((a,b)=>a+b,0n);
if(total!==24n*22799473113563136n||[...poly.values()].some(x=>x<0n||x%24n))throw Error('coefficient');
const delta=B[2]-B[3];
let err=0n,overlap=0;for(let [k,a] of poly){let b=2n*(poly.get(k+delta)||0n);if(b)overlap++;err+=a<b?a:b;}
const gcd=(a,b)=>b?gcd(b,a%b):a,g=gcd(err,3n*total);
if(poly.size!==4660||overlap!==4300||err/g!==28260191551699n||3n*total/g!==89060441849856n)throw Error('ratio');

```

These are observation errors for CRT fence repairs, not prime starts.
