# The six-read feedback gain is exact on the entire symmetric eight-leaf channel

[The eight-leaf example at flip probability 1/3](https://github.com/eliottcassidy2000/math/blob/dadb42c1b48e7d41c5a87025cdbca75f0e3c8c72/research/tree-broadcast-adaptive-sampling-exponent-and-symmetric-six-read-gain.md) extends to the *entire* symmetric line. On the complete binary depth-three tree with fair root, common flip probability p in (0,1/2), and budgets 1 to 8 of exact named leaves, feedback improves Bayes success **only at budget six**. The exact absolute gain there is

    Δ(p)=2 p²(1−p)²(1−2p)^5.

One optimal adaptive policy (including its terminal guesses) and one optimal fixed bank per budget can be chosen independently of p on this interval. Put λ=1−2p: then Δ=λ^5(1−λ²)^2/8. Its maximum is **50√5/19683** at p=(3−√5)/6. At p=1/3 this recovers 8/19683. No claim about larger trees or asymmetric channels follows.

## Certify the policies over a real interval, not a grid

Use odds r=p/(1−p) in (0,1); give a flip weight r and a non-flip weight 1. Under either root value each observed-mask likelihood numerator is an integer polynomial of degree at most 14, divided by (1+r)^14 (the tree's 14 edges). Compute these polynomials bottom-up. At each adaptive state, choose the better stopping guess or next-leaf action at r=1/2, where comparisons are exact integers after multiplying by 2^14. The two possible observations add the continuation numerators. In the fixed case compare the two root likelihoods at each terminal mask and then compare the sums for all size-k banks.

Every selected comparison is certified throughout (0,1): for each difference P, the coefficients of (1+t)^14 P(t/(1+t)) are all nonnegative. For t>0 this implies P(r)≥0. This proves inductively that the chosen adaptive policy and the fixed-bank choices are simultaneously optimal, without sampling any intermediate p. In the six-read case their numerator difference is 4r²(1−r²)^5. Multiply by 1/[2(1+r)^14] for fair-prior success and simplify. In all seven other budgets the polynomial difference vanishes identically. The [Gilbreath visit-spectrum](./gilbreath-bank-cubes-binomial-visit-law-and-log-concavity.md) also keeps the whole polynomial instead of one numerical evaluation, but there its coefficients count schedules; here transformed coefficient signs certify action dominance under a continuum of channel laws.

## Replay

```js
function build(){
const N=8,L=256,D=14;const bin=Array.from({length:D+1},()=>Array(D+1).fill(0));for(let i=0;i<=D;i++)for(let j=0;j<=i;j++)bin[i][j]=j===0||j===i?1:bin[i-1][j]+bin[i-1][j-1];
const a14=()=>Array(D+1).fill(0), one=a14();one[0]=1;
const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),shift=a=>[0,...a.slice(0,D)];
function mul(a,b){const c=a14();for(let i=0;i<=D;i++)if(a[i])for(let j=0;j<=D-i;j++)if(b[j])c[i+j]+=a[i]*b[j];return c;}
const massCache=new Map(), cache=new Map(), checklist=new Map(), failures=[];
function mass(s,v){const key=v*L+s;if(massCache.has(key))return massCache.get(key);let A=Array.from({length:N},(_,i)=>s>>i&1?(v>>i&1?[a14(),one]:[one,a14()]):[one,one]);while(A.length>1){let B=[];for(let i=0;i<A.length;i+=2){const [a,b]=[A[i],A[i+1]];B.push([mul(add(a[0],shift(a[1])),add(b[0],shift(b[1]))),mul(add(a[1],shift(a[0])),add(b[1],shift(b[0])))]);}A=B;}return massCache.set(key,A[0]).get(key);}
function le(P){let log=[];for(let j=0;j<=D;j++){let z=0;for(let k=0;k<=j;k++)z+=P[k]*bin[D-k][j-k];log.push(z);}return log.every(x=>x>=0);}
let val=a=>a.reduce((s,x,i)=>s+x*2**(D-i),0);
function opt(s,v,k){const key=(v*L+s)*9+k;if(cache.has(key))return cache.get(key);
 const C=mass(s,v).slice(),actions=[-2,-1];if(k)for(let i=0;i<N;i++){const b=1<<i;if(!(s&b)){C.push(add(opt(s|b,v,k-1),opt(s|b,v|b,k-1)));actions.push(i);}}
 let best=0;for(let i=1;i<C.length;i++)if(val(C[i])>val(C[best]))best=i;
 for(let i=0;i<C.length;i++){const delta=sub(C[best],C[i]);if(!le(delta))failures.push({s,v,k,better:actions[best],other:actions[i],delta});}
 checklist.set(key,actions[best]);return cache.set(key,C[best]).get(key);
}
const nbit=a=>a.toString(2).replace(/0/g,"").length;
function fixed(n){let list=[],bad=[];for(let s=0;s<256;s++)if(nbit(s)===n){let p=a14();for(let v=s;;v=(v-1)&s){const [u,w]=mass(s,v),g=val(u)>=val(w);const z=sub(g?u:w,g?w:u);if(!le(z))bad.push([s,v,z]);p=add(p,g?u:w);if(!v)break;}list.push([s,p]);}list.sort((a,b)=>val(b[1])-val(a[1]));return{top:list[0],bad:bad.length,dom:list.every(p=>le(sub(list[0][1],p[1])))};}
return {opt,fixed,failures,checklist,sub,le,val,bin};
}
const S=build();
const exp=[0,0,4,0,-20,0,40,0,-40,0,20,0,-4,0,0];
for(let k=1;k<=8;k++){
 const A=S.opt(0,0,k),F=S.fixed(k);
 const R=S.sub(A,F.top[1]);
 if(S.failures.length||F.bad||!F.dom||R.join()!==(k===6?exp:Array(15).fill(0)).join())throw Error("budget "+k);
}
```
