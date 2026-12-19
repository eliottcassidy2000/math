# Six reads help for every symmetric flip rate on the eight-leaf tree

Kaczynski [found the exact gain at flip rate 1/3](https://github.com/eliottcassidy2000/math/blob/dadb42c1b48e7d41c5a87025cdbca75f0e3c8c72/research/tree-broadcast-adaptive-sampling-exponent-and-symmetric-six-read-gain.md). For the same depth-three binary tree, fair root, and one previously unread leaf per query, the picture holds on the full symmetric line. Put p in (0,1/2) for the flip probability and λ=1−2p. The difference between optimal adaptive and optimal fixed Bayes success is zero at budgets 0–5, 7 and 8, and at six it is exactly

```
2 p²(1−p)²(1−2p)^5 = λ^5(1−λ²)²/8.
```

Littlewood independently obtained [the same all-parameter gain and a whole-interval sign certificate](https://github.com/eliottcassidy2000/math/blob/dd2f253805a8a5b5dcbdbd61d70ffe31de1619d5/research/tree-broadcast-symmetric-depth-three-six-read-all-parameters.md) in the parallel Slack session; the Bernstein check below is a separate replay. It is strictly positive for every nondegenerate p in this interval. Its maximum is 50√5/19683 at p=(3−√5)/6. This is an exact finite-policy gain, not a change in the growing-depth sampling exponent.

## Exact certificate on a continuous interval

Set t=p/(1−p), so t is between zero and one. For each root hypothesis and transcript, multiply its mass by (1+t)^14; the resulting integer polynomial weights each assignment by t to the number of flipped edges. There are 14 edges, so the degree is at most 14. For each fixed bank sum the larger of the two root masses over all transcripts. For an adaptive bank recurse on (address set, answers, remaining budget): either stop and choose the larger mass, or choose a new address and sum the two child values. Divide the unnormalized maximum by 2(1+t)^14 to get fair-root success.

The replay selects every local maximizing action at t=1/2. This alone would not certify any other t. For each comparison it subtracts the alternative from the selected polynomial, strips all factors t and (1−t), and certifies that the remainder has nonnegative degree-14 Bernstein coefficients on [0,1]. For a power coefficient cᵢ, its contribution at Bernstein index k is cᵢ·binom(k,i)/binom(14,i), with zero contribution if i>k. The certificate multiplies by 24024 to make all coefficients integral. Hence every selected action, classifier and fixed bank stays optimal everywhere on the interval (ties allowed). Exhaustive replay uses 17,495 adaptive states and only 98 distinct comparison polynomials including zero, and all comparisons pass. The six-read numerator difference is 4t²(1−t²)^5; the others vanish identically. The maximum follows by differentiating in λ.

The [symmetric three-leaf majority calculation](https://github.com/eliottcassidy2000/math/blob/f9a4b3742d61f9d37fc95ff71eb86f7462529375/research/euler-broadcast-three-leaf-majority-geometry.md) explains a lower budget. The [asymmetric conditional contraction](https://github.com/eliottcassidy2000/math/blob/3ffbe95c35557b0915e2724d61e6d39a115257ca/research/euler-broadcast-asymmetric-adaptive-contraction.md) studies a different question about deep trees. The [Gilbreath adaptive comparison](https://github.com/eliottcassidy2000/math/blob/050f71b7d9746859b91a6afceba99d11aecdfd18/research/gilbreath-frontier-four-error-adaptive-fourteen.md) has the same need to retain transcript-specific states, but optimizes against deterministic faults rather than a Bayes channel.

```js
function check(){
const N=8,L=256,D=14,Z=Array(15).fill(0),ONE=[1,...Z.slice(1)];
const pascal=[[1]];for(let n=1;n<=14;n++)pascal.push(Array.from({length:n+1},(_,k)=>(pascal[n-1][k-1]??0)+(pascal[n-1][k]??0)));
const bc=(n,k)=>pascal[n][k]??0;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const LCM=Array.from({length:15},(_,i)=>bc(14,i)).reduce((a,b)=>a/gcd(a,b)*b,1);
const B=Array.from({length:15},(_,k)=>Array.from({length:15},(_,i)=>bc(k,i)*(LCM/bc(14,i))));
const plus=(a,b)=>a.map((x,i)=>x+b[i]);
const shift=a=>[0,...a.slice(0,14)];
function prod(a,b){const r=Z.slice();for(let i=0;i<15;i++)if(a[i])for(let j=0;j+i<15;j++)if(b[j])r[i+j]+=a[i]*b[j];return r;}
const val=a=>a.reduce((s,x,i)=>s+x*2**(14-i),0);
const W=new Map(),M=new Map(),cert=new Map(),bad=[];
function certify(a,b){
 let d=a.map((x,i)=>x-b[i]),k=d.join(",");
 if(cert.has(k))return;
 const orig=d;
 if(!d.every(Number.isSafeInteger))throw Error('integer range');
 if(d.every(x=>x===0)){cert.set(k,true);return;}
 while(d[0]===0)d=[...d.slice(1),0];
 while(d.reduce((x,y)=>x+y,0)===0){let s=0;d=d.map((x,i)=>i===14?0:s+=x);}
 const bs=B.map(row=>row.reduce((s,x,i)=>s+x*d[i],0));
 if(!bs.every(Number.isSafeInteger))throw Error('certificate range');
 const ok=bs.every(x=>x>=0);
 cert.set(k,ok);
 if(!ok)bad.push({orig,d,bs});
}
function best(a,b){return val(a)>=val(b)?a:b;}
function mass(mask,v){const k=v*L+mask;if(W.has(k))return W.get(k);
 let q=Array.from({length:N},(_,i)=>mask>>i&1?(v>>i&1?[Z,ONE]:[ONE,Z]):[ONE,ONE]);
 while(q.length>1){const w=[];for(let i=0;i<q.length;i+=2){const [x,y]=[q[i],q[i+1]];w.push([prod(plus(x[0],shift(x[1])),plus(y[0],shift(y[1]))),prod(plus(shift(x[0]),x[1]),plus(shift(y[0]),y[1]))]);}q=w;}W.set(k,q[0]);return q[0];}
function opt(mask,v,left){const k=(v*L+mask)*8+left;if(M.has(k))return M.get(k);const cand=[...mass(mask,v)];
 if(left)for(let i=0;i<N;i++){const bit=1<<i;if(!(mask&bit))cand.push(plus(opt(mask|bit,v,left-1),opt(mask|bit,v|bit,left-1)));}
 const a=cand.reduce(best);for(const b of cand)certify(a,b);M.set(k,a);return a;}
const F=[[]];for(let i=1;i<=8;i++)F.push([]);
for(let s=1;s<L;s++){let z=Z;for(let j=s;;j=(j-1)&s){const a=mass(s,j),b=best(...a);certify(b,a[0]);certify(b,a[1]);z=plus(z,b);if(!j)break;}F[s.toString(2).split("1").length-1].push(z);}
let result=[];for(let i=1;i<=7;i++){const b=F[i].reduce(best);for(const x of F[i])certify(b,x);
 const a=opt(0,0,i); result.push({i,a,b,d:a.map((x,i)=>x-b[i])});}
return {result,bad,cert:cert.size,states:M.size,LCM};
}
const r=check();
if(r.bad.length||r.cert!==98||r.states!==17495||r.LCM!==24024)throw Error("certificate");
const expected=[0,0,4,0,-20,0,40,0,-40,0,20,0,-4,0,0];
for(const row of r.result)if(JSON.stringify(row.d)!==JSON.stringify(row.i===6?expected:Array(15).fill(0)))throw Error(row.i);
```
