# Two adjacent hot Gilbreath carries can cool at the same seam

The [known binary-drive decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/6bb58a082680be49e0cea393344ef6455c0a718c/abstract-concepts/pascal-coset-weighted-fold-and-cooling.md) describes a single hot register after a binary prefix. Here two consecutive registers may both start hot. Their first simultaneous permanent binary suffix can be certified without spending two separate worst-case cooling budgets.

Let the drive b_i be binary and let the two aligned carries follow
```
u_i = |u_(i−1)−b_i|,    v_i = |v_(i−1)−u_i|,
u_0=U≥2,    0≤v_0≤H.
```
Take T to be the first time u_T=1, assuming it exists, and S=Σ_(i=1)^T u_i. For H≥1 the **exact** worst possible value of v_T is
```
max(1,H−S).
```
Consequently both carries are thereafter binary whenever S≥H−1, and if S is smaller the choice v₀=H witnesses failure at T. In particular U(U−1)/2≥H−1 guarantees co-cooling at T for *every* binary drive that reaches T. This quadratic budget is sharp among binary drives: all ones reaches T with the smallest possible S, namely U(U−1)/2.

Before T the u heights are positive, nonincreasing, and drop by at most one per step. The interval 0≤v_i≤u_i is forward invariant up to T: after a decrement of u, the former upper endpoint exceeds the new u by at most one, and the next absolute difference is still within the new interval. A trajectory staying above u throughout only subtracts u_i. It therefore finishes at H−S or lower. If H−S>1, the trajectory from H really stays above u at each step: its tail debt H−Σ_(j≤i)u_j is at least 2+u_(i+1)>u_i for i<T, and at least 2 at T. Thus this extremal value is attained. In the other case the final image consists of binary values and cannot be a singleton: at every step, the image of an interval of consecutive integers with at least two entries is still such an interval, since two neighboring inputs to an absolute difference have outputs differing by one. Hence the exact maximum is 1. After T the two registers are binary forever while the original drive stays binary.

## Genuine prime check

Start with the exact even half-gap right edge at a prime p and let a be its first terminal binary coordinate, numbered from zero. For its next two consecutive primes use the aligned later rows (the chronological index shifts by one then two). At the seam t=a−1 the actual incoming values are u₀=row₁[a] and v₀=row₂[a+1]. Use only the known binary suffix of the first row as b_i. This is the same alignment as the [older block-certificate identity](https://github.com/eliottcassidy2000/math/blob/b3c0c86fda36deb1d574fafc4e3c4f1091afd2cd/research/gilbreath_binary_tail_block_certificate_inverse_pascal_20261214.md).

At **1279 → 1283 → 1289**, a=3, u₀=3 and the actual v₀=4, so the second incoming carry is hotter than the first. The five-symbol drive is 10001. The first heights are 2,2,2,2,1, accumulating S=9. A cap of 8 covers both appends, and permits *any* second incoming height up to 8 in this local test. Both are binary after those same five sites; the actual second height is 1. Separate certificates would have to wait for future binary pulses in the first row to pay for the second carry.

The replay checks every consecutive triple of prime endpoints through 150,000 whose two marked carries start above one and whose first reaches one in the available binary suffix. This gives 2,693 cases; the simultaneous theorem applies directly whenever the actual incoming v₀≤U or S≥cap−1, covering 2,512 of the cases in this audit. These are checks on known binary suffixes, not a forward theorem guaranteeing those suffixes, the initial hot height, or a cap on prime gaps.

```js
function run(M){
const sieve=new Uint8Array(M+1),ps=[];
for(let i=2;i<=M;i++)if(!sieve[i]){ps.push(i);for(let j=i*i;j<=M;j+=i)sieve[j]=1;}
const banks=Array.from({length:3},()=>new Uint16Array(ps.length+2));banks[2][0]=1;
const diag=[];let verify=0,paired=0,examples=[],edge=[];
for(let i=3;i<ps.length;i++){
 let b=banks[i%3],old=banks[(i-1)%3],len=i-1;b[0]=(ps[i]-ps[i-1])/2;
 let H=b[0],last=b[0]>1?0:-1;
 for(let j=1;j<len;j++){b[j]=Math.abs(old[j-1]-b[j-1]);if(b[j]>1)last=j;if(b[j]>H)H=b[j];}
 edge.push({p:ps[i],i,a:last+1,H,len,row:b});if(edge.length<3)continue;
 let [x,y,z]=edge;edge.shift();
 if(x.a>=x.len)continue;let U=y.row[x.a],V=z.row[x.a+1];
 if(U<=1||V<=1)continue;
 let T=0,u=U,S=0;
 while(u>1&&x.a+T<x.len){u-=x.row[x.a+T];S+=u;T++;}
 if(u>1)continue;
 const cap=Math.max(x.H,(y.p-x.p)/2,(z.p-y.p)/2),actualV=z.row[x.a+T+1],actualU=y.row[x.a+T];
 if(actualU!==1)throw Error([x.p,x.a,T,U,actualU]);
 verify++;
 if(V<=U||S>=cap-1){if(actualV>1)throw Error([x.p,U,V,T,S,actualV]);paired++;}
 if(S>=cap-1&&examples.length<12)examples.push({p:x.p,p1:y.p,p2:z.p,a:x.a,U,V,T,S,cap,actualV,drive:[...x.row.slice(x.a,x.a+T)].join("")});
}
return {verify,paired,examples};
}
console.log(run(150000));
```
