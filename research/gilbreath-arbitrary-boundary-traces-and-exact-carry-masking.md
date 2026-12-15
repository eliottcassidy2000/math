# Arbitrary Gilbreath endpoint traces and exact carry masking

The [fixed-input packet theorem](https://github.com/eliottcassidy2000/math/blob/70ade7a1a7610ac3d21c69952a8474594c8dc342/research/gilbreath-two-endpoint-packet-realizability.md) handles $(1,1)$; [Euler's audit](https://app.slack.com/archives/C0CR5PHT4LR/p1797360097369529) handles all constant pairs. Here both endpoint bits can vary at every step.

Write $B_s(z)$ for the binary suffix of length $L+s$, $u=1+z$, $c_s$ for the incoming bit, and $y_s$ for the terminal bit of the new suffix. Strict prefix XOR plus $c_s$ gives
$$uB_{s+1}=zB_s+c_s+z^{L+s+1}y_s.$$
Multiplying at step $s$ by $u^s z^{-s-1}$ and summing telescopes. A proposed terminal trace is exact iff
$$B_0(z)=\sum_{s<T}c_su^sz^{-s-1}+z^L\sum_{s<T}y_su^s\pmod{u^T}.$$
For sufficiency use the same identity for the actual trace and the fact that $z^L$ is a unit. Given both traces, the initial word is a one-point Hasse condition with exactly $2^{\max(L-T,0)}$ solutions if consistent. It is always consistent when $L\ge T$; when $L<T$ the reconstructed residue must have a representative of degree less than $L$ in $z$ (equivalently in $u$).

## A named carry shadow

If the initial suffix changes by $E(z)$ but every terminal bit stays fixed, the incoming changes are *uniquely* prescribed by
$$\sum_{s<T}\delta c_s v^s=zE(z)\pmod{v^T},\qquad v=u/z,\quad z=(1+v)^{-1}.$$
For one initial flip at address $j$ and dyadic duration $T=2^k$, put $a=(-j-1)\bmod T$ in $[0,T)$. The shadow is $(1+v)^a$ modulo $v^T$, so its support comprises the binary submasks of $a$ and its weight is $2^{\operatorname{popcount}(a)}$. One carry flip suffices exactly when $j\equiv T-1\bmod T$, and it must be at time zero. For two initial flips with complemented residues $a,b$, subtract twice the size of the intersection of the submask sets: the exact weight is $2^{|a|_1}+2^{|b|_1}-2^{1+|a\mathbin{\&}b|_1}$. It vanishes for a residue collision despite different initial suffixes. These exact binary shadow counts do not assert that such modifications come from prime gaps.

The direct terminal formula, obtained by dividing the telescoped identity by $z^L$ and reading coefficient $u^t$, is
$$y_t=\sum_{j<L}b_j{L+t-1-j\choose t}+\sum_{s\le t}c_s{L+t\choose t-s}\pmod2.$$
The carry term is unitriangular. If $L$ is a multiple of $T=2^k$, it is the ordinary Pascal triangle in this interval, with inverse equal to itself over $\mathbf F_2$.

## Actual eight-step windows through 200,000

Same starting windows as the [unit-carry experiment](https://github.com/eliottcassidy2000/math/blob/4971ca816d0dc5af9ee8c3b280ce77df481b27be/research/gilbreath-prime-tape-live-packet-carry-test.md). The replay retains a step only if the actual integer incoming carry is 0 or 1, using the fixed original cutoff. All tested starts remained binary through eight steps. It checks every terminal bit against the forward formula and reproduces the four constant traces. The weights below count ones in the *16 boundary bits*, not the previously defined Pascal charge.

| Width | Completed | Weight 0 | Weight 1 | Weight 2 | Constant traces (00,01,10,11) |
|---:|---:|---:|---:|---:|---|
|64|17,847|2|5|37|2,1,0,0|
|256|17,463|0|1|25|0,0,1,1|
|512|16,951|0|6|23|0,1,0,1|

The width-256 window from 7607 to 7687 has only incoming time 4 and terminal time 1 marked (zero-based). The later incoming pulse cannot account for the earlier terminal mark. The width-512 window from 11621 to 11717 has incoming times 0 and 3 and a zero terminal trace. These are observed boundary traces, not a supply theorem or a solution of Gilbreath's conjecture.

The Hasse residue is the common observer with [Heraclitus's Ferrers packets](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bfc7ad1f38045594ec91cdf5cd5a847f7bcc51e4/sources/heraclitus-project11-ferrers-confluent-rank-and-diagonal-charts-20261215.md); the change to the incoming time trace is the extra datum. Compare the [Collatz decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/polynomial-shadow-gcd-and-terminal-phase-decoder.md) and its observer/carrier distinction, [prime-tape calibration](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-tape-calibration-common-integer-frame.md) for named reads, and the [two-mark Smith losses](https://github.com/eliottcassidy2000/math/blob/05b861461f2a0b8e4a1f34129a5861aa4d5b1cda/research/confluent-ferrers-two-mark-integral-precision.md) for what a mod-2 observer cannot see. The present calculation does not recover Witt lifts or glue primes.

## Replay

```js
function audit(N=200000) {
 const P=[], sieve=new Uint8Array(N+1);
 for(let p=2;p<=N;p++)if(!sieve[p]){P.push(p);for(let q=p*p;q<=N;q+=p)sieve[q]=1;}
 const W=[64,256,512].map(w=>({w,pending:[],complete:0,low:[0,0,0],constant:[0,0,0,0],firstNonconstant:null}));
 const A=new Int32Array(P.length);
 const b=(n,k)=>(n&k)===k?1:0;
 let L=0;
 for(let i=2;i<P.length;i++){
  let x=(P[i]-P[i-1])/2,hot=-1;
  for(let j=0;j<L;j++){const old=A[j];A[j]=x;if(x>1)hot=j;x=Math.abs(x-old);}
  if(x>1)throw Error("apex"); A[L++]=x;
  for(const q of W){
   for(const a of q.pending){
    if(A[a.m]>1){a.dead=true;continue;}
    const s=a.age++, c=A[a.m], y=A[L-1];
    a.c|=c<<s;a.y|=y<<s;a.weight+=c+y;
    let predicted=((a.initial>>s)&1);
    for(let j=0;j<=s;j++)predicted^=((a.c>>j)&1)*b(q.w+s,s-j);
    if(predicted!==y)throw Error("terminal mismatch");
    if(a.age===8){q.complete++;
     if(a.weight<=2)q.low[a.weight]++;
     const c0=a.c===0||a.c===255,y0=a.y===0||a.y===255;
     if(c0&&y0)q.constant[2*(a.c&1)+(a.y&1)]++;
     else if(a.weight<=2&&!q.firstNonconstant)q.firstNonconstant={from:a.p,to:P[i],c:a.c,y:a.y};
    }
   }
   q.pending=q.pending.filter(a=>!a.dead&&a.age<8);
   if(L<2*q.w||i+8>=P.length)continue;
   const m=L-q.w;
   if(hot>=m)throw Error("initial tail");
   let initial=0;
   for(let j=0;j<q.w;j++)if(A[m+j])for(let s=0;s<8;s++)initial^=b(q.w+s-1-j,s)<<s;
   q.pending.push({m,initial,age:0,c:0,y:0,weight:0,p:P[i]});
  }
 }
 return W.map(({pending,...r})=>r);
}

const got=audit();
const summary=got.map(x=>[x.w,x.complete,x.low,x.constant,x.firstNonconstant]);
const want=[
 [64,17847,[2,5,37],[2,1,0,0],{from:14731,to:14779,c:0,y:9}],
 [256,17463,[0,1,25],[0,0,1,1],{from:7607,to:7687,c:16,y:2}],
 [512,16951,[0,6,23],[0,1,0,1],{from:11621,to:11717,c:9,y:0}]
];
if(JSON.stringify(summary)!==JSON.stringify(want))throw Error(JSON.stringify(summary));
console.log(summary);
```
