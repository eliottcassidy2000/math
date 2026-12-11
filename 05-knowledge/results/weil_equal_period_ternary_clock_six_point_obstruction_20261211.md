# Six-point relative-phase obstructions persist for equal-period ternary clocks

There are two ternary necklaces of the **same** least period 30,030 for which all mixed correlations through order five are blind to a relative half-shift, and a six-point read distinguishes it. This strengthens [Riemann's sharp rational-alphabet result](https://github.com/eliottcassidy2000/math/commit/62d0bdde2fbef86fd684a63a874dc9aeb7974b07), whose six-point witness has unequal periods. The five-point bound when the two 2-adic valuations differ is also sharp; for unrestricted real words there is no uniform finite bound. The repair uses mixed correlations known as functions of shift with adaptive choices of the within-word lags. It is not a claim that a single scalar correlation value suffices, or that these examples are realized by Rule 30.

## The only new cost is the top binary frequency

For a word a of least period P, let S_a be its Fourier support in Z/P. A d-point feature is a product a(t)a(t+ℓ₁)…a(t+ℓ_(d−1)), with lags allowed to repeat. A frequency k occurs in some d-point feature iff it belongs to the d-fold sumset d S_a. Indeed Fourier-transforming the feature's coefficient at k in the lags independently gives the products of Fourier coefficients at all ordered d-tuples summing to k. This is exact, not a generic noncancellation heuristic.

Write P=p^e M with p∤M and use the primary Fourier coordinates (i,θ). Least period implies that S_a contains an (i,θ) with p∤i. Rationality gives full Galois symmetry, including automorphisms acting in one primary coordinate only. Two cases follow.

- For p odd, using differences between (i,θ) and its p-primary Galois conjugates gives every pure p-primary frequency: any residue is a difference of two units. For p=2 those differences give every *even* pure 2-primary frequency, so two points suffice for all orders below the clock's highest power of two. Differences are sums because the original word is real.
- For the **top** 2-primary order, keep the odd i and use the odd-primary Galois action θ↦−2θ. Then (i,θ)+(i,θ)+(i,−2θ)=(3i,0), of the required full order. Three points suffice. More precisely two points see a primitive pure 2-primary frequency exactly when some fiber at fixed θ contains both an even and an odd i: a difference yields such a frequency iff the two residues have opposite parity at the same θ. The binary argument forces that mixing; the ternary examples below do not have it.

For two words of least periods P,Q, lift the chosen features to the common clock lcm(P,Q). On each prime-power part p^s of gcd(P,Q), choose features with nonzero coefficients at the same primitive character of order p^s. The coefficient of their mixed correlation on that character is nonzero, and shifting one word by δ multiplies it by a p^s-th root encoding δ mod p^s. CRT recovers the relative phase mod gcd(P,Q), which is exactly the quotient by common rotations. Odd parts need two points per arm. The binary part needs at most three per arm, or two on the longer 2-primary arm when the 2-adic valuations differ. This recalls the 4/5/6 upper bounds. The new statements below concern the equal-period case, genuinely unequal 2-adic valuations, and the failure over real alphabets.

## Six are necessary even at equal least periods

Combine [Riemann's rational-word upper bound](https://github.com/eliottcassidy2000/math/commit/62d0bdde2fbef86fd684a63a874dc9aeb7974b07) with a two-matching support construction, suggested by [Nemenyi's equal-clock binary example](https://github.com/eliottcassidy2000/math/commit/00dbf5e39444765106b3145ce3f5b45b3d2668c6). On the common clock 30,030 use CRT coordinates x mod 2, y₁,…,y₄ mod 3,5,7,11 respectively, and z mod 13. Let g_j on axis j equal 1 at 0, −1 at 1, zero elsewhere. Define
```
a = (−1)^x [1_(z=0) g₁g₂ + 1_(z=1) g₃g₄],
b = (−1)^x [1_(z=0) g₁g₃ + 1_(z=1) g₂g₄].
```
Both words are ternary {-1,0,1}: the selector's two slices are disjoint. Both have the full least period, since no prime-order shift preserves either word. On the four y-primary spectral axes, a sees exactly the nonzero patterns {1,2} and {3,4}; b sees {1,3} and {2,4}. The selector frequency is irrelevant to this distinction.

Every feature with an even number of factors is invariant under shifting x by one. To detect that half-shift in a mixed correlation of total order at most five, *both* features must have odd order, so the only possible splits are 1+1, 1+3 and 3+1. The degree-one supports are disjoint on the y axes. A triple from b cannot match one of a's degree-one edges: each endpoint of that edge lies in a different b-block, and the other coordinate of each b-block must cancel to zero. A block selected just once cannot cancel its partner coordinate, requiring at least two selections of each block, or four total. The same argument with the matchings reversed excludes 3+1. Thus every mixed correlation through order five is unchanged under shifting one word by 15,015; this uses the actual equality of the two least periods.

For a literal distinguishing read, choose δ_a even, zero on z and on axes 3,4, and +1 on axes 1,2. Similarly choose δ_b even, zero on z and axes 2,4, and +1 on axes 1,3. Correlate the cubic features a(t)²a(t+δ_a) and b(t)²b(t+δ_b), counting the repeated observation at t. At z=0 the two cubics coincide with the sign times the zero-coordinate indicators on their selected edges. The products force y₁=y₂=y₃=0 and leave 11 choices of y₄ and two of x. At z=1 their product sums to zero because a centered unpaired axis occurs. The integer correlation sum is 22 at shift zero and −22 at the half-shift. This gives a sharp equal-period six-point obstruction; the earlier small 6/10 example has unequal periods.

## Two related boundaries

Let g_M on an odd clock M be 1 at 0, −1 at 1 and 0 elsewhere. The ternary word
```
a_M(t) = 1 + (−1)^t g_M(t mod M)
```
has least period 2M for M=3 and M=5. Averaging over the odd coordinate makes its parity coefficient zero. The same holds for every two-point feature: expansion gives a constant, two terms linear in g_M (each averages to zero), and a term even in the parity sign. But the three distinct lags 0,M,1 give the alternating sum −2 on the full 2M-clock, so the parity frequency is present.

- **Five when the 2-adic lengths differ:** take a₃ and the binary word (1,1,0,0) of period four. The latter misses parity with one point but reads it with its adjacent pair. Together at least five points are necessary; the chosen triple and pair give mixed sums 0 and 2.

Rationality is substantive. For unrestricted real words there is no uniform finite order: for a prescribed D≥2 choose a prime P>2D² and take cos(2πt/P) and cos(2πDt/P). Both have least period P. A mixed correlation of total degree ≤D can only combine Fourier sums a+Db=0 mod P with |a|+|b|≤D. The size bound rules out wraparound and the only equality is a=b=0. Thus every such correlation is independent of the relative phase. The issue is the support, not a numerically small coefficient.


## Replay and archive links

The exact replay checks 29,358 primitive ternary words at periods ≤9, 62,742 pure-frequency tests, 32 matching-pattern exclusions, the exact period of both large witnesses, and their signed correlation. The transfer from Galois support to short product features uses the same feature identity as the [composite binary repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796989769167709). [Shannon's fixed lag banks](https://github.com/eliottcassidy2000/math/commit/90e7a88c97a4c5086e31022f3dc57359cd442094) concern the different question of how many preselected lags are needed. [The finite cap-16 address loss](https://github.com/eliottcassidy2000/math/commit/e8fe1fea8c2e0cd49fd1507753b451dde736544d) supplies the exact relative-rotation quotient. None of the witnesses is asserted to occur as a physical Rule 30 stripe.

```javascript
function replay(){
 const assert=c=>{if(!c)throw Error("replay");};
 const mod=(x,n)=>(x%n+n)%n;
 const phi=[null];
 function divide(f,g,keep){
  const a=[...f],q=Array(Math.max(0,f.length-g.length+1)).fill(0);
  for(let i=a.length-1;i>=g.length-1;i--){
   const c=a[i],s=i-g.length+1;q[s]=c;
   for(let j=0;j<g.length;j++)a[s+j]-=c*g[j];
  }
  const r=a.slice(0,g.length-1);
  if(keep)return r;
  assert(r.every(x=>!x));return q;
 }
 for(let n=1;n<=9;n++){
  let f=Array(n+1).fill(0); f[0]=-1;f[n]=1;
  for(let d=1;d<n;d++)if(n%d===0)f=divide(f,phi[d],false);
  phi[n]=f;
 }
 function support(a){
  const n=a.length;
  return Array.from({length:n},(_,k)=>{
   const v=Array(n).fill(0);
   for(let t=0;t<n;t++)v[k*t%n]+=a[t];
   return divide(v,phi[n],true).some(x=>x!==0)?k:-1;
  }).filter(x=>x>=0);
 }
 const primitive=a=>!a.some((_,i)=>i>0&&a.length%i===0&&a.every((v,t)=>v===a[t%i]));
 let words=0,checks=0,triples=0;
 for(let n=2;n<=9;n++){
  const powers=[];
  for(let p=2;p<=n;p++)if(!Array.from({length:p-2},(_,i)=>i+2).some(d=>p%d===0))
   for(let q=p;n%q===0;q*=p)powers.push([p,q]);
  for(let mask=0;mask<3**n;mask++){
   const w=Array.from({length:n},(_,i)=>Math.floor(mask/3**i)%3);
   if(!primitive(w))continue;
   ++words;
   const s=support(w),s2=new Set(s.flatMap(i=>s.map(j=>(i+j)%n)));
   const s3=new Set([...s2].flatMap(i=>s.map(j=>(i+j)%n)));
   for(const [p,q] of powers){
    const k=n/q;
    if(!s.includes(k)&&!s2.has(k)){
     assert(p===2&&s3.has(k));++triples;
    }
    ++checks;
   }
  }
 }
 const tern=M=>Array.from({length:2*M},(_,t)=>1+(t%2?-1:1)*(t%M===0?1:t%M===1?-1:0));
 const bin=[1,1,0,0];
 function feature(w,ls){return w.map((_,t)=>ls.reduce((z,l)=>z*w[(t+l)%w.length],1));}
 const alt=w=>w.reduce((s,a,t)=>s+(t%2?-1:1)*a,0);
 const U=tern(3),V=tern(5);
 for(const w of [U,V,bin])assert(primitive(w)&&alt(w)===0);
 for(const w of [U,V]){
  for(let l=0;l<w.length;l++)assert(alt(feature(w,[0,l]))===0);
  assert(alt(feature(w,[0,w.length/2,1]))===-2);
 }
 assert(alt(feature(bin,[0,1]))===1);
 const corr=(a,b,L,s)=>Array.from({length:L},(_,t)=>a[t%a.length]*b[mod(t+s,b.length)]).reduce((u,v)=>u+v);
 const A=feature(U,[0,3,1]),B=feature(V,[0,5,1]),C=feature(bin,[0,1]);
 const sixth=[corr(A,B,30,0),corr(A,B,30,1)],fifth=[corr(A,C,12,0),corr(A,C,12,1)];
 assert(sixth[0]-sixth[1]===4 && fifth[1]-fifth[0]===2);
 const g=(t,n)=>t%n===0?1:t%n===1?-1:0;
 const odd=M=>Array.from({length:3*M},(_,t)=>1+g(t,3)*g(t,M));
 const [u,v]=[odd(5),odd(7)];
 const read3=w=>[0,1,2].map(j=>w.reduce((s,x,t)=>s+(t%3===j?x:0),0));
 for(const w of [u,v]){assert(primitive(w)&&new Set(read3(w)).size===1&&new Set(read3(feature(w,[0,0]))).size>1);}
 const fourth=[0,1,2].map(z=>corr(feature(u,[0,0]),feature(v,[0,0]),105,z));
 assert(fourth[0]>fourth[1]&&fourth[1]===fourth[2]);
 const axes=[3,5,7,11], n=2*13*axes.reduce((s,x)=>s*x,1);
 const Ablocks=[[0,1],[2,3]],Bblocks=[[0,2],[1,3]];
 const make=blocks=>Array.from({length:n},(_,t)=>{
  const z=t%13;if(z>1)return 0;
  return (t%2?-1:1)*blocks[z].reduce((a,j)=>a*g(t,axes[j]),1);
 });
 const a=make(Ablocks),b=make(Bblocks);
 for(const w of [a,b])for(const p of [2,3,5,7,11,13])assert(w.some((v,t)=>v!==w[(t+n/p)%n]));
 const mask=(p,q)=>(1<<p)+(1<<q);
 const am=Ablocks.map(x=>mask(...x)),bm=Bblocks.map(x=>mask(...x));
 let patternChecks=0;
 for(const [left,right] of [[am,bm],[bm,am]])for(const wanted of left)
  for(const i of right)for(const j of right)for(const k of right){
   const once=(i^j^k)&~(i&j&k),possibly=i|j|k;
   assert((wanted&~possibly)!==0||(once&~wanted)!==0);++patternChecks;
  }
 const shift=ij=>Array.from({length:n},(_,i)=>i).find(t=>!(t%2)&&!(t%13)&&axes.every((p,j)=>t%p===Number(ij.includes(j))));
 const fa=feature(a,[0,0,shift(Ablocks[0])]),fb=feature(b,[0,0,shift(Bblocks[0])]);
 const equal=[corr(fa,fb,n,0),corr(fa,fb,n,n/2)];
 assert(equal[0]===22&&equal[1]===-22);
 return {words,checks,triples,sixth,fifth,fourth,n,equal,patternChecks};
}
console.log(replay());
```
