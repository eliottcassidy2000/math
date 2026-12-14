# Restoring a finite prefix in the growing-wheel Gilbreath model

**Scope.** This is a deterministic transfer applied to the stated results of the [Perez Ibarra–Flores Rodriguez preprint](https://arxiv.org/html/2612.17568v1), not an independent audit of that paper and not a proof for primes. Their growing-wheel Granville tail theorem starts after sieving by 2. Its own good-index estimates give enough nonzero tail apex readings to restore **any finite prepended gap block**, including the original unsieved block. The full unnormalized gap edge is eventually in {0,1,2}. With only one odd gap prepended, as when attaching 2 directly to the first odd point of the sieved tail, it is eventually **exactly 1**. The same anchor preserves the exact next-gap window.

## The tail supplies nonzero creases

Let X_i=(g_(i+1)−g_i)/2−1 and A_i be the normalized apex after X_i. Given the forward filtration through g_i, A_i is a succession of folds on X_i, with its creases already fixed. Two consecutive inputs have outputs of opposite parity. Proposition 6.2 supplies two such X_i values each of conditional mass at least p=c₀q_*(n) on the forward good event G_i, which is measurable before X_i. Thus the conditional probability of an odd A_i on G_i is at least p. Proposition 6.3 implies that among n/2≤i<n at least K=ceil(κn/(32Λ)) are forward-good except on an exponentially small event; its counted set is a subset of the forward-good indices, so no backward conditioning is used here.

For precision let Y_i=1_(G_i and A_i odd). Given the past, E exp(−Y_i)≤exp(−(1−e^−1)p·1_(G_i)). Hence the exponential with increments −Y_i+(1−e^−1)p·1_(G_i) is a nonnegative supermartingale. Markov bounds the event of ≥K good indices but <pK/2 odd good readings by exp(−pK/8). Hypothesis (H2) makes the two failure bounds summable over dyadic n. Eventually A_i∈{0,1} by Theorem 1.2, so almost surely these blocks contain Ω(nq_*(n)) ones. The unnormalized tail apex, except the initial raw-gap entry, is 2A_i, since scaling commutes with every fold and a common additive shift disappears at the first difference. In Granville's model the lower count is Ω(n/log n), using the q_* estimate in the preprint's growing-wheel calculation. Only infinitely many positive tail readings are needed below.

## Prepending finitely many gaps, with a pulse budget

For a fixed prefix of m nonnegative integer gaps let L_j(k) be the apex of the last j prefix gaps followed by the first k unnormalized tail gaps, for k≥1. Splitting the two apex parents gives
```text
L_j(k)=|L_j(k−1)−L_(j−1)(k)|,     j>=1, k>=2.
```
If L_(j−1)≤2 eventually, then [0,2] is invariant for L_j and each positive driver strictly lowers any height above 2. The driver cannot eventually vanish: L_j(k−1)=L_j(k)=0 would force L_(j−1)(k)=0. Induct from the unnormalized tail. This deterministic argument holds pathwise for every choice of finite prefix, without an independence assumption between the prefix and the tail. With a single odd prefix gap and all later gaps even, the apex parity is odd at every height, so the eventual cap of 2 pins it to 1. More generally an even prefix and even tail give heights in {0,2} after absorption. An eventually zero driver cannot simply be deleted from the hypothesis: a leading pulse of height 3 on a zero tape retains height 3.

There is also a useful quantitative law. A positive L₀(k) forces some positive L_j at one of k−j,…,k, since each backward implication follows from the same recurrence. Thus j+1, not 2^j, is the maximum number of distinct base positions charged to any one positive L_j. Fix a cut k₀ after the base cap holds and let H=max(2,L₁(k₀),…,L_m(k₀)). Every later layer stays ≤H by |u−v|≤max(u,v). Once layers 0,…,j−1 have cooled, take the next j(H−2)+(j−1) positive base sites. At most j−1 of them occur in the first j−1 time positions, and each remaining base positive is charged to a driver L_(j−1) inside this stage, with multiplicity ≤j. This gives at least H−2 driver hits and cools layer j. If H=2 all layers are already cool. In particular, at most (H−2)m(m+1)/2+m(m−1)/2 positive base sites suffice after k₀. This is a pulse count, not a worst-case elapsed-time bound for arbitrary tapes.

## Exact future window, including the anchor

At a sufficiently late cut k, let σ be the sum of the normalized tail's right antidiagonal and S=Σ_(j=1)^m L_j(k). Theorem 1.4 says the tail's normalized apex after a hypothetical next input v is ≤1 exactly for 0≤v≤σ+1. Above that interval folds only translate and the normalized apex is v−σ. In original units the candidate gap is 2(v+1), and the tail apex B(v) is twice the normalized apex.

The full apex folds B(v) at the additional creases L₁(k),…,L_m(k). If 0≤c≤2 and M≥2, the preimage of [0,M] under the c-fold on the nonnegative line is [0,M+c]. Pulling [0,2] back through all the creases therefore gives exactly [0,2+S]. Thus the full apex is ≤2 if and only if
```text
v <= σ + 1 + floor(S/2).
```
For one odd anchor S=1 after absorption, so the window is unchanged and inside it the apex is exactly 1. This connects the [frozen-anchor pulse framework](https://github.com/eliottcassidy2000/math/commit/140b7b981bf755168687d79d96d7fe179a86c775) to the growing-wheel theorem without varying its probability law. The new transfer does not treat the full random set as if its earliest gaps were all even.

The preprint separately reports a finite completeness audit of 50,847,532 actual odd-prime prefixes through 10⁹ (Remark 10.4). The open prime-side obligation is to obtain the requisite uniform tail control, not to transplant independent survivor selection to primes.

## Exact replay

Run the fenced JavaScript with Node. It checks 283441 windows and 14080 finite support-charge bounds.

```js
const apex=a=>{for(;a.length>1;)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));return a[0];};
let c=0,d=0;const list=(b,k)=>Array.from({length:b**k},(_,i)=>Array.from({length:k},(_,j)=>Math.floor(i/b**j)%b));
for(let r=1;r<=5;r++)for(const x of list(3,r)){
 const w=x.map((_,i)=>apex(x.slice(i))).reverse(), sig=w.reduce((a,b)=>a+b,0);
 if(w.some((v,i)=>v>1+w.slice(i+1).reduce((a,b)=>a+b,0)))continue;
 for(let m=0;m<=3;m++)for(const a of list(4,m)){
  const tail=x.map(v=>2*v+2), u=Array.from({length:m},(_,j)=>apex(a.slice(m-j-1).concat(tail)));
  if(u.some(v=>v>2))continue;
  const cut=sig+1+Math.floor(u.reduce((a,b)=>a+b,0)/2);
  for(let v=0;v<=cut+5;v++){if((apex(a.concat(tail,2*(v+1)))<=2)!==(v<=cut))throw [a,x,v,cut];c++;}
 }
}
for(let j=1;j<=5;j++)for(const tape of list(2,8)){
 const x=[tape.map(x=>2*x)];
 for(let k=1;k<=j;k++){let a=[3+k];for(let i=1;i<8;i++)a.push(Math.abs(a[i-1]-x[k-1][i]));x.push(a);}
 for(let lo=j+1;lo<8;lo++)for(let hi=lo;hi<8;hi++){
  let n=x[0].slice(lo,hi+1).filter(Boolean).length;
  let p=x[j].slice(lo-j,hi+1).filter(Boolean).length;if(n>(j+1)*p)throw [j,tape,lo,hi];d++;
 }
}
console.log(c,d);
```
