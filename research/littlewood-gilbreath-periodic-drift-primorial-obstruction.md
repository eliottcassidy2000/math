# A primorial obstruction to periodic nonzero drift in the unit-difference Gilbreath branch

This extends the [fixed-wheel spectral calculation](https://github.com/eliottcassidy2000/math/blob/715a3c18e8f7a7132d09f9f4f73abed1ec63495c/research/littlewood-gilbreath-wheel1155-recurrent-core-and-transient-obstruction.md). The earlier balanced words have drift zero and are not excluded. Here the comparison signs repeat indefinitely and the half-gaps may drift. A prime passes if some starting phase avoids zero at every position. The phase is allowed to depend on the prime. This is modular admissibility, not a theorem about actual prime runs.

**Theorem (finite-exact certificate with a proof for arbitrary period).** If a mixed sign period passes the odd wheels through 37, its signed drift is divisible by **3,710,369,067,405**, the product of the odd primes through 37. In particular a mixed nonzero-drift period has length at least **3,710,369,067,407**. A mixed sign period has both signs, so its length exceeds absolute drift by at least 2. The certificate does not observe or enumerate periods up to this size.

## One discriminant coordinate replaces starting-gap search

Write the signs as s_j in {−1,+1}, period q, half-gap g, drift S=sum s_j. Put H_j=sum_{i<j}s_i, C_j=sum_{i<j}H_i, C=C_q. At period index i, phase j, position is

```text
x + 2jg + 2C_j + (2qg - qS + 2C + 2jS)i + qS i².
```

If p divides q but not S, some phase has nonzero linear coefficient, so it reaches zero. If p does not divide qS, let w_j be the discriminant divided by S². Each w_j must be a nonzero nonsquare. These coordinates are cyclic because shifting phase by one period translates the variable i, which preserves discriminants. For r=q/S modulo p their recurrence is

```text
w_(j+2) = 2w_(j+1) - w_j + 8(1 - r s_j).
```

Indeed the contribution linear in g cancels in the second phase difference, leaving 8S(S−qs_j) before division. Conversely for a fixed word and p not dividing qS, the unnormalized discriminants differ from a common adjustable scalar by the fixed shifts 4S[j(−qS+2C+jS)−2qC_j]. Thus the one-variable nonresidue test is exact. If m distinct shifts remain, the [Weil multiplicative character bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives at least
`(p - ((m-2)2^(m-1)+1)√p - m·2^(m-1))/2^m`
valid scalars: expand the product of 1−χ at the m shifts, and subtract the contributions at their roots. Hence all sufficiently large primes pass each fixed nonzero-drift word; the obstruction concerns its small synchronized primes. This bound can be very large as the period grows.

## The first three primes

If 3 does not divide S, the p=3 nonsquare alphabet is a singleton, forcing constant sign. At p=5, by reversing every sign we can restrict to r=1 or 2 (r→−r and s→−s preserve the recurrence). Directly on the four ordered nonsquare pairs, r=1 permits only constant signs on closed walks; r=2 forces repetitions of a mixed three-letter cycle with imbalance ±1. This latter pattern fails at 3 when written at its primitive period, so a mixed survivor has 15|S.

At p=7 the alphabet is {3,5,6}. With the same sign symmetry restrict to r=1,2,3. For r=1 the only recurrent edges use constant signs, for r=2 there is no closed walk, and r=3 gives exactly the two loops at the pair (5,3), with sign blocks A=`-++`, B=`+--+++`. Any closed path with mixed signs is a cyclic concatenation of A and B. Check these blocks simultaneously at 3 in point/next-half-gap coordinates: the only surviving transitions are
`(1,0) --A--> (2,1)`,
`(1,2) --A--> (2,0)`,
`(2,0) --B--> (1,2)`.
There is only the alternating A,B cycle. Any mod-3 phase that works for an infinite such tape must eventually follow that cycle (and the periodic sign word is then that repetition up to rotation). But the nine-letter AB period has drift 3 and fails at 5: it is neither constant nor a repetition of a mixed triple. Thus 7|S as well.

## Finite product certificate for the remaining primes

Because 105|S, a valid starting phase at each of 3,5,7 is periodic with period q in the ordered-pair graph: the gaps return, and any nonzero linear step in the position would hit zero on repeated laps. CRT combines their phases to give a closed walk on the 105 wheel, with each transition signed as above. For each new prime p and each r=1,...,(p−1)/2, take its synchronized product with the discriminant graph. A periodic tape with p not dividing S must live in a strongly connected component with both signs and with a closed walk whose signed weight is nonzero mod p. The latter condition fails exactly when the edge signs are a difference of vertex potentials. To test this, pick a root and assign potentials along one reverse spanning tree, then check all internal edges. This potential test does not require a loop length bound. Reversing the signs sends the wheel states to their negatives and r to −r, so the stated residue range suffices.

For p=11, 13, 17, 19, 23, 29, 31, 37, the replay returns no component with both signs and nonzero drift mod p, in any permitted ratio. All these primes must therefore divide S. The signs may be mixed and the drift zero; and arbitrary finite, aperiodic, or eventually changing signs are not restricted by this period certificate.

## Replay

```js
function make(W){function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}const U=Array.from({length:W},(_,i)=>i).filter(i=>gcd(i,W)===1), n=U.length,N=n*n;
const I=new Int32Array(W).fill(-1);U.forEach((x,i)=>I[x]=i);let E=new Int32Array(N*2).fill(-1),F=new Int32Array(N*2).fill(-1);const m=x=>(x%W+W)%W;
for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let e=0;e<2;e++){const z=(e?2:-2),i=a*n+b,c=I[m(2*U[b]-U[a]+z)],s=I[m(2*U[a]-U[b]+z)];if(c>=0)E[2*i+e]=b*n+c;if(s>=0)F[2*i+e]=s*n+a;}
const seen=new Uint8Array(N),order=[];for(let i=0;i<N;i++)if(!seen[i]){let s=[i];while(s.length){const x=s.pop();if(x<0){order.push(-1-x);continue;}if(seen[x])continue;seen[x]=1;s.push(-1-x);for(let e=0;e<2;e++){let y=E[2*x+e];if(y>=0&&!seen[y])s.push(y);}}}
const cid=new Int32Array(N).fill(-1),cc=[];
for(let j=N-1;j>=0;j--){const u=order[j];if(cid[u]>=0)continue;const c=[],k=cc.length,s=[u];cid[u]=k;while(s.length){const x=s.pop();c.push(x);for(let e=0;e<2;e++){let y=F[2*x+e];if(y>=0&&cid[y]<0){cid[y]=k;s.push(y);}}}cc.push(c);}
let hist={};for(const c of cc)hist[c.length]=(hist[c.length]??0)+1;
const major=cc.filter(c=>c.length>1).sort((a,b)=>b.length-a.length);
return {E,major};}
function mixedNonzero(p,r,w){
 const mod=x=>(x%p+p)%p, sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 const U=Array.from({length:p},(_,i)=>i).filter(i=>!sq.has(i)),h=U.length,Q=h*h,J=new Map(U.map((x,i)=>[x,i]));
 const ds=Array.from({length:Q},(_,i)=>[0,1].map(t=>{const a=U[i/h|0],b=U[i%h],y=J.get(mod(2*b-a+8*(1-r*(t?1:-1))));return y===undefined?-1:i%h*h+y;}));
 for(const c of w.major){const J=new Map(c.map((x,i)=>[x,i])),N=c.length*Q,E=new Int32Array(2*N).fill(-1),F=new Int32Array(2*N).fill(-1);
 for(let i=0;i<c.length;i++)for(let j=0;j<Q;j++)for(let t=0;t<2;t++){let a=J.get(w.E[2*c[i]+t]),b=ds[j][t];if(a===undefined||b<0)continue;let x=i*Q+j,y=a*Q+b;E[2*x+t]=y;F[2*y+t]=x;}
 const seen=new Uint8Array(N),ord=[];for(let u=0;u<N;u++)if(!seen[u]){const q=[u];while(q.length){let x=q.pop();if(x<0){ord.push(-1-x);continue;}if(seen[x])continue;seen[x]=1;q.push(-1-x);for(let t=0;t<2;t++){let y=E[2*x+t];if(y>=0&&!seen[y])q.push(y);}}}
 const C=new Int32Array(N).fill(-1),D=new Int32Array(N);let k=0;
 for(let j=N-1;j>=0;j--){let u=ord[j];if(C[u]>=0)continue;const q=[u];C[u]=k;for(let i=0;i<q.length;i++){let x=q[i];for(let t=0;t<2;t++){let y=F[2*x+t];if(y<0||C[y]>=0)continue;C[y]=k;D[y]=mod(D[x]-(t?1:-1));q.push(y);}}let mask=0,bad=false;for(let x of q)for(let t=0;t<2;t++){let y=E[2*x+t];if(y<0||C[y]!==k)continue;mask|=1<<t;if(mod(D[x]+(t?1:-1)-D[y]))bad=true;}if(mask===3&&bad)return [c.length,q.length];k++;}
 }return null;
}
const w=make(105);
for(const p of [11,13,17,19,23,29,31,37]) {
 for(let r=1;r<=(p-1)/2;r++) if(mixedNonzero(p,r,w)) throw Error("surviving mixed drift: "+[p,r]);
 console.log("drift must vanish modulo",p);
}
```

The discriminant/linear criterion was independently compared with direct iteration of p complete periods on all binary sign words of lengths 1 through 7 at p=3,5,7,11 (1,016 cases). The 105-wheel product test no longer excludes p=41: the mixed nonzero-weight test has witnesses in ratios 13 and 18 (and their negatives). This is a limit of this choice of product factors, not an admissible word on the full wheel through 41.
