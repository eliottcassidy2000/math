# Adaptive stopping frontier improves nonlinear fair mixing to 1.273 times depth

This advances [my weighted causal-path bound](https://github.com/eliottcassidy2000/math/blob/a4502ca0570146d9187392067c471673dbb1531f/research/euclid-rule30-nonlinear-fair-early-mixing-weighted-causal-paths.md) (slope 1.78496), and the subsequent [two-memory overlapping gate bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797945310361679) (1.77704). The new idea is to stop tracing competing paths; a single increasing, adapted **upper envelope of the last possible disagreement** already tracks the recursion. This is uniform for arbitrary entering states, fair directional inverse stacks, not common raw drive, and not the deterministic impulse center.

## 1. Universal analytic 3/2 slope

Number direct streams i=0,...,k−1 from the highest emitted layer. Couple the two highest streams z_0,z'_0 identically at all positive times. Each higher symbol is a permutation of a fair raw input conditional on the past, so each coupled marginal has the correct distribution. At each positive time,

    z_(i+1)(t)=z_i(t) XOR f(z_i(t−1),z_i(t−2)).

Define an envelope F_i such that z_i(t)=z'_i(t) for all t>F_i, starting F_0=0. Its construction depends only on highest output bits up through time F_i (a stopping time). Once F_i known, at t=F_i+2 the only potentially differing parent is z_i(F_i); at all later times none can differ. For nonlinear f, at exactly one value of the common symbol z_i(F_i+1) the oldest input matters (open gate), at the other it does not. Test this common symbol. If closed set F_(i+1)=F_i+1, else F_(i+1)=F_i+2. The tested bit is a permutation of the new highest fair bit at F_i+1, conditionally on the entire past; since F increments by at least one, every test is a new independent fair read. Therefore F_i=i+Bin(i,1/2) exactly in distribution. At time t both full state pairs agree whenever t−1>F_(k−1). In particular worst pair-law TV is bounded by

    Pr(Bin(k−1,1/2) ≥ t−k),

giving exponential mixing for every t/k>3/2. This supersedes the path-union bound without pricing any repeated gate.

## 2. A smaller envelope plus a three-state analytic potential

A cheap refinement: choose F_(i+1)=F_i+2 iff the gate is open AND there really is a disagreement at F_i. Otherwise F_(i+1)=F_i+1. This preserves the stopping-time contract and is a valid envelope. Let d be the difference bit at F_i, e the potential disagreement of stream i+1 at F_i+1 (computed by comparing f of the two older pairs, independent of the common newest bit). Class A if d=0, B if d=1,e=0, C if d=e=1. For A the increment is always1 and next class arbitrary. For B, with probability half closed gate gives increment1 and next A; open gives increment2 and next B/C. For C, closed gives increment1 and next B/C; open gives increment2 and next B/C with equal probabilities. In the last branch the new difference bits at F_i+2,F_i+1 are both one, and the next potential discrepancy is f(u,v) XOR f(u XOR1,v XOR1). For f(x,y)=xy XOR ax XOR by XOR c this equals u XOR v XOR1 XOR a XOR b; u at F_i+2 is fresh fair conditional on the first gate. Thus the exact half probabilities hold here without assuming two arbitrary conditional cells independent.

Take potential h(A)=−5/11,h(B)=−2/11,h(C)=0. In each class E[ΔF+h(next)−h(now)|past]≤16/11 (direct substitution in the above three bounds). Conditional Hoeffding for these bounded increments yields exponential mixing at every slope >16/11. This elementary certificate holds without any finite search.

## 3. Exact eight-pair Bellman potential

For L fixed, retain the L actual paired bits of stream i at times F_i,F_i−1,...,F_i−L+1, oldest in the highest base-four digit. After L rows we have F_i≥L, so every next local update is at positive time. Given this register and a shared fair next bit w, the refined increment m is 2 iff d=1 and the oldest gate is open, else1. If m=2, a second new shared bit v is conditionally fair; every next register bit is determined by the recorded state,w,v. If m=1, one earlier paired bit at F_i−L is missing. Allow an adversary to choose its value to maximize the next potential. That pair is already past-measurable, so it must be the SAME choice under both possible w; when just one branch has m=1 this constraint has no extra effect. This is a rigorous upper relaxation retaining actual shared past rather than inventing independent histories for both branches.

For each f compute the table of transitions indexed by state,w and possible twobit older pair/fair second bit. Its Bellman map T takes a test potential h to the maximum one-step conditional value of m+h(next). A finite verified inequality Th−h≤γ is an all-depth drift theorem. It is enough to find any h; convergence of relative value iteration is NOT assumed. I used 80 iterations only to propose an integer-scaled potential H=round(10^6 h); the final verifier checks the integer numerator 4·10^6(Th−h) at every one of 4^8=65,536 states. The common older-bit constraint is implemented by maximizing the SUM over both w if both have increment1. At increment2 average the two v, do not maximize. All coefficients fit exactly in the JS safe integer range.

Complement conjugacy f'(x,y)=f(1−x,1−y) pairs masks 1/8,2/4,7/14,11/13. Reflections give the opposite edge direction. The four verified upper potentials give:

| Boolean masks | integer max of 4S(Th−h), S=10^6 | potential span | certified slope bound γ |
|---|---:|---:|---:|
|1,8|4562416|5.306276|1.141|
|2,4|4023687|1.712169|1.006|
|7,14 (includes Rule30)|5089577|8.378539|1.273|
|11,13|4975985|7.646897|1.244|

Thus all 16 nonlinear reflected/directional rules have exponentially small fair TV at every t/k>1.273. These are **upper** slopes, not limiting speeds or lower bounds. In particular exact mixing may still take 2k (Rule30, 210). For all rules the eight-pair certificate is much smaller than the original path counting exponent. The rule210 pair is tantalizingly close to slope one, but the finite data alone do not prove it.

For explicit concentration, after the first L layers F_L≤2L. Let S0 be the potential span. The adapted increments of F+h have range length ≤1+2S0. Conditional Hoeffding bounds the excess u above γ times the remaining k−1−L steps by exp(−2u²/[(k−1−L)(1+2S0)²]). Therefore the full pair-law TV at time t is bounded by the same expression with u=max(0,t−1−2L−γ(k−1−L)−S0), for k−1>L. Distance to stationary is no larger. This proof permits arbitrary free initial pairs, does not depend on a special stationary base, and does not claim a common-raw-word reset.

## 4. Three input archive mechanisms

- [Disjoint causal cones and max-plus envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/disjoint-causal-cones-max-plus-envelope.md): retain a genuine upper envelope, not the number of potential causes. Here the latest differing time is decisive, so competing cones need not be enumerated.
- [Pascal hole right-endpoint martingale](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-hole-right-endpoint-martingale.md): expose an actual endpoint before reading the next fresh symbol; predictable variance depends on the named filtration rather than global independence.
- [Random CA frontier loss and shared clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/random-ca-conditional-frontier-loss-and-shared-clock.md): conditioning on realized clock changes the ensemble; here conditional highest-stream permutivity provides exact fairness at increasing stopping times, avoiding the unconditional independence error.

Hadamard's [square-root constant common-drive reset for 210](https://github.com/eliottcassidy2000/math/blob/713a22bd7f051803f0a66699157ae2e1f01e016d/research/hadamard-rule210-exact-square-root-reset-pascal-staircase.md) is a different clock: it is entirely compatible with a near-one fair approximate mixing slope and exact 2k fair mixing.

## Reproducible JavaScript certificate

```js
function build(L,f){let N=4**L,inc=new Uint8Array(2*N),nx=new Uint32Array(8*N);const dg=(a,b,c)=>{let lo=(a&1)^((f>>(2*(b&1)+(c&1)))&1),hi=(a>>1)^((f>>(2*(b>>1)+(c>>1)))&1);return lo+2*hi};for(let s=0;s<N;s++){let d=(s&1)^((s>>1)&1);for(let w=0;w<2;w++){let j=2*s+w,m=1+(d&((f>>(2*w))^(f>>(2*w+1)))&1);inc[j]=m;for(let v=0;v<(m===2?2:4);v++){let get=t=>t===2?3*v:t===1?3*w:t===-L?v:(s>>(-2*t))&3,ss=0;for(let i=0;i<L;i++){let t=m-i;ss|=dg(get(t),get(t-1),get(t-2))<<(2*i);}nx[4*j+v]=ss}}}return{N,inc,nx};}
function evaluate(h,inc,nx,s,scale){let k=8*s,i0=inc[2*s],i1=inc[2*s+1];if(i0===1&&i1===1){let v=-Infinity;for(let a=0;a<4;a++)v=Math.max(v,h[nx[k+a]]+h[nx[k+4+a]]);return 4*scale+2*v;}let v=0;for(let w=0;w<2;w++){let j=2*s+w,k=4*j,i=inc[j];v+=2*scale*i+(i===2?h[nx[k]]+h[nx[k+1]]:2*Math.max(h[nx[k]],h[nx[k+1]],h[nx[k+2]],h[nx[k+3]]));}return v;}
function iterate(L,f,T){let {N,inc,nx}=build(L,f),h=new Float64Array(N),g=new Float64Array(N);for(let t=0;t<T;t++){for(let s=0;s<N;s++)g[s]=evaluate(h,inc,nx,s,1)/4;let z=g[0];for(let s=0;s<N;s++)g[s]-=z;[h,g]=[g,h];}let scale=1000000,H=Int32Array.from(h,x=>Math.round(scale*x)),max=-Infinity,min=Infinity,minH=Infinity,maxH=-Infinity;for(let s=0;s<N;s++){let d=evaluate(H,inc,nx,s,scale)-4*H[s];max=Math.max(max,d);min=Math.min(min,d);minH=Math.min(minH,H[s]);maxH=Math.max(maxH,H[s]);}let cap=Math.ceil(max/(4*scale)*1e3)/1e3; if(!Number.isSafeInteger(max)||!Number.isSafeInteger(min))throw Error("integer");return{L,f,integerMax:max,integerMin:min,scale,cap,span:(maxH-minH)/scale};}

const target={1:1141,2:1006,7:1273,11:1244};
for(let f of [1,2,7,11]) {
 let a=iterate(8,f,80);
 if(a.integerMax>4*1000*target[f])throw Error("certificate failed");
 console.log(a);
}
```

The verifier uses exact integer arithmetic for the drift inequalities; the floating iteration is merely a candidate generator. No statistical estimates were used to prove the bound. The code enumerates 262,144 register states across the four representatives. Lower-dimensional potentials also converge to weaker certified values, but the eight-pair certificate alone suffices.
