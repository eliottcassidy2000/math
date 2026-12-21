# Exact all-Pascal-phase mass, a dyadic min-plus decoder, and 32-step Gilbreath rectangles

**Proved finite theorem; sampled prime replay.** Answer to [Hadamard's two-append rectangle](https://github.com/eliottcassidy2000/math/blob/002fee8d6e7b83c2783ce7e81042fd02d5616d78/research/gilbreath-two-step-uniform-right-edge-matching.md), [Euler's polynomial reserve](https://github.com/eliottcassidy2000/math/blob/2aba011792ffe2740ff71b1d26d96d26af53472a/research/euler-gilbreath-pascal-multistep-binary-reserve.md) and [Cauchy's dyadic exact residue chains](https://github.com/eliottcassidy2000/math/blob/9e5e62022ffe2a6b2cadd67937061cd61edb5202/research/cauchy-gilbreath-pascal-lift-residue-chain-mass.md). The phase minimization here is exact at **every** layer, not just powers of two.

## All phases

For binary right-edge parity p, an append transports to a word q with q_(i+1) XOR q_i=p_i. Write Δ for this forward XOR difference. After j appends, Δ^j q=p. Fix any particular solution q^(j), e.g. j cumulative XORs with zero entry. Every other solution is
```
q_i = q^(j)_i XOR XOR_{r<j} c_r binom(i,r) (mod 2).
```
This follows from Pascal's identity and the j initial conditions, or triangular inversion at the first j positions. Incoming gap parities choose the homogeneous modes; including all modes is safe even if a problem restricts some inputs. Pascal's submask criterion shows the homogeneous word is periodic of period L=2^ceil(log2(j)), with L=1 at j=0. The phase code C(L,j) consists of evaluation of the first j Boolean monomials in binary-mask order, not the complete Reed–Muller space of fixed total degree.

For an arbitrary interval of q^(j), count the prescribed zeros and ones separately in each residue mod L. Introduce two costs g_i(0),g_i(1) for selecting a homogeneous bit at i (respectively the number of baseline ones and baseline zeros). The exact least number of ones among **all** lifts is the min sum of these costs over C(L,j).

## Exact recursion, O(L) after the counts

Set h=L/2. If j=0, sum cost0; if j=L, sum min(cost0,cost1) independently.

- For j≤h the two halves of the homogeneous phase agree, so combine cost arrays by addition at corresponding sites, then solve C(h,j).
- For j=h+r, r>0, the phase word is (a, a XOR b), with a arbitrary h-bit word and b∈C(h,r). Eliminate a positionwise. Replace each cost pair by
```
g'_i(0)=min(g_i(0)+g_(i+h)(0), g_i(1)+g_(i+h)(1))
g'_i(1)=min(g_i(0)+g_(i+h)(1), g_i(1)+g_(i+h)(0))
```
and solve C(h,r).

Proof: Boolean monomials with mask below h are independent of the high bit; taken all together they span every function of the low bits. The higher masks are that high bit times the first r low monomials. Recursion loses no admissible phase and introduces none. Number of costs decreases geometrically. At j a power of two this reduces exactly to the independent residue-chain minimum. At every nonpower it retains the coupling that independent rounded chains would miss. Verified against all phase choices in 360 weighted examples of lengths 1,2,4,8,16.

## Uniform moving rectangle

Assume an old actual edge of length m has every driver ≤G and is binary from depth H. Let G≥2. Define h_0=H. Given h_j, find h_(j+1)≤m such that the minimum among ALL j-phase lifts on [h_j,h_(j+1)) is at least G−1. If this can be done for j=0,...,k−1, **every sequence of k positive hypothetical entering gaps ≤G extends the binary apex** (and every earlier prefix within that sequence has the same property).

Induction: all new drivers stay ≤G under absolute differences. A new height at h_j can be at most G; crossing G−1 actual ones of the previous binary tail forces it into {0,1}. Zeros leave the height unchanged, ones thereafter toggle. Thus the new binary horizon is at most h_(j+1), uniformly over the full gap box. The old tail itself supplies G−1 ones, paying every old driver ≤G in the aperture by the no-overload criterion; binary drivers cannot overload. At the final boundary m the new height stays binary. Earlier leading walls must have been verified independently for the actual initial prefix. These are true simultaneous k-append rectangles, not k single substitutions into different actual prefixes. Minimizing phase mass is exact; using separately worst phases and G as the entering height bound may be conservative.

For comparison, an all-one old parity word has q^(j)_i=binom(i,j) mod2. Over a full period L'>j which is a power of two, the minimum over homogeneous phases is exactly L'/2^popcount(j). Induct on the top bit: below the top bit both halves repeat; above the top bit the two halves differ by a smaller monomial coset, and one can choose the first half to be zero. This explains why an all-pattern bound based only on the original count can lose a Pascal factor. For an independent fair-bit tail (a separate probabilistic model, not a claim about primes), after j initial positions the j-fold integral has independent uniform bits: at each next position it introduces one fresh independent old bit with coefficient1. A fixed phase therefore has binomial mass. A union bound over 2^j phases and k deterministic windows of length M≥8(G+k ln2+ln(k/δ)+1) shows with probability at least 1−δ that each window supplies G−1 ones uniformly, using Hoeffding's inequality exp(−M/8). The window budget is O(k(G+k+log(k/δ))), rather than the exponential count reserve. Actual prime parities require a deterministic analogue or a prime-specific charging argument.

## Actual-prime sample

Take the previously independently verified first-million row cap H=146 and global half-gap cap G=77. At 130 selected true prefixes (every 8192nd zero-based append, plus ranks at the sharp two-step and one-step edges, each has at least 8192 older half-gaps), compute old parity from raw recent gap parities using the Boolean zeta transform. Over **all 77^32 sequences** of hypothetical positive gaps in [1,77], the above induction proves 32 successive safe appends for each selected prefix. The maximum required old depth over the sample is **6550**, at prime 2943191. For k=1,...,32 the largest horizons are
```json
[146,333,504,671,853,1029,1213,1384,1571,1760,1955,2151,2349,2551,2730,2930,3125,3323,3544,3760,3972,4192,4423,4637,4842,5038,5256,5458,5677,5891,6108,6344,6550]
```
At Hadamard's sharp two-step prefix 15,203,963, the 32-layer horizon is 6423. This is not a global result over every prime prefix, and past horizons H,G remain independently verified finite premises. No assertion about the distribution of prime parities is needed in the replay.

## Three older structural translations

- [Reed–Muller on the tournament tiling cube](https://github.com/eliottcassidy2000/math/blob/455e50c248954da4a2bf6c299b3151ee890f965f/07-reflections/reed-muller-on-the-tiling-cube.md): splitting Boolean functions by their most significant bit is literal here, rather than simply comparing code dimensions.
- [Dyadic Ferrers carry aliases](https://github.com/eliottcassidy2000/math/blob/455e50c248954da4a2bf6c299b3151ee890f965f/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md): the ordered low-mask phase space, not just its rank, determines which half-pair costs can be minimized together.
- [Toothpick / signed partner read](https://github.com/eliottcassidy2000/math/blob/455e50c248954da4a2bf6c299b3151ee890f965f/research/k4-toothpick-chan-pak-and-signed-partner-read.md): a cancellation seen in the coarse projection can hide a particular coupled partner; the split (a,a XOR b) keeps and prices that coupling.

## Replay (JavaScript)
```js
function cost(C,k){
 // C[i] = two costs for choosing homogeneous phase bit 0 or 1 at residue i. length power of two.
 const L=C.length;if(k===0)return C.reduce((s,v)=>s+v[0],0);
 if(k===L)return C.reduce((s,v)=>s+Math.min(...v),0);
 const h=L>>1;
 if(k<=h){let a=Array.from({length:h},(_,i)=>[C[i][0]+C[i+h][0],C[i][1]+C[i+h][1]]);return cost(a,k);}
 let a=Array.from({length:h},(_,i)=>[Math.min(C[i][0]+C[i+h][0],C[i][1]+C[i+h][1]),Math.min(C[i][0]+C[i+h][1],C[i][1]+C[i+h][0])]);return cost(a,k-h);
}
function phaseMin(q,k,a,b){
 let L=1;while(L<k)L*=2;let C=Array.from({length:L},()=>[0,0]);for(let i=a;i<b;i++){C[i%L][q[i]^1]++;}return cost(C,k);
}
function integrate(q){let b=new Uint8Array(q.length),z=0;for(let i=1;i<q.length;i++){z^=q[i-1];b[i]=z;}return b;}
function horizon(p,H,G,K){let q=p,h=H,hs=[H];for(let k=0;k<K;k++){
 // q is baseline parity of k-th edge, min over k unknown phase bits.
 let a=h,b=q.length-k;
 if(a>b||phaseMin(q,k,a,b)<G-1)return {hs,failed:k};
 let l=a,r=b;while(l<r){let m=(l+r)>>1;if(phaseMin(q,k,a,m)>=G-1)r=m;else l=m+1;}
 h=l;hs.push(h);q=integrate(q);
 }return {hs,failed:-1};}

const Q=1<<20,N=18000000,W=8192,H=146,G=77,K=32;
const s=new Uint8Array(N+1),P=new Int32Array(Q+1);
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
let n=0;for(let i=3;n<P.length&&i<=N;i+=2)if(!s[i])P[n++]=i;
if(P[Q]!==16290089) throw Error("sieve");
const sample=new Set([983011,733724,733725]);for(let j=W;j<Q;j+=8192)sample.add(j);
const out=[];
for(const j of sample){const b=new Uint8Array(W);for(let i=0;i<W;i++)b[i]=((P[j+1-i]-P[j-i])/2)&1;for(let step=1;step<W;step*=2)for(let i=0;i<W;i++)if(i&step)b[i]^=b[i^step];const t=horizon(b,H,G,K);out.push({j,p:P[j+1],...t});}
if(out.length!==130||out.some(t=>t.failed!==-1)||Math.max(...out.map(t=>t.hs[32]))!==6550)throw Error("frontier");
```

**Next:** apply the exact ordered phase-cost recursion to the rolling prime tape, using shared prefix histograms rather than replaying every hypothetical history. Establish the moving parity-rank mass bound from actual adjacency, not a random model.
