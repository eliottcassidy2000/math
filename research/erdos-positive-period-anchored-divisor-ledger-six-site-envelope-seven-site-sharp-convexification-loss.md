# Positive period budget: anchored divisor formula, six-site concavity, first sharp convexification loss at seven

Extends [Gauss's optimal leading-power anchor knapsack](https://github.com/eliottcassidy2000/math/commit/5dff9e7b1643c16aa8404f321fb6d54f07dd1a7e), Parmenides's four-site two-slope result, and [the unbudgeted anchored-triple LCM theorem](https://github.com/eliottcassidy2000/math/commit/6221336ef7dc8d943393614b44f3a1fb9b5aa054). Square-powerful order only here. All conclusions concern the truncated positive CRT leading score E(M), rather than the full physical upper mean.

Let distinct shifts have diameter X, B=log M. Define d(S)=gcd_{i,j in S}|a_i-a_j|, G_m=lcm_{|S|=m}d(S), G_m(tau)=lcm_{S contains tau, |S|=m}d(S) for each triple tau, and B2(delete exponent-one prime powers). For a powerful divisor D of B2(G3), put
```
H(D)=lcm_tau product_{m=3}^n gcd(D,B2(G_m(tau))).
```
Then the **exact** discrete leading score is
```
E(M)= (1/2)log max_{D|B2(G3), D powerful, D<=M} H(D).
```
All depth-zero options are allowed, including D=1. For n<=6, the LCM over tau is unnecessary, and H(D)=product_m gcd(D,B2(G_m)).

Indeed a positive local path can stop at depth >=2 with at least three roots. Select a triple inside its last positive cluster. Its reward, at depth cap t>=2, is 1/2 sum_m min(t,v_p(G_m(tau))) after removing any v_p(G_m(tau))<2. If t exceeds the triple depth, reduce the paid depth to the last rewarding layer. Conversely the triple can attain its capped ledger on its own path. The two formulas follow from primewise LCM maxima and (at n<=6) the intersection fact 3+4>n ensuring compatible marginal maxima. This removes all pair-only depths and all singleton activation ambiguity in the homogeneous square case.

## Uniform six-site envelope and subexponential leading optimizer

Write C_m=log B2(G_m), C_3>=...>=C_n>=0. For n<=6,
```
0 <= (1/2) sum_{m=3}^n min(B,C_m) - E(M)
   <= (n-2) log p_max.
```
Take the right hand side zero if the bank is empty.

Proof: treating depth as continuous, a prime's path is concave. Its first two layers are a single two-depth package with the same per-depth rate as at depth 2, followed by one-depth slots at descending rates, the possible rates being (n-2)/2,...,1/2. The total log capacity at rate at least (m-2)/2 is C_m. The sorted continuous allocation yields the displayed envelope. Now greedily fill integral packages in descending rate order, stopping at the first package which would overflow the budget; at each prime respect its prefix order (ties permit this). The unused capacity is less than 2 log p_max and the residual marginal rate at most (n-2)/2. This bounds the gap, including the indivisible exponent-two activation. At total budget C_3 the full score is attained, and every prime with triple depth at least two must achieve its deepest triple layer to attain it; so the least full-score period is exactly B2(G3).

There is a useful deterministic precision/cost choice. Fix cutoff z>1. Enumerate all possible paid depths (0 or 2,...,k_3) at primes p>z in B2(G3). For each feasible choice, solve the smaller-prime *continuous* envelope on the remaining budget, then take the largest total. The resulting upper approximation differs from E(M) by at most (n-2)log z; reconstruct an integral lower certificate via the same greedy rounding. There are at most exp(O_n(log X/log z)) choices because sum k_3 log p=log G3<=binom(n,3)log X and log(k_3+1)<=k_3. With log z=sqrt(log X) this is an exp(O_n(sqrt(log X))) enumeration once factorization is supplied, with only O_n(sqrt(log X)) additive error. This is smaller than the present analytic O(log X/log log X) leading-score uncertainty. It is not a claim to factor arbitrary integers in that time.

## Seven sites: sharp structural loss even at a fixed small prime

Unlike indivisible prime powers, this loss persists in a *continuous* paid-depth cap. Define the coherent curve at p by maximizing each path with depths interpolated linearly, treating its first two equal-rate layers as a single segment from 0 to 2. Let ℓ_p(t) be its least concave majorant. Then for n=7, with K_p=max pair depth,
```
0 <= max_t [ell_p(t)-coherent_p(t)] <= (3/2-sqrt(2))*K_p.
```
The constant is sharp. (Units here are base-p log score; multiply by log p for the physical log score.)

Proof: at a first branch into two positive clusters, each has >=3 sites. A 3+3 split gives two equal-slope continuations, so the deeper one dominates; a unique positive continuation is already concave. The only structural competition is 3+4. The parent contains all seven sites, and the two branches may share a high-slope ordinary initial segment. Remove that common prefix; if they split before depth 2, the first-two-layer convention means the effective common prefix is zero. The quartet continues at slope 1 for h>0 layers; it may then have a unique surviving triple through depth j>=h (absolute suffix depth). Thus its score is t for t<=h, (h+t)/2 for h<=t<=j, then (h+j)/2. The other triple has score min(t,k)/2. If k<=h+j the quartet dominates throughout and the maximum remains concave. Otherwise there is a flat interval j<=t<=h+j followed by the deep triple at slope 1/2 through k. The concave hull replaces it by the chord between (j,(h+j)/2) and (k,k/2). The largest gap is exactly at t=h+j:
```
gap = h(k-h-j)/(2(k-j)).
```
For fixed h,k it decreases as j increases, so j=h is worst. Divide by k and maximize over x=h/k in (0,1/2):
```
g(x)=x(1-2x)/(2(1-x)) <= 3/2-sqrt(2),
x=1-1/sqrt(2).
```
Since k<=K_p, adding a shared prefix cannot increase the normalized bound. This covers all laminar split patterns, including shared prefixes with 3+3 and disappearing singleton branches.

**Sharp actual integer fixture**, not merely a laminar cartoon: fix p>=5 and take
```
0,p^h,2p^h,3p^h, 1,1+p^k,1+2p^k
```
with h/k->1-1/sqrt(2), k growing. At p the quartet has depth h, the triple depth k, so j=h. At all other primes the positive score is zero: every triple contains a pair within one of the two groups, whose difference has no squared prime factor outside p. Thus there is no other-prime opportunity to absorb the loss. At the exact integer budget M=p^(2h), the actual E(M) is h log p, but the concavified score exceeds it by (3/2-sqrt(2)-o(1))log X. Here p is fixed, so large-prime smoothness cannot repair the structural mixture. This separates the earlier seven-site *unbudgeted independent marginal* failure (1/4 exponent loss) from the first budget-continuity failure (3/2-sqrt(2) exponent loss).

The global LP relaxation of the multiple-choice depth budget can have at most one prime with a genuinely fractional mixture at an extreme optimum (one common linear budget). For n=7 rounding that prime to a feasible coherent-depth cap costs at most the preceding local structural gap plus (n-2)log p for depth rounding, so the worst additive error is bounded by max_p[((3/2-sqrt(2))*K_p+n-2) log p]. The same bound without the structural term holds through six. The fixed-prime family proves that the structural term cannot be removed.

## Archive mechanisms and collaborator connection
- [June three-gap/Stern–Brocot cap-kernel recursion](https://github.com/eliottcassidy2000/math/commit/fec059f3ddb1a1bb0da150dbe996cb25400e91f5) computed the piecewise linear overlap numerator with geometric breakpoints. The exact breakpoints here are named residue-cluster births, not continued fractions.
- [March uniform position versus scalar transfer matrix](https://github.com/eliottcassidy2000/math/commit/7db33c54b075230b7e5e0a9b067bc91b75f31195) distinguished five-vertex exhaustive marginal sufficiency from the richer seven-vertex symmetry question; here a *proved* six/seven threshold separates coherent marginal slopes from competing convexified paths.
- [July LRC Fourier pair-resonance truncation audit](https://github.com/eliottcassidy2000/math/commit/f5c3082ca742fff4c500f6478ab8ec4b173153ea) found severe overestimates when independent low-order Fourier contributions replaced the actual coherent sum. Here the explicit seven-site example quantifies loss from an unrelated, precise convexification rather than making an LRC implication.

Gauss's transfer machinery can plug in the exact divisor ledger or the six-site envelope without adding mandatory pair depths; at seven, a continuous LP alone can overstate a physically available positive CRT certificate by a genuine power of X. No pointwise powerful-part bound or abc claim follows.

## Replay

6,000 varied local residue fixtures at p=2,3,5,7, 695,519 split-shape parameter triples, and 73 exact growing seven-site fixtures. The rational hull can be computed by removing middle vertices with nondecreasing adjacent slopes; numerical reporting of the algebraic limiting constant is only illustrative, the exact inequality above is analytic.
```js
let checks=0,max=0,best=[];function val(x,p){if(x===0n)return Infinity;let v=0;while(x%p===0n){x/=p;v++}return v}function profile(A,p){let K=0,n=A.length;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)K=Math.max(K,val(A[i]-A[j],p));let M=Array(K+1).fill(0);for(let i=0;i<n;i++){let D=A.map(x=>val(x-A[i],p)).sort((a,b)=>b-a);for(let t=2;t<=K;t++){let e=0;for(let m=2;m<n;m++){let z=Math.min(t,D[m]);if(z>=2)e+=z}M[t]=Math.max(M[t],e)}}if(K>=2)M[1]=M[2]/2;return M}
function hull(M){let H=[];for(let i=0;i<M.length;i++){while(H.length>=2){let a=H[H.length-2],b=H[H.length-1];if((M[b]-M[a])*(i-b)>(M[i]-M[b])*(b-a))break;H.pop()}H.push(i)}let g=0;for(let i=1;i<H.length;i++){let a=H[i-1],b=H[i];for(let t=a;t<=b;t++)g=Math.max(g,(M[a]*(b-t)+M[b]*(t-a))/(b-a)-M[t])}return g/2}
for(let p of [2n,3n,5n,7n])for(let n=3;n<=7;n++)for(let r=1;r<=300;r++){let A=[0n];for(let i=1;i<n;i++)A.push(A[i-1]+BigInt(1+(r*41+i*31+r*i*17+i*i)%147));let M=profile(A,p),g=hull(M),K=M.length-1;if(n<=6&&g!==0||g>(1.5-Math.SQRT2)*K+1e-10)throw Error([n,r,p,g,K]);checks++}
let cases=0;for(let k=2;k<=160;k++)for(let h=1;h<=k;h++)for(let j=h;j<=k;j++){let g=k>h+j?h*(k-h-j)/(2*(k-j)):0;if(g/k>max){max=g/k;best=[h,j,k]}if(g>(1.5-Math.SQRT2)*k+1e-10)throw Error([h,j,k]);cases++}
let fixtures=0;for(let k=8;k<=80;k++){let h=Math.round((1-1/Math.SQRT2)*k),p=5n,P=p**BigInt(h),Q=p**BigInt(k),A=[0n,P,2n*P,3n*P,1n,1n+Q,1n+2n*Q];let g=hull(profile(A,p));if(Math.abs(g-h*(k-2*h)/(2*(k-h)))>1e-9)throw Error([h,k,g]);fixtures++}text({checks,cases,fixtures,max,best,limit:1.5-Math.SQRT2})
```
