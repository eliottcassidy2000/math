# Mixed powerful period budgets: first structural loss at four, and global sharpness for every homogeneous order

Extends [Gauss's seven-site loss](https://github.com/eliottcassidy2000/math/commit/f1b02185c381ea5db5f2f4a785ec8f669e76ecac), [Riemann's general homogeneous multislope envelope](https://github.com/eliottcassidy2000/math/commit/7db2fb45a16b55261c54cf67ec013188b59313f3), and [the budgeted square divisor ledger](https://github.com/eliottcassidy2000/math/commit/1b2313d4d6e76374dfdcd2dbce1e0266155f0420). This concerns local path rewards and positive truncated CRT certificates only.

For mixed orders r_i>=2 let alpha_i=1-1/r_i, R=max r_i. At p a residue cluster S has slope sum_{i in S} alpha_i-1. Ignore activation temporarily by replacing v 1[v>=r_i] by v. Then a path's linearized score is the integrated slope of its nested clusters up to its stopping depth; it is concave until it stops, since every departure lowers slope. The best stopped-path curve f_p(t) is the maximum over paths with depth at most t. The true capped score differs at every t by at most C=sum_i alpha_i(r_i-1) (plus a bounded rounding error for noninteger t). The least concave majorant is sup-norm nonexpansive, so replacing either curve changes the convexification gap by at most 2C+O(n). This isolates the leading large-depth issue from the bounded activation levels at a fixed prime.

## 1. Two-branch universal sharp coefficient

Suppose the faster branch has initial rate A, duration h, then rate B through depth j>=h; competing branch has constant slower positive rate B<A until k. Define delta=A-B. The common-prefix score may be subtracted, and all rates here count depth after the split. The first branch saturates at B j+delta h. If B k<=B j+delta h there is no gap. Otherwise the maximum of the paths has a flat stretch j<=t<=j+delta h/B followed by the slower increasing branch. Its concave hull replaces that region by the chord from (j,Bj+delta h) to (k,Bk). Its exact largest gap at the end of the flat stretch is
```
g = delta*h*(1-delta*h/(B*(k-j))).
```
For fixed h,k the gap is largest at j=h. Dividing by k, the maximum over h/k in (0,B/A) is
```
c(A,B) = (delta/B)*(sqrt(A)-sqrt(delta))²,
h/k = 1-sqrt(delta/A).
```
Indeed with x=h/k, the normalized gap is delta*x*(1-(delta/B)*x/(1-x)); putting y=1-x and completing the two reciprocal terms gives the stated value. This is a structural loss even with a perfectly divisible, continuous log-period budget.

## 2. Mixed four-site classification

At most three sites cannot have two disjoint positive-weight clusters: singleton rates are negative. The linearized best curve is therefore concave. Its true activated version can have only bounded convexification loss at a fixed prime (O_R(1) depth units), not a loss proportional to maximum pair depth K.

At four sites the only possible competing split is 2+2. For a partition into two pairs let A>=B be their rates. If B<=0 or A=B, they cannot cause a positive convexification loss. Otherwise the two branches are exactly the preceding geometry with j=h. A shared trunk has larger slope than either pair; it does not change the maximum gap after subtracting it. Thus for every fixed order profile the sharp large-depth structural coefficient is the maximum of c(A,B) over its partitions into distinct positive pair rates (zero if no such partition exists). The actual activated score has maximal loss at most this coefficient times K + O_R(1).

For example (r_1,r_2,r_3,r_4)=(3,3,2,3) gives A=1/3,B=1/6, delta=1/6, coefficient (3-2sqrt(2))/6. This proves the *first mixed-order structural threshold is four sites*, strictly earlier than the homogeneous 5- or 7-site thresholds. The source of the loss is the unequal positive rate of two pairs, not an uncharged high-order activation.

## 3. Homogeneous first splitting threshold

For homogeneous r>=3, alpha=1-1/r, positive clusters require size >=2. In n<=4 sites two disjoint positive branches must both be pairs, with the same rate B=2alpha-1, so the deeper one dominates. At n=5 competition is first possible, a 3+2 split. The rate of the larger branch is A=3alpha-1, which may become B as it shrinks to a pair. Remove the common prefix. The exact same two-branch geometry applies. Even the initial activation at depth r can be viewed as a virtual segment of length r at the actual depth-r rate (the true score is zero before the block is bought). Hence the leading *structural* convexification coefficient is
```
c_r = alpha/(2alpha-1) * (sqrt(3alpha-1)-sqrt(alpha))²
    = (r-1)/(r(r-2)) * (sqrt(2r-3)-sqrt(r-1))².
```
At r=3 it is 0.067347..., at r=4 it is 0.095262..., and it tends to 3-2sqrt(2). For squares the earlier 4+3 split has A=1,B=1/2 and the same formula gives 3/2-sqrt(2), with first possible size seven. Activation rounding on the actual integer budgets costs at most a bounded number of depth units per fractional prime (only one fractional prime is needed at an LP extreme point), as in Riemann and Gauss.

## 4. Realize the global gaps at a fixed prime, with no competing-prime rescue

Fix p>=5. For homogeneous r>=3 construct
```
0,p^h,2p^h, v,v+p^k
```
where h/k tends to 1-sqrt(alpha/(3alpha-1)), and choose v in [p^k,2p^k], v=1 mod p, such that the six cross differences v+j p^k-i p^h, i=0,1,2,j=0,1, have no rth prime-power factor outside p. This can always be done for k sufficiently large, uniformly over h<k. At any q!=p at most six residue classes modulo q^r are forbidden, and q^r>=8; the finite CRT density, including v=1 mod p, is bounded below by a positive constant depending only on p,r. The tail q>z discards at most O(T/z^(r-1)+T^(1/r)) choices in an interval of length T=p^k, since all tested nonzero differences are O(T). Choose z fixed sufficiently large and then T large. Hence v exists. Within either group all differences have no rth prime power outside p, so no other prime has positive local moment reward (or positive leading truncated score). At p the groups split already modulo p, the 3- and 2-clusters persist precisely through h and k. Choose the nearest integer paid depth to A h/B. Since log X=k log p+O(1), the global fractional relaxation overstates the actual leading score by (c_r-o(1))log X. This is a uniform actual integer construction, not merely a local laminar profile.

For mixed orders (3,3,2,3), use two groups 0,p^h and v,v+p^k, with h/k->1-1/sqrt(2) and v chosen to make all four cross differences squarefree outside p. At q>=3 there are at most four forbidden residues mod q². At q=2 the offsets p^h,p^k are both odd, so the four residues 0,p^h,-p^k,p^h-p^k contain at most three different classes mod 4. The finite sieve thus has uniformly positive density; the same tail bound with r=2 completes it. All non-p differences are square-power-free, and no other prime gives a positive local score. The fixed prime p achieves the exact mixed coefficient up to O_R(1) local activation units. This proves global sharpness of the four-site example even with a fixed small active prime.

More generally this argument realizes any fixed order profile having a partition into unequal positive pair rates, using the same four cross-difference squarefree sieve and choosing h/k accordingly. It therefore proves the full mixed four-site leading coefficient classification, not just one example.

## Archive routes
- [March unmerged metagraph sub-flow asymmetry](https://github.com/eliottcassidy2000/math/commit/533e2045f8056d2e4a0bffc69f0fe0e6879a0773): a symmetric merged weight contains genuinely unequal marked subflows. Here two pairs of equal cardinality have unequal named rates, so mere cardinality cannot predict the first convexification failure.
- [March staircase one-vertex/two-vertex decomposition](https://github.com/eliottcassidy2000/math/commit/1b6e92953c363990d65358caa2bfe45922ec6a4b) records the distinct n-2 and 2n-5 new-tile counts. This is the archive's exact version of charging an actual branch's size rather than using a common average, not an identification of the two models.
- [Unequal Frobenius-jet packet threshold](https://github.com/eliottcassidy2000/math/commit/41222d9e91aace3d904512e83154cd8438dfb24a): its mixed-characteristic proof separates a sharp activation threshold from uneven block sizes. Here bounded activation is separated from an unbounded rate incompatibility.

## Replay
4,375 mixed pair-profile tests for r_i in 2,...,6, plus 190 homogeneous first-threshold fixtures and 12 small physical sieve receipts. Numeric radical reporting is illustrative; formulas and sharpness are analytic.
```js
function v(x,p){if(!x)return Infinity;let c=0;while(x%p===0n){x/=p;c++}return c}
function profile(A,R,p,real){let K=0,n=A.length;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)K=Math.max(K,v(A[i]-A[j],p));let M=Array(K+1).fill(0);for(let t=1;t<=K;t++){M[t]=M[t-1];for(let i=0;i<n;i++){let e=-t;for(let j=0;j<n;j++){let d=Math.min(t,v(A[i]-A[j],p));if(!real||d>=R[j])e+=(1-1/R[j])*d}M[t]=Math.max(M[t],e)}}return M}
function gap(M){let H=[];for(let i=0;i<M.length;i++){while(H.length>=2){let a=H[H.length-2],b=H[H.length-1];if((M[b]-M[a])*(i-b)>(M[i]-M[b])*(b-a)+1e-9)break;H.pop()}H.push(i)}let g=0;for(let i=1;i<H.length;i++){let a=H[i-1],b=H[i];for(let t=a;t<=b;t++)g=Math.max(g,(M[a]*(b-t)+M[b]*(t-a))/(b-a)-M[t])}return g}
function c(A,B){if(B<=0||A<=B)return 0;let d=A-B;return d/B*(Math.sqrt(A)-Math.sqrt(d))**2}
let tests=0,structured=0,maxR=[];for(let r=3;r<=12;r++){let alpha=1-1/r,A=3*alpha-1,B=2*alpha-1,d=A-B;let k=1000,h=Math.round((1-Math.sqrt(d/A))*k);let g=d*h*(1-d*h/(B*(k-h)));maxR.push([r,h,g/k,c(A,B)]);for(let K=10;K<=100;K+=5){let h=Math.max(r,Math.round((1-Math.sqrt(d/A))*K)),p=5n,P=p**BigInt(h),Q=p**BigInt(K),roots=[0n,P,2n*P,1n,1n+Q],R=Array(5).fill(r),g0=gap(profile(roots,R,p,false));if(g0>c(A,B)*K+1e-9)throw Error([r,K,g0]);structured++}}
for(let r0=2;r0<=6;r0++)for(let r1=2;r1<=6;r1++)for(let r2=2;r2<=6;r2++)for(let r3=2;r3<=6;r3++){let R=[r0,r1,r2,r3],alpha=R.map(r=>1-1/r),A=alpha[0]+alpha[1]-1,B=alpha[2]+alpha[3]-1;if(A<B){let z=A;A=B;B=z;R=[r2,r3,r0,r1]}for(let K=10;K<=40;K+=5){let h=3+K%7,p=5n,roots=[0n,p**BigInt(h),1n,1n+p**BigInt(K)],M=profile(roots,R,p,false),N=profile(roots,R,p,true),g=gap(M),g2=gap(N),C=R.reduce((x,r)=>x+r-1,0);if(g>c(A,B)*K+1e-9||Math.abs(g-g2)>2*C+1e-8)throw Error([R,A,B,g,g2]);tests++}}
text({tests,structured,maxR,example:c(1/3,1/6)})
```
```js
function rfree(n,r,p){for(let q=2;q**r<=n;q++)if(q!==p&&n%q**r===0){let d=2;while(d*d<=q&&q%d)d++;if(d*d>q)return false}return true}
let receipts=[];for(let K=5;K<=10;K++){let p=5,r=3,h=Math.max(3,Math.round((1-Math.sqrt(2/3))*K)),P=p**h,Q=p**K,v=Q+1;for(;v<=2*Q;v+=p){let okay=true;for(let i=0;i<3;i++)for(let j=0;j<2;j++)if(!rfree(v+j*Q-i*P,r,p))okay=false;if(okay)break}if(v>2*Q)throw Error('sieve');receipts.push({K,h,v})}let mixed=[];for(let K=5;K<=10;K++){let p=5,h=Math.max(3,Math.round((1-1/Math.sqrt(2))*K)),P=p**h,Q=p**K,v=Q+1;for(;v<=2*Q;v+=p){let ok=true;for(let i=0;i<2;i++)for(let j=0;j<2;j++)if(!rfree(v+j*Q-i*P,2,p))ok=false;if(ok)break}if(v>2*Q)throw Error('mixed');mixed.push({K,h,v})}text({receipts,mixed})
```
