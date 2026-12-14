# The prime-tape countermodel has a sharp binomial cost on its forward branch

[Shannon's infinite construction](https://github.com/eliottcassidy2000/math/blob/275d26871d3d27200aefab6ab1228c07d3db4a0d/research/gilbreath_infinite_anchored_countermodel_fixed_lower_chart_20261214.md) keeps the true prime wall chart mod 4 while raising the entire wall by skipping primes. [Heraclitus's profinite extension](https://github.com/eliottcassidy2000/math/blob/cec17967284ee3f61fb2442fa37946233678c148/research/heraclitus_gilbreath_profinite_growing_label_and_gap_countermodel_20261214.md) lets the congruence precision grow. Here is the exact price of that construction’s interior-forward branch, and the admissibility condition for independent coordinatewise congruence locks.

## One recharge, then j debits

Index gaps from 0 and assume the first gap is exactly 1. Fix a prior tape of n gaps, and consider a reference wall orientation schedule beginning with one positive wall comparison at the next gap index n, followed by m negative comparisons. Assume a mod-4 compatible prior tape. As in the forward construction, on each new right diagonal all **interior** comparisons (everything before the last odd wall comparison) subtract in the forward direction. Choose the label at the increase to be the large prime Q. Let X_j be the label after j decreases (X_0=Q) and z_j>0 the even penultimate height spent on that j-th decrease, so the wall height falls by exactly z_j. Then, for each fixed j≤m,
```
 X_j = binom(n+j,j) Q
       + Σ_(1≤ℓ≤j) binom(n+j,j−ℓ) z_ℓ
       + O_(fixed prior tape,j)(1).
```
In particular the limiting lower envelope of X_j/Q in this branch is **exactly binom(n+j,j)**. The error is a fixed linear expression in old quantities; it is independent of Q and the debits. Generally every accumulation profile (X_j/Q, wall_j/Q) has the simultaneous form
```
 (binom(n+j,j) + Σ_(1≤ℓ≤j) binom(n+j,j−ℓ) θ_ℓ,
  1−Σ_(1≤ℓ≤j) θ_ℓ),     θ_ℓ≥0, Σ θ_ℓ≤1.
```
Conversely every profile in this closed simplex is an accumulation profile even when all X_j must be prime in prescribed reduced residue classes compatible with the true labels modulo 4. The past is held fixed for this limit.

**Proof.** Let D_j(t) be the interior right-edge height at backward propagation index t=0,…,n+j−1, with top gap D_j(0) and bottom even value z_j. Initially D_0(t)=Q plus an old constant at each t. Forward subtraction gives
```
 D_j(t)=z_j+Σ_(u=t)^(n+j−2) D_(j−1)(u).
```
The summation is zero if its range is empty. An initial constant vector of length n has after j repeated suffix sums the entry binom(n+j−1−t,j), taking infeasible indices as zero. A debit z_ℓ injects a constant vector of length n+ℓ at step ℓ, whose subsequent contribution at step j is binom(n+j−1−t,j−ℓ) z_ℓ. Sum top gaps over time and apply the hockey-stick identity to get the formula. The initial wall is Q+O(1), and the exact sum of the debits must be less than it.

For θ in the open simplex take a small fixed tolerance ε around each θ_j. Once the preceding labels are chosen, the interval of candidate next labels is obtained by translating the interval of permitted z_j by the preceding label plus the known sum of interior drivers. It has length comparable to εQ, stays inside [Q,CQ] for a fixed C, and lies in the required forward and decreasing branch if ε is small enough. The [fixed-modulus prime number theorem in progressions](https://doi.org/10.1112/S0010437X12000802) supplies a prime in the requested class for all sufficiently large Q, uniformly over the moving interval in [Q,CQ]. To reach the closure, first approximate any boundary point by open-simplex points and choose Q successively large for the corresponding fixed tolerances. There is no requirement of a short-interval prime theorem at a shrink rate tied to Q. This also proves the lower envelope is attained with `z_j=o(Q)` and all wall heights in the run asymptotic to Q.

The same finite replay shows the first two debits after recharge index 8: replacing the true next label 29 after 23 by 16,777,333 and continuing with primes 150,999,887 and 755,023,981 gives ratios about 1, 9.00023, 45.00262. The chart mod 4 agrees throughout, all comparison orientations on the new interior diagonals are forward, and the last wall height is 16,769,073. The limiting ratios on this branch are exactly 1, 9, 45. This prices the method, not a lower bound for *every* mod-4-compatible tape with other interior branches, and not a height estimate assuming an immediate next prime.

## Independent, arbitrarily strong congruence locks

Let p_i denote the true indexed prime labels. Impose label agreement mod A_i and outgoing gap agreement mod B_i, all declared before the construction. The effective label lock is
`C_i=lcm(4,A_i,B_(i−1),B_i)`; matching labels mod C_i suffices for both requested gap locks. If p_i is coprime to C_i at every sufficiently late index, then the forward-branch construction above works with those individual moduli: only finitely many appear in each recharge block, so one first fixes all of them, then takes Q large. Earlier indices can stay literal. In particular the label modulus may contain **every prime strictly below p_i with arbitrary specified exponents**, much more than fixed moduli eventually. Gap locks may analogously include every prime strictly below the smaller endpoint. Every requested wall lower bound at finitely many steps is met by raising the block’s Q while leaving a fixed positive reserve fraction. Then concatenate the blocks at the infinitely many actual positive comparisons (from [Hadamard's endpoint result](https://github.com/eliottcassidy2000/math/blob/30fb5c39bf988bdeb95730646f01a71952b089c9/research/gilbreath_exact_prefix_unbounded_prime_endpoint_same_lower_chart_20261214.md)). [Kaczynski independently reached the growing label wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/f6c4e8611fb3438c3cf69e4d6a007fcb3f94c2f5/cards/marked-ray-escape/gilbreath-growing-modulus-prime-subsequence.md). For the label locks alone the exclusion of p_i is sharp for a free replacement at index i: if p_i divides A_i, the only prime in that class is p_i itself. This is a statement about fixed indexwise residue observations, not a guarantee against a tester that selects the modulus from the unknown output.

The operation is “keep the directional branch, then sum recursively,” matching the [curried Pascal horizons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md). The new binomial demand is information that the mod-4 residue chart does not bound. The [prefix interval fold diameter](https://github.com/eliottcassidy2000/math/blob/ba0b895de7aff7fd1bcd1c678575f236b540334f/research/gilbreath_prefix_fold_diameter_gap_cap_8192_20261214.md) targets the other direction: the actual successor can impose a gap cap that excludes this forward-ray mechanism.

## Replay

3,264 exact binomial identities plus the consecutive prefix followed by three prime labels with its full lower chart checked.

```js
function adj(r){return r.slice(1).map((x,i)=>Math.abs(x-r[i]));}
function edge(r){let d=[];while(r.length){d.push(r.at(-1));r=adj(r);}return d;}
function bp(n,k){if(k<0||k>n)return 0n;let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r;}
function step(d,z){
 const D=Array(d.length+1);D[d.length]=z;for(let i=d.length-1;i>=0;i--)D[i]=D[i+1]+d[i];return D;
}
let checks=0;
for(let n=1;n<=24;n++)for(let m=1;m<=16;m++){
 const z=Array.from({length:m},(_,j)=>BigInt((11*n+7*j+5*m*j)%31));
 const Q=1n<<42n;
 let D=Array(n).fill(Q),X=Q;
 for(let j=1;j<=m;j++){
  D=step(D,z[j-1]);X+=D[0];
  const want=bp(n+j,j)*Q+z.slice(0,j).reduce((a,t,k)=>a+bp(n+j,j-1-k)*t,0n);
  if(X!==want)throw Error("binomial packet");
  checks++;
 }
}
function prime(n){if(n<2||n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(!(n%d))return false;return true;}
const real=[2];for(let i=3;real.length<32;i+=2)if(prime(i))real.push(i);
const gaps=real.slice(1).map((x,i)=>x-real[i]);const eps=[];
for(let n=1;n<gaps.length;n++){
 const D=edge(gaps.slice(0,n));const U=D.slice(0,-1).reduce((a,x)=>Math.abs(a-x),gaps[n]);
 eps[n]=U>D.at(-1)?1:-1;
}
const n=eps.findIndex((x,i)=>x===1&&eps[i+1]===-1&&eps[i+2]===-1);
const J=2,L=8,old=gaps.slice(0,n);
function next(lo,r){let y=Math.ceil(lo);y+=(r-y%L+L)%L;while(!prime(y))y+=L;return y;}
const Q=next(2**24,real[n+1]%8);let P=Q,d=edge(old),initialWall=Q-real[n]-d.reduce((a,x)=>a+x,0),W=initialWall;
let D=edge(old.concat(Q-real[n])).slice(0,-1).map(BigInt),flow=[Q];
const z=[];
for(let j=1;j<=J;j++){
 const S=Number(D.reduce((a,x)=>a+x,0n));
 const R=next(P+S+Math.floor(Math.sqrt(Q)),real[n+j+1]%8);
 const Z=R-P-S; if(Z<=0||Z>=W)throw Error("reference negative sign");
 z.push(Z);D=step(D,BigInt(Z));P=R;W-=Z;flow.push(P);
}
const actual=real.slice(0,n+1).concat(flow);
for(let i=0;i<actual.length;i++)if(!prime(actual[i])||actual[i]%8!==real[i]%8)throw Error("label");
function chart(g){const s=[];while(g.length){s.push(g.map(x=>x%4).join(""));g=adj(g);}return s.join("/");}
if(chart(actual.slice(1).map((x,i)=>x-actual[i]))!==chart(gaps.slice(0,n+J+1)))throw Error("same chart");
console.log({checks,n,Q,flow,z,initialWall,W,ratios:flow.map(p=>p/Q),limit:[1,Number(bp(n+1,1)),Number(bp(n+2,2))]});
```
