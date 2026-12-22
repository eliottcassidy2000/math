# Exact leading CRT-moment ledger: six-site marginal completeness, seven-site failure

**Scope.** Uniform leading-order arithmetic of the normalized local moments, not an upper bound for the actual integer-box shifted powerful-part moment. This extends [the four-site ledger and primitive elliptic extension](https://github.com/eliottcassidy2000/math/commit/0e687938101d41dc33cc74b7d191cf8bc741e744). In particular it applies to [Shannon's primitive five-site conic](https://github.com/eliottcassidy2000/math/commit/3150b91720b87d8153e1ddb1edf322bc0ad07ccb), [Riemann's Eisenstein four-phase carrier](https://github.com/eliottcassidy2000/math/commit/5a557fe9cab13dcbe3a13155cf4b1b942fba9d17), and higher-site reciprocal constructions without requiring any arithmetic conjecture.

Let n>=3 be fixed; let a_1,...,a_n be distinct integers of diameter at most X, X>=3. Write w_p(v)=1 for v=0,1 and p^(v/2) for v>=2, M_p=E_{x in Z_p} w_p(v_p(x)), J_p=E_x product_i w_p(v_p(x-a_i)); A_n=product_p J_p/M_p^n. Let B_2(d)=product over p^e exactly dividing d, e>=2, of p^e. For a subset S with |S|>=3 define d(S)=gcd_{i,j in S}|a_i-a_j| and for each triple tau put
```
G_m(tau) = lcm_{S contains tau, |S|=m} d(S)
H = lcm_{|tau|=3} product_{m=3}^n B_2(G_m(tau)).
```
**Theorem.** Uniformly in the offsets, with L=log X and constants depending only on n,
```
  (1/2) log H - O_n(log L) <= log A_n
                      <= (1/2) log H + O_n(L/log L).
```
(For bounded X one can replace log L by 1+log L.) Put G_m=lcm_{|S|=m} d(S). For n<=6 we have the exact integer identity H=product_{m=3}^n B_2(G_m); no common-anchor loss is possible. For n=7 this identity fails, and the loss in the predicted log moment can be >= (1/4-o(1)) log X.

## Proof: one coherent residue path
At p, a residue path through depth t has occupied cluster counts s_j at depths j=1,...,t. The largest possible cylinder exponent for the integral is
```
E_p = (1/2) max(0, max_{paths, t>=2} [2s_2-4 + sum_{j=3}^t(s_j-2)]).
```
Indeed the mass p^(-t) is charged once; a root valuation >=2 earns its first TWO digits, and a root valuation 1 earns zero. Truncating actual valuations at t gives exactly the displayed exponent, so the chosen cylinder contributes at least p^E. Conversely partition x by its greatest valuation t among the roots. For t>=2, each nonempty exact-maximum cylinder piece has weights fixed and mass <=p^(-t), hence contributes at most p^E. For t<=1 the whole contribution is <=1. Let K=max_{i<j}v_p(a_i-a_j). For each t<=K there are at most n occupied cylinders; past K the deepest branch is singleton and the contributions decrease by p^(-1/2) per extra layer. Thus p^E<=J_p<=C_n(K+2)p^E.

If no squared prime divides a difference, the events of valuation>=2 for different roots are disjoint. Then J_p=1+n(M_p-1), and M_p=1+O(1/p) by a geometric sum. Hence its normalized factor is 1+O_n(1/p^2), with summable log loss. At the other primes the normalization costs O_n(sum_{p|Delta}1/p)=O_n(log L), where Delta=product_{i<j}|a_i-a_j|. Split at L (small primes bounded by the harmonic sum; large prime count <=O_n(L/log L)). Also sum_{p|Delta} K log p<=log Delta<=n(n-1)L/2. Splitting at sqrt(L), the sum of log(C_n(K+2)) is O_n(sqrt(L) log(L+2)+L/log L)=O_n(L/log L). This proves the uniform estimate with sum E_p log p in place of (log H)/2.

## Exact anchored triple identity
For any positive maximizing path, depths with s_j<3 can be dropped: size two contributes zero, singleton negative. Thus one may stop at a cluster of at least three and choose a triple tau therein. Along the unique path of this triple, v_p(G_m(tau)) is the deepest cluster of size >=m containing tau. With phi(k)=k if k>=2, zero otherwise, the doubled reward is
```
2E_p = max_tau sum_{m=3}^n phi(v_p(G_m(tau))).
```
The first two layers are both counted at depth 2, as required; every layer j>=3 counts exactly the number of m from 3 to its cluster size. Conversely every triple yields one coherent path, so it cannot overshoot the optimum. Taking primewise maxima via LCM gives exactly H, proving the theorem. This is a fixed finite family of integer ledgers, not a maximum over a single common triple across all primes.

Let k_m=v_p(G_m). A priori 2E_p<=sum_m phi(k_m). Select a deepest triple cluster, depth k_3. Every cluster of size m>=4 at depth k_m<=k_3 intersects that triple if n<=6, because m+3>n. Residue clusters are laminar, so each of those clusters contains the triple (equal depth allowed). Every marginal maximum is therefore attained on one path, proving equality. In particular a disjoint 3+3 split at six does not yet create an incompatible higher-size reward.

## First strict split, unbounded loss
For any fixed prime p>=5 and integer h>=1, choose seven sites
```
0,p^(2h),2p^(2h),3p^(2h),
1,1+p^(4h),1+2p^(4h).
```
At p the quartet and triple are disjoint already mod p; the quartet persists exactly to 2h and the triple exactly to 4h. Therefore k_3=4h,k_4=2h,k_5=k_6=k_7=0; the unanchored candidate exponent is 3h while each actual path yields 2h. All other primes can only add nonnegative marginal loss. The diameter X=1+2p^(4h) gives h log p=(1/4+o(1))log X. The uniform error is o(log X), proving that independent marginal multiplication overestimates the CRT moment by at least X^(1/4-o(1)). For h=1,p=5 the literal fixture is (0,25,50,75,1,626,1251). This does not assert a seven-site *upper* extremizer; it identifies the first information boundary.

## Archive mechanisms
- [Session 177 Euler-aware odd-perfect support sieve and LCM neighborhood closure](https://github.com/eliottcassidy2000/math/commit/4cfb0a356fdea28336f872e04f30b954a8893427): simultaneous exponent requirements force a third edge (orders 5,3,15 at 11,13,4561). Here LCM likewise joins prime-local constraints, but the allowed alternatives are anchored paths, not independent requirements.
- [Shannon's two-Jordan Ferrers valuation-tree optimization](https://github.com/eliottcassidy2000/math/commit/5b707bd09b674e7f4c50e12dd837e5ebc9b53ed3): actual coherent subset paths replace separately optimized minors; analogous ultrametric accounting but the present objective is cylinder mass.
- [Six-port Berge–Fulkerson triple-intersection recovery](https://github.com/eliottcassidy2000/math/commit/33345b9ee09ca5dd99d5ec5e7502c6e2e8ca58e8): pairs lose named stars, while triples reconstruct matching-label masks. Here the triple is the least positive-reward anchor and seven sites are the first room for two incompatible competing marks. These are exact statements in their own models, not claimed reductions of either open conjecture.

## Exact replay
The following standalone JS uses integer pairs in Q(sqrt(p)) to evaluate local moments without floating point. 5,000 deterministic varied fixtures, plus 36 strict parametric fixtures at p=5,7,11 and h=1,...,12. It checks anchored formula and local upper/lower comparisons, not the analytic error estimate (proved above).
```js
function gp(p,j){return j%2?[0n,p**BigInt((j-1)/2)]:[p**BigInt(j/2),0n]}
function mul(a,b,p){return [a[0]*b[0]+p*a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}
function add(a,b){return [a[0]+b[0],a[1]+b[1]]}function scale(a,n){return a.map(x=>x*n)}function pow(a,k,p){let q=[1n,0n];while(k--)q=mul(q,a,p);return q}
function cmp(a,b,p){let x=a[0]-b[0],y=a[1]-b[1];if(!x)return y<0n?-1:y>0n?1:0;if(!y||x>0n&&y>0n||x<0n&&y<0n)return x>0n?1:-1;let z=x*x-p*y*y;return x>0n?(z>0n?1:-1):(z>0n?-1:1)}
function v(x,p){x=x<0n?-x:x;if(!x)throw Error("distinct");let i=0;while(x%p===0n){x/=p;i++}return i}
function moment(A,p,K){let den=p**BigInt(K+2),out=[0n,0n];function weight(d){return d>=2?gp(p,d):[1n,0n]}
function dfs(S,d,outer){if(d===K+1){if(S.length!==1)throw Error("leaf");let tail=d===1?[2n*p-1n,1n]:scale(add(gp(p,d),gp(p,d-1)),p);out=add(out,mul(outer,tail,p));return}
let base=p**BigInt(d),groups=new Map();for(let a of S){let t=String(a/base%p);if(!groups.has(t))groups.set(t,[]);groups.get(t).push(a)}
let W=weight(d);if(BigInt(groups.size)<p)out=add(out,scale(mul(outer,pow(W,S.length,p),p),(p-BigInt(groups.size))*p**BigInt(K+1-d)));for(let T of groups.values())dfs(T,d+1,mul(outer,pow(W,S.length-T.length,p),p))}
dfs(A,0,[1n,0n]);return{out,den}}
function prof(A,p){let n=A.length,K=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)K=Math.max(K,v(A[i]-A[j],p));let m=Array(n+1).fill(0),best=0;
for(let x of A){let scores=[];for(let j=1;j<=K;j++){let mod=p**BigInt(j),s=A.filter(y=>(y-x)%mod===0n).length;scores[j]=s;for(let k=3;k<=s;k++)m[k]=Math.max(m[k],j)}
let r=0;if(K>=2){r=2*scores[2]-4;best=Math.max(best,r);for(let j=3;j<=K;j++){r+=scores[j]-2;best=Math.max(best,r)}}}let marginal=m.slice(3).reduce((a,b)=>a+(b>=2?b:0),0);let anchored=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){let d=Math.min(v(A[i]-A[j],p),v(A[i]-A[k],p)),h=Array(n+1).fill(0);for(let r=2;r<=d;r++){let mod=p**BigInt(r),size=A.filter(y=>(y-A[i])%mod===0n).length;for(let m=3;m<=size;m++)h[m]=r}anchored=Math.max(anchored,h.reduce((a,b)=>a+b,0))}if(anchored!==best)throw Error('anchor');return{K,E2:best,marginal,anchored,m}}
let count=0,strict=0;for(let p of[2n,3n,5n,7n])for(let n=3;n<=7;n++)for(let t=1;t<=250;t++){let A=[0n];for(let j=1;j<n;j++)A.push(A[j-1]+BigInt(1+(t*17+j*31+t*j*7+j*j)%75));let I=prof(A,p),{out,den}=moment(A,p,I.K),lo=scale(gp(p,I.E2),den),hi=scale(lo,BigInt(40*(I.K+2)));if(cmp(out,lo,p)<0||cmp(out,hi,p)>0||I.E2>I.marginal||n<=6&&I.E2!==I.marginal)throw Error([n,p,A,I]);if(I.E2<I.marginal)strict++;count++}let example=[0n,25n,50n,75n,1n,626n,1251n];text({count,strict,example:prof(example,5n)})
let flags=0;for(let p of [5n,7n,11n])for(let k=1;k<=12;k++){let P=p**BigInt(2*k),Q=P*P,A=[0n,P,2n*P,3n*P,1n,1n+Q,1n+2n*Q],I=prof(A,p),{out,den}=moment(A,p,I.K),lo=scale(gp(p,I.E2),den);if(I.E2!==4*k||I.marginal!==6*k||cmp(out,lo,p)<0||cmp(out,scale(lo,BigInt(40*(I.K+2))),p)>0)throw Error('strict fixture');flags++}text({flags})
```
