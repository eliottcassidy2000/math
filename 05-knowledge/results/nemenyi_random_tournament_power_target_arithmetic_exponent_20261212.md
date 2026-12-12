# Random Eulerian targets: the odd part of the power sets the rarity exponent

Let G be a uniformly random labeled Eulerian graph adjacency over F₂, or equivalently a uniformly random symmetric zero-diagonal tournament flip board with G·1 = 0. Fix an even positive exponent h = D M, where D is a power of two and M is odd. We ask whether there exists **at least one** symmetric zero-diagonal A with A^h = G; this is a target probability, not a root-weighted one. Set m = floor(n/2). Then for positive constants C_odd(h) and C_even(h),

    Pr(G has an h-th root) ∼ C_parity(h) · m^(α(M)−1),

where α(1) = 1 and otherwise, with L = ord_M(2),

    α(M) = (1/L) Σ_(d=1)^L 1/gcd(M, 2^d−1).

In particular the probability tends to a positive constant for every fixed dyadic exponent. For sixth roots it is asymptotic to approximately 0.485 m^(−1/3) on odd orders and 0.335 m^(−1/3) on even orders. For an odd part 5 the decay exponent is 1/5; for 15 it is 2/5. For odd part 3^a the decay exponent is 3/8·(1−9^(−a)).

This combines the [fixed-target power dictionary](nemenyi_graph_even_power_alternating_fibers_packets_extension_degrees_20261212.md) with the local orbit weights behind [Euler's polynomial product](https://github.com/eliottcassidy2000/math/commit/efb5765c4b76ae973bc866496e745e78e2fc0b71). The distribution here is *not* the unrestricted graph half-characteristic law: Eulerian targets give a symplectic core in both parities, with a marked kernel vector only in even order.

## Exact coefficient formula and leading constants

Use a half-chain profile λ: the number of p-primary chains of each length is twice the multiplicity of that length as a part of λ. Denote its columns by λ'_j. For a degree-d irreducible p put q = 2^d and define the local weight

    w_q(λ) = q^(|λ|−2 Σ_j (λ'_j)^2)
              / ∏_j ∏_(i=1)^mult_j(λ) (1−q^(−2i)).

Indeed with dimensions 2m the orbit size is the symplectic group order divided by the product of primary centralizers, and w_q is the reciprocal local centralizer multiplied by q^(2|λ|). That extra factor is 2^(2m) on the whole coefficient and cancels in a probability. Let W_p(z) sum w_q(λ) z^(d|λ|) over all profiles, and V_p(z) sum it over profiles rootable by the primary test. At p = X in even order replace W_X by W_X^*, weighting each profile by 2^(2λ'_1)−1 (the nonzero kernel marks). Similarly use V_X^*, weighting by the number of marks that allow a root. This last number is the sum, over the admissible k in the fixed-target test, of

    (2^(2 mult_k(λ))−1) · 2^(2 Σ_(j>k) mult_j(λ)).

All these weights are nonnegative. The numerator is the m-th coefficient of the V product, and the denominator the m-th coefficient of the W product, with the starred values at X in even order. To see the conditioning in even order, choose a uniform full symplectic operator T and ask that it kill the physical c = 1. Within one conjugacy orbit all nonzero vectors are equivalent before c is fixed. Hence the fraction is the number of nonzero kernel choices divided by 2^(2m)−1; the same factor in the desired event counts only the kernel choices that allow a root. The common denominator cancels.

Write

    K_h = lim_(z↑1) (1−z)^α ∏_(p≠X) V_p(z),
    K_* = lim_(z↑1) (1−z) ∏_(p≠X) W_p(z).

These limits are positive. The constants are K_h/(Γ(α) K_*) times V_X(1)/W_X(1) or V_X^*(1)/W_X^*(1), respectively. The exact coefficient formula at h=6 yields 1,1,2,5,22,97,6749 rootable boards at orders 1 through 7. Literal labeled enumeration gives the same values.

## Why only the odd part controls the asymptotic power

The sole profile of size one is one pair of length-one chains. It passes the power test at p ≠ X exactly when a root α_p of p is an M-th power in F_(2^d)^*: the nilpotent packet consists only of ones, so it never obstructs this profile. In that field the power image is a subgroup of index gcd(M,2^d−1). The number of its elements of degree exactly d differs from its total size by O(2^(d/2)) up to a polynomial in d, by discarding the proper subfields. So the number of good irreducibles is

    g_d 2^d/d + O(poly(d) 2^(d/2)),  where g_d = 1/gcd(M,2^d−1).

At p=X nothing about this estimate is needed. In a nonzero primary the weight of the size-one profile is q/(q²−1). All higher-profile contributions in the local logarithm are O((|z|/2)^(2d)) uniformly on fixed compact disks inside |z| < sqrt(2), once d is large. To see this, the unmarked weight is at most q^(−|λ|) times a product whose inverse grows subexponentially in |λ| (at most one bounded factor per distinct part size). The size-one term is q^(−1)+O(q^(−3)); the bound for larger |λ| follows by summing over partitions. Consequently the entire nonzero product is exp(Σ_d g_d z^d/d) times a function analytic in some disk of radius >1 and positive at z=1. Keep finitely many small factors outside the logarithm if necessary. The p=X local factors, even with marking, are analytic for |z|<2: the mark factor is at most 2^(2λ'_1), and the extra quadratic column penalty in w_2 absorbs it up to a bounded factor.

The periodic sequence g_d has Fourier coefficients γ_j, with γ_0 = α. Explicitly, for ω = exp(2πi/L), g_d = Σ_j γ_j ω^(jd). Its exponential series is `∏_j (1−ω^j z)^(−γ_j)`. For j ≠ 0, strict positivity of g_d on the whole period implies Re γ_j < α. Thus the only strongest singularity is at z=1. By [singularity transfer](https://algo.inria.fr/flajolet/Publications/FlOd90b.pdf) with these finitely many separated singularities, the numerator coefficient is asymptotic to K_h times its local zero-primary factor at 1, times m^(α−1)/Γ(α). The denominator is the unrestricted case g_d=1, with a simple pole at 1. Its leading coefficient is the corresponding K_* times the unrestricted zero-primary factor. For M=3, g_d is 1 on odd d and 1/3 on even d, so the singular factors are (1−z)^(−2/3)(1+z)^(1/3). For M=3^a, the even degrees d=2r use v₃(2^d−1) = 1+v₃(r), and averaging the geometric distribution of v₃(r) gives α = 5/8 + (3/8)9^(−a).

## Replay

The script expands the exact coefficient prescription for sixth powers in floating point, verifies the small integer target census after normalization, and evaluates truncated versions of the convergent series for the constants. The independent literal graph-power replay is in the fixed-target note.

```js

function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function mu(n){let m=1;for(let p=2;p*p<=n;p++)if(!(n%p)){n/=p;m=-m;if(!(n%p))return 0;}return n===1?m:-m;}
function counts(d,M){
 const top=(1n<<BigInt(d))-1n, image=top/gcd(top,BigInt(M));
 let all=0n,good=0n;
 for(let e=1;e<=d;e++)if(!(d%e)){
  const u=BigInt(mu(d/e)),s=(1n<<BigInt(e))-1n;
  all+=u*s;good+=u*gcd(s,image);
 }
 if(all%BigInt(d)||good%BigInt(d))throw Error('degree count');
 return [Number(good)/d,Number(all-good)/d];
}
function parts(n,fn){let a=Array(n+1).fill(0);
 function go(k,r){if(!r){fn(a);return;}if(!k)return;
  for(let m=0;m*k<=r;m++){a[k]=m;go(k-1,r-m*k);}a[k]=0;}
 go(n,n);
}
function weight(a,q){
 let prod=1, col=0,e=0;
 for(let j=a.length-1;j>=1;j--){
  col+=a[j];e+=2*col*col-col;
  for(let i=1;i<=a[j];i++)prod*=1-q**(-2*i);
 }
 return q**(-e)/prod;
}
function packets(a,B){let s=0;for(let j=a.length-1;j>=1;j--){if(a[j]<(B-s%B)%B)return false;s+=a[j];}return true;}
function marked(a,h,k){
 for(let l=h*(k-1)+1;l<=h*(k+1);l++){
  const t=1+Math.floor((l-1)/h),r=l-h*(t-1);
  if(t!==k&&!(t===k+1&&r<h/2))continue;
  const b=a.slice();
  if(r>(b[t]||0)||t>1&&h-r>(b[t-1]||0))continue;
  b[t]-=r;if(t>1)b[t-1]-=h-r;
  if(packets(b,h))return true;
 }return false;
}
// One factor at X; return [unrestricted, rootable, all kernel marks, feasible kernel marks].
function zero(n,h){const ret=Array.from({length:4},()=>Array(n+1).fill(0));
 for(let m=0;m<=n;m++)parts(m,a=>{
  const w=weight(a,2);ret[0][m]+=w;if(packets(a,h))ret[1][m]+=w;
  let tail=1;
  for(let k=m;k>=1;k--){
   const newTail=tail*4**a[k], markedCount=newTail-tail;
   if(markedCount){ret[2][m]+=w*markedCount;if(marked(a,h,k))ret[3][m]+=w*markedCount;}
   tail=newTail;
  }
 });return ret;
}
function nonzero(n,q,B,s,all=false){const arr=Array(n+1).fill(0);
 for(let m=0;m<=n;m++)parts(m,a=>{
  if(all || a.every(x=>!(x%s)) && packets(a.map(x=>x/s),B))
   arr[m]+=weight(a,q);
 });return arr;
}
function conv(a,b,n){const c=Array(n+1).fill(0);for(let i=0;i<a.length&&i<=n;i++)for(let j=0;j<b.length&&i+j<=n;j++)c[i+j]+=a[i]*b[j];return c;}
function power(a,k,n){let c=[1];while(k){if(k%2)c=conv(c,a,n);k=Math.floor(k/2);if(k)a=conv(a,a,n);}return c;}
function expand(a,d,n){return Array.from({length:n+1},(_,i)=>i%d?0:(a[i/d]||0));}
function six(n){
 let all=[1],yes=[1];
 for(let d=1;d<=n;d++){
  const q=2**d,L=Math.floor(n/d),[good,bad]=counts(d,3);
  const any=expand(nonzero(L,q,2,1,true),d,n),A=expand(nonzero(L,q,2,1),d,n),B=expand(nonzero(L,q,2,3),d,n);
  all=conv(all,power(any,good+bad,n),n);
  yes=conv(yes,conv(power(A,good,n),power(B,bad,n),n),n);
 }
 const [a,b,c,d]=zero(n,6);return [conv(yes,b,n),conv(all,a,n),conv(yes,d,n),conv(all,c,n)];
}
const s=six(12);
const want=[1,1,2,5,22,97,6749];
for(let n=1;n<=7;n++){const m=n>>1,i=n%2?0:2;
 const x=s[i][m]/s[i+1][m]*2**((n-1)*(n-2)/2);
 if(Math.abs(x-want[n-1])>1e-6)throw Error('census '+n);
}
console.log(Array.from({length:12},(_,i)=>i+1).map(m=>[m,s[0][m]/s[1][m],s[2][m]/s[3][m]]));
function constants(deg){
 let a=0,b=0;
 for(let d=1;d<=deg;d++){
  const q=2**d,[good,bad]=counts(d,3);
  const growth=(arr)=>Math.log1p(arr.slice(1).reduce((a,b)=>a+b,0));
  const cap=d===1?34:d<4?16:d<9?8:4;
  a+=(good+bad)*growth(nonzero(cap,q,2,1,true))-1/d;
  b+=good*growth(nonzero(cap,q,2,1))+bad*growth(nonzero(cap,q,2,3))-(d%2?1:1/3)/d;
 }
 const fac=Math.exp(b-a)*2**(1/3)/1.3541179394264004;
 const z=zero(36,6).map(a=>a.reduce((a,b)=>a+b,0));
 return [fac*z[1]/z[0],fac*z[3]/z[2]];
}
console.log(constants(24));
console.log(constants(46));

```
