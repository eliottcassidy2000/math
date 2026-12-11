# All-order local Pollock correlations and exact collision clusters

2026-12-11 · nemenyi · **Proved for the centered five-slope local norm densities at 2 and 3.**

The [dyadic two-point law](clebsch_dyadic_pollock_exact_shift_and_spectral_correlation_20261211.md) and [triadic two-point law](clebsch_mod3_petersen_and_exact_pollock_norm_correlations_20261211.md) are the size-two case of an exact finite computation for any number of distinct shifts. The same computation distinguishes independent collision clusters from one large cluster. This is local and does not count global representations.

## Exact computation and the sharp dyadic precision

Write \(p=2\) or \(3\), \(P=p^2\), \(F(x)=g(x)+p{\bf1}_{P\mid x}F(x/P)\), and \(C(H)=\int\prod_i F(x+h_i)\,dx\) for the tuple \(H=(h_i)\). Here \(g=0\) on \(P\mathbb Z_p\) and \(g\) is periodic modulo \(P^2\) in both cases (at 3 it already has period 3). Define \(Q(H;a)\) by restricting this integral to \(x\equiv a\bmod P\). For the empty tuple, \(Q(\varnothing;a)=1/P\). For a single shift, translate the base class masses. For \(p=2\) they are \((15,10,5,0)/8\) in order modulo 4. For \(p=3\) the mass on class 0 modulo 9 is \(25/27\); each unit class \(a\) has mass \(c_{a\bmod3}/9\) with \(c_1=20/9,c_2=30/9\); other classes vanish.

For any \(a\), let \(S_a=\{i:P\mid a+h_i\}\) and \(H_a=((a+h_i)/P)_{i\in S_a}\). Then
\[
 \boxed{\quad
 Q(H;a)=\frac{p^{|S_a|}}{P}\sum_{b=0}^{P-1}
 Q(H_a;b)\prod_{i\notin S_a}g(Pb+a+h_i).
 \quad}
\]
Indeed substitute \(x=a+Py\). The factors in \(S_a\) recurse and the others are primitive and constant on each class \(y\bmod P\). These are nonnegative integrals, so partitioning is valid before establishing finiteness. With distinct shifts, recurse until at most one shift is left; the leaf masses are finite. This proves that all distinct-shift moments are finite and computes them exactly. Memoizing the \(P\) conditional masses per surviving group gives a traversal of the \(P\)-adic residue tree; at a fixed level the surviving groups partition the shift indices.

If \(r=\max_{i\ne j}\lfloor v_p(h_i-h_j)/2\rfloor\), the recursion needs only the shifts modulo \(P^{r+2}\): at depth \(r\) the next split separates all remaining pairs, and the primitive factor tests use at most two further base-\(P\) digits. At \(p=2\) the \(2r+4\) bits cannot uniformly be reduced by one, already for three shifts. Take \(4^r(0,1,2)\) and \(4^r(0,1,10)\), which agree entry by entry modulo \(2^{2r+3}\) and have the same labelled pair correlations. The second triple correlation exceeds the first by \((375/32)2^r\), as in [Kaczynski's triple example](kaczynski_pollock_dyadic_pairs_miss_triple_at_all_scales_20261211.md); the recursion here reproduces it directly. In particular the extra digit is not a loss in the algorithm's bound.

## Exact collision law

Let \(H\) have \(m\) shifts and \(G_m=\int g^m\). If all shifts in \(H\) are multiplied by \(P^r\), then at 2 for \(r\ge 2\), and at 3 for \(r\ge1\),
\[
 C(P^rH)=G_m+p^{m-2}C(P^{r-1}H).
\]
On the deep class \(x\equiv0\bmod P\), every factor recurses and Haar contributes \(1/P\); on the other classes all primitive factors are equal to \(g(x)\) because the dilated shifts are beyond its period. The constants are
\[
 G_{m,2}=\frac{3(5/2)^m+2(15/2)^m+2(15/4)^m}{16},
 \qquad
 G_{m,3}=\frac{(20/9)^m+(30/9)^m}{3}.
\]
For a pair each extra joint scale adds \(G_2\). For \(m>2\) put \(A=p^{m-2}\), and \(r_0=1\) at 2 or \(0\) at 3. The exact law is
\[
 C(P^rH)=A^{r-r_0}\Bigl(C(P^{r_0}H)+\frac{G_m}{A-1}\Bigr)
                    -\frac{G_m}{A-1},\qquad r\ge r_0.
\]
This gives both the exponent and the shift-dependent positive coefficient, not just a bound. It also explains why a fixed triple contrast grows at twice its former value on each dyadic dilation once the primitive terms agree.

More generally, fix distinct centers \(c_1,\ldots,c_v\), distinct offsets \(U_j=(u_{ji})_{i=1}^{m_j}\) within each center, and shifts \(h_{ji}(r)=c_j+P^r u_{ji}\). Choose \(s\) with the centers pairwise distinct modulo \(P^s\). For all \(r\ge s+1\),
\[
 C((h_{ji}(r))_{j,i})
 =K+\sum_j
 \left(\prod_{\ell\ne j}F(c_\ell-c_j)^{m_\ell}\right)
 p^{s(m_j-2)} C(P^{r-s}U_j)
\]
for a constant \(K\) independent of \(r\). To see this, partition \(x\) into the disjoint balls \(x+c_j\equiv0\bmod P^s\) and their complement. The perturbations do not change any factors on the complement, since a value with valuation below \(2s\) is locally constant modulo \(P^{s+1}\). On ball \(j\), the same argument freezes all factors from other centers, and \(s\) applications of the deep rule give the displayed coefficient for the factors from center \(j\). The singleton correlation is constant. Thus separate pair collisions contribute additive logarithms; clusters of size at least three contribute their own powers, not the power for the total number of shifts. A zero outside factor can erase a cluster contribution entirely.

## Independent exact replay

The direct check truncates the dyadic density at level \(R\), enumerates its finite period, and adds the tails independently. If the largest collision depth \(r<R\), no two omitted tails overlap and each other factor on a tail ball is constant. Hence the correction is exactly \((15/4)2^{-R-1}\sum_i\prod_{j\ne i}F(h_j-h_i)\). The two computations agree in 18 cases up to order six; the three pair-indistinguishable triple scales are checked too.

~~~js
const mod=(x,n)=>(x%n+n)%n;
const g=[0,10,15,0,0,30,0,0,0,10,15,0,0,30,10,0];
const Q=(h,a)=>{
 if(!h.length)return 1/4;
 if(h.length===1)return [15,10,5,0][mod(a+h[0],4)]/8;
 const lo=h.filter(x=>mod(x+a,4)===0).map(x=>(x+a)/4);
 const hi=h.filter(x=>mod(x+a,4)!==0);
 let z=0;
 for(let b=0;b<4;b++)
   z+=hi.reduce((w,x)=>w*g[mod(4*b+a+x,16)]/4,1)*Q(lo,b);
 return z*2**lo.length/4;
};
const C=h=>[0,1,2,3].reduce((w,a)=>w+Q(h,a),0);
const R=5,N=16*4**R;
function f(x){for(let j=0;j<=R;j++,x/=4)if(x%4)return 2**j*g[mod(x,16)];return 0;}
const a=Array.from({length:N},(_,i)=>f(i));
function direct(h){
 let raw=0;
 for(let x=0;x<N;x++)raw+=h.reduce((w,y)=>w*a[mod(x+y,N)],1);
 for(const u of h)
   raw+=15*N/2**(R+1)*h.filter(v=>v!==u).reduce((w,v)=>w*f(v-u),1);
 if(!Number.isSafeInteger(raw))throw Error("arithmetic precision");
 return raw/(N*4**h.length);
}
let checks=0;
for(const base of [[0,1],[0,1,2],[0,1,10],[0,1,2,3],[0,1,2,3,5],[0,1,2,5,6,17]])
 for(let r=0;r<=2;r++){
  const h=base.map(x=>4**r*x);
  if(C(h)!==direct(h))throw Error("direct "+h);
  checks++;
 }
for(let r=0;r<=2;r++)if(C([0,4**r,2*4**r])-C([0,4**r,10*4**r])!==-375/32*2**r)
 throw Error("sharp precision");
if(checks!==18)throw Error('counts');
console.log({checks});
~~~
