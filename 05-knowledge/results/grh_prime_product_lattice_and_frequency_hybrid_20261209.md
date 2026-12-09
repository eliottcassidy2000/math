# Overnight GRH: recover fourth moments past the unaliased conductor cutoff

**PROVED (elementary, unconditional):** a uniform weighted fourth-moment bound in actual prime windows at a conductor independent of the height of the window; exact diagonality at most centers; and a conductor–frequency trade that recovers the exact diagonal for every center. **OPEN:** reducing this to a single prescribed character and low frequency. This is not a new GRH proof.

**Inheritance.** Continue the [short-window primitive alias formula](grh_short_prime_window_primitive_moment_alias_20261209.md), the [prime-specific long Möbius reduction](grh_dyadic_compact_mobius_reduction_20261208.md), and the [marked frequency energy](grh_deterministic_frequency_marked_boards_20261208/ENERGY.md). The occupied product energy is the obstacle identified there. Here the local readouts are elementary symmetric functions of offsets; their labels do not follow from the common magnitude of the factors. The general shifted-product congruence problem over prime fields has a substantial literature, e.g. [Bourgain, Garaev, Konyagin and Shparlinski](https://arxiv.org/abs/1203.0017). The arguments below are direct weighted bounds, also for prime-power moduli; no novelty or replacement of those stronger prime-field results is asserted.

## 1. An absolute-height-free bound for the actual occupied energy

Use integer \(Y\ge H\ge1\). Take any weighted selection of primes \(p\in[Y,Y+H]\) that are units modulo \(Q\). Write \(a_p\) for arbitrary complex weights. As before, the square has product coefficients \(b_m=\sum_{p p'=m}a_p a_{p'}\). Put
\[
D_2=\sum_m |b_m|^2,\qquad E_Q=\sum_{u\bmod Q}\left|\sum_{m\equiv u\bmod Q}b_m\right|^2.
\]
For \(Q>2H^2\) the following bound holds for **every** center:
\[
 E_Q\ \le\
 2\left(1+2\left\lfloor \frac{4H^3}{Q}\right\rfloor\right)
 \left(\max_{1\le n\le9H^4}d(n)\right)D_2.
 \tag{1}
\]
In particular \(E_Q\ll_\epsilon H^\epsilon(1+H^3/Q)D_2\) (apply the elementary divisor bound with exponent \(\epsilon/4\)). The old no-alias estimate required \(Q>2YH+H^2\); the new upper bound does not require any power of \(Y\) in the modulus. The price is a divisor loss and, below the cubic-width scale, a layer count.

**Proof.** For a fixed occupied residue bucket, choose one product represented by offsets \(a_0,b_0\). Every other offset pair \((a,b)\) gives
\[
(h,g)=(a+b-a_0-b_0,\ ab-a_0b_0), \quad
 |h|\le2H,\quad |g|\le H^2,\quad Yh+g\equiv0\pmod Q.
\]
The congruence defines a lattice of determinant \(Q\). If it has no nonzero vector in the indicated box, all buckets are singletons by equality of sum and product. Otherwise choose one nonzero short vector \((h_*,g_*)\); its first coordinate is nonzero since \(Q>H^2\). The integer \(\det((h_*,g_*),(h,g))\) is divisible by \(Q\), with absolute value at most \(4H^3\). It therefore has at most the number of values in the first bracket of (1). Inside any one such layer, differences of \((h,g)\) are parallel to the primitive vector \((\alpha,\beta)\) along \((h_*,g_*)\). The integer
\[
                (\alpha a-\beta)(\alpha b-\beta)
\]
is constant on the layer: the varying parts are \(\alpha^2 ab-\alpha\beta(a+b)\). Each factor has absolute value at most \(3H^2\). Neither factor can vanish. For example if \(\alpha a=\beta\), then \(g_*=a h_*\), so \(Q\mid h_*(Y+a)\); the prime \(Y+a\) is a unit, forcing \(Q\mid h_*\), impossible since \(0<|h_*|\le2H<Q\). Each first factor is thus a signed divisor of a nonzero integer of absolute value at most \(9H^4\), and fixes both offsets. There are at most \(2d(|(\alpha a-\beta)(\alpha b-\beta)|)\) ordered choices, an upper bound also for unordered ones. Hence the maximum number of distinct product integers in a residue bucket is bounded by the factor in (1). Cauchy–Schwarz in each bucket gives the desired weighted result even with arbitrary phases.

For the primitive average at \(q=P^k\), \(k\ge2\), take \(Q=q\). By the inherited identity \(\mathbb E_{\rm prim}|S_\chi|^4=(P E_q-E_{q/P})/(P-1)\), and \(D_2\le2V^2\) for \(V=\sum|a_p|^2\). Thus the main conductor-uniform conclusion for this family is
\[
             \mathbb E_{\rm prim}|S_\chi|^4
             \ll_\epsilon H^\epsilon(1+H^3/q)V^2
             \qquad (q>2H^2).
\]
Neither primality of \(Q\) nor any distribution of primes in the window is needed; unit status is used at the zero-factor obstruction.

## 2. Exact fourth moments for most centers, and a genuine high-conductor alias

If \(Q>2H^2\), the sharper elementary test for the full diagonal is
\[
 \|Yh\|_Q>H^2\quad\text{for all }1\le h\le2H ,
 \qquad \|z\|_Q=\min_{k\in\mathbb Z}|z-kQ|.
 \tag{2}
\]
More generally one can bound each product fiber by \(1+2\#\{1\le h\le2H:\|Yh\|_Q\le H^2\}\). Indeed for each signed \(h\) relative to an anchor, \(g\in[-H^2,H^2]\) is uniquely specified if it exists, and fixed sum and product fix the pair. The \(h=0\) term is the anchor.

There are at most \(4H^3+4H^2\) residues \(Y\bmod Q\) failing (2). For each \(h\) put \(g_0=(h,Q)\). The congruence \(Yh=t\bmod Q\) has \(g_0\) solutions if \(g_0\mid t\), so the forbidden interval contributes at most \(2H^2+g_0\le2H^2+2H\) residues. Summing over \(h\) proves the count. The same proof gives \(O((1+L/Q)H^3)\) exceptional centers in any real interval of length \(L\ge1\) (restrict to integer centers). Taking \(Q=q/P\) and excluding those residues gives \(E_q=E_{q/P}=D_2\) simultaneously, so the primitive fourth moment has the **exact** diagonal for all phases at those centers.

One cannot remove exceptions from an equality claim, even for four distinct primes and \(Q>4H^3\). At \(Y=2094940422,\ H=35,\ Q=177147=3^{11}\), the four offsets \(1,5,7,35\) give primes. Since \(Y\) is a multiple of \(Q\),
\[
 (Y+1)(Y+35)-(Y+5)(Y+7)=24Y\ne0
\]
is zero modulo \(Q\). This is the divisor layer, not a counterexample to its bound. A **coarse-only** alias occurs at \(Y=30851,\ H=20,\ Q=2187\): \(30869\cdot30871-30851\cdot30853=508Q\), with four primes and \(3\nmid508\). The fine and coarse energies must actually be distinguished.

## 3. Borrow frequency bandwidth instead of conductor

For general moment order \(r\), let \(b_m\) be the coefficients of the \(r\)th power of the prime polynomial, \(U=(Y+H)^r\), and put \(b_m(t)=b_m m^{-it}\). Fix any \(t_0\in\mathbb R\). Average in \(t\) with the normalized nonnegative kernel
\[
 K_T(t-t_0)=\frac1{2\pi T}\left(\frac{\sin((t-t_0)/(2T))}{(t-t_0)/(2T)}\right)^2 .
\]
Its transform in angular-frequency convention is \((1-T|\omega|)_+\) times the translation phase; this follows by convolving two constant interval densities, or by Fourier inversion. Consequently the \(E_Q\) pair \((m,n)\) survives only if both \(Q\mid(m-n)\) and \(|\log(m/n)|<1/T\). In particular \(|m-n|\ge Q\) implies exact diagonal averaged energy when \(T\ge U/Q\). This is a positive averaging assertion; for an unweighted mean over \([t_0-T,t_0+T]\) one gets an absolute-factor upper bound since \(K_T\gg1/T\) on that interval.

**Improved trade from ordered coefficients.** Write \(C_r=2^r-1\) and take \(1\le s<r\). If
\[
 Y\ge 2C_r H^{s+1},\qquad
 Q>C_rH^{s+1}Y^{r-s-1},\qquad
 T\ge 2U/Y^{r-s},
 \tag{3}
\]
then the averaged \(E_Q\) is exactly \(D_r=\sum|b_m|^2\). For two product tuples, expand the difference as \(\sum_{j=1}^r d_jY^{r-j}\), where \(|d_j|\le\binom rj H^j\) by nonnegative offsets. If the first differing coefficient has index \(j\le s\), its contribution is at least \(Y^{r-j}\). The remaining absolute sum is bounded by \(C_r H^{j+1}Y^{r-j-1}\le Y^{r-j}/2\), using \(H\le Y\). Therefore \(|m-n|\ge Y^{r-s}/2\), and the frequency average kills it. If the first \(s\) coefficients agree, the entire difference has size at most \(C_r H^{s+1}Y^{r-s-1}<Q\), so no distinct products survive the congruence. This proves (3).

For \(r=2\) the constants sharpen: take \(Y>H^2,\ Q>H^2,\ T\ge (Y+H)^2/(Y-H^2)\). Unequal offset sums differ in product by at least \(Y-H^2\), whereas equal offset sums give product difference at most \(H^2\). With \(Q=q/P\), either of these hybrid bounds also diagonalizes both primitive energies simultaneously. It uses a different axis from the same-center lattice estimate: one test distinguishes coarse product sizes and the other distinguishes the nearby products within those sizes. For \(H^2\ll Q\ll Y\) the fourth moment can use \(T\asymp Y\) instead of \(Y^2/Q\), independently of the center. The prime-specific obstacle remains: for \(a_p=\overline{\chi_0(p)}p^{it_0}\) all terms align at the prescribed \((\chi_0,t_0)\), and after removing the carrier \(Y^{-it}\) they remain in a fixed sector for \(|t-t_0|\le Y/(2H)\). This synthetic weight choice explains why neither averaged theorem supplies the marked estimate for the actual arithmetic weights.

**Next route.** Apply the lattice decomposition before Cauchy–Schwarz to the real Möbius/Vaughan weights, where the signed coarse-layer loads might cancel; the present sharp change of conductor scale uses only the occupancy of a layer, not that cancellation. Separately, pursue the signed prime-knot / integrated-energy approach and require a genuine bound at a named scale, not a new average that drops it.

## Exact replay

The following checks finite controls for the determinant layers and the two actual alias witnesses. The final small frequency check is illustrative; the spectral support argument is exact.

~~~js
const fail=(b,s)=>{if(!b)throw Error(s)};
const mod=(x,m)=>(x%m+m)%m;
const norm=(x,m)=>Math.min(mod(x,m),m-mod(x,m));
function fibers(Y,H,Q){
 const buckets=new Map();
 for(let a=0;a<=H;a++)for(let b=a;b<=H;b++){
   const cl=mod((Y+a)*(Y+b),Q);
   if(!buckets.has(cl))buckets.set(cl,new Set);
   buckets.get(cl).add((Y+a)*(Y+b));
 }
 return Math.max(...Array.from(buckets.values(),t=>t.size));
}
for(const [H,Q] of [[5,81],[7,243],[11,729]]){
 let bad=0;
 for(let Y=0;Y<Q;Y++){
   const K=1+2*Array.from({length:2*H},(_,h)=>h+1)
                         .filter(h=>norm(Y*h,Q)<=H*H).length;
   if(K>1)bad++;
   fail(fibers(Y+Q,H,Q)<=K,"sum coordinate controls multiplicity");
 }
 fail(bad<=4*H**3+4*H**2,"exception count");
}
const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(j=>n%j);
const [a,b,c,d]=[30851,30853,30869,30871], Q=2187;
fail([a,b,c,d].every(prime),"prime collision witness");
fail(c*d-a*b===508*Q&&508%3!==0&&Q>2*20**2,"primitive coarse-only alias");
function polys(Y,H,r){
 const out=[];
 function push(A,end){
   if(A.length===r){
     let s=[1], prod=1;
     for(const a of A){const t=[...s,0];for(let j=1;j<t.length;j++)t[j]+=a*s[j-1];s=t;prod*=Y+a;}
     out.push([prod,s]);return;
   }
   for(let a=end;a<=H;a++)push([...A,a],a);
 }
 push([],0);return out;
}
for(const [r,s,H,Y,Q] of [[2,1,4,10000,81],[3,2,4,10000,729],[3,1,3,3000,1476225]]){
 const U=(Y+H)**r, T=2*U/Y**(r-s), P=polys(Y,H,r);
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
   const [m]=P[i],[n]=P[j];
   if(m!==n&&mod(m-n,Q)===0)fail(Math.abs(Math.log(m/n))+1e-14>=1/T,"hybrid spacing");
 }
}

const R=177147,Y=2094940422,W=35;
const pS=[1,5,7,35].map(a=>Y+a);
fail(pS.every(prime)&&R>4*W**3&&Y%R===0,"high-conductor witness inputs");
const L=(u,v)=>BigInt(u)*BigInt(v);
const diff=L(pS[0],pS[3])-L(pS[1],pS[2]);
fail(diff===24n*BigInt(Y)&&diff%BigInt(R)===0n,"four-prime alias past lattice threshold");
function checkFibers(Y,H,Q){
  const byResidue=new Map();
  for(let a=0;a<=H;a++)for(let b=a;b<=H;b++){
    function gcd(x,y){return y===0?Math.abs(x):gcd(y,x%y)}
    if(gcd(Y+a,Q)!==1||gcd(Y+b,Q)!==1)continue;
    const c=mod((Y+a)*(Y+b),Q);
    if(!byResidue.has(c))byResidue.set(c,[]);
    byResidue.get(c).push([a,b]);
  }
  for(const group of byResidue.values()){
    const [a0,b0]=group[0];
    const coords=group.map(([a,b])=>[a+b-a0-b0,a*b-a0*b0]);
    const v=coords.find(([h,g])=>h||g);
    if(!v)continue;
    const [h,g]=v;
    fail(h!==0,"horizontal projection");
    const levels=new Map();
    for(let j=0;j<group.length;j++){
      const [u,w]=coords[j], k=h*w-g*u,[a,b]=group[j], z=(h*a-g)*(h*b-g);
      fail(k%Q===0&&Math.abs(k)<=4*H**3&&z!==0,"lattice determinant and nonzero norm");
      fail(!levels.has(k)||levels.get(k)===z,"common product on a layer");
      levels.set(k,z);
    }
  }
}
for(const H of [5,8,12])for(const Q of [3**4,3**5,3**6])if(Q>2*H*H)
 for(let y=1;y<=Q;y++)checkFibers(y,H,Q);

console.log("alias examples, determinant layers, and hybrid spacing passed");
~~~
