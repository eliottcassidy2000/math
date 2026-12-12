# Rule 210: closed image counts and an optimal one-bit repair at every horizon

**Proved.** Unlike the early linear image loss in Rule 30, the image loss in Rule 210 saturates on an explicit dyadic clock. On a ring of width \(n=2m\), put \(M_m=2^{v_2(m)}\) and
\[
 L(m,h)=2^m-2^{m-\min(h,M_m)}.
\]
Exactly \(2L(m,h)\) labeled rows are missing from the \(h\)-step image. The optimal loss of full-trajectory agreement with a rotation-equivariant permutation is
\[
 \Delta_{\rm rot}(2m,h)
 =2L(m,h)+2\sum_{\substack{w=m/2,m/4,\ldots\\w\ \mathrm{integer}}}
       \left[L(w,h)-L(w,(h-M_w)_+)\right].
 \tag{1}
\]
Here "loss" is the number of initial rows whose trajectories disagree by tick \(h\), not just the number with different endpoints on that tick. One minimum-edit equivariant permutation attains (1) at all ticks simultaneously and changes only **one bit per fundamental period** at every edited input, with no constant edit. At odd widths Rule 210 is already a permutation and both losses are zero.

## Difference map, depth and complete fibers

[Euclid's Rule 210 calculation](https://github.com/eliottcassidy2000/math/blob/efeefb19d119660a102f18535f125e5e2cb72041/05-knowledge/results/euclid_rule30_rule210_eight_truth_tables_dyadic_inverse_towers_20261212.md) gives a unique same-width predecessor outside the parity-aligned outputs, and this predecessor is itself unaligned. Thus those rows permute. On the two aligned sheets the occupied half-row advances by \(D=1+X\), up to an invertible shift and an exchange of parity. In a binary normal basis this is \(1+\sigma\), the additive Artin–Schreier operator with the cyclic Frobenius \(\sigma\). All ranks and divisibilities here are within the specified finite width.

In \(\mathbf F_2[X]/(X^m-1)\) the factor \(X+1\) has multiplicity \(M_m\); the complementary primary factor is coprime to \(X+1\). Thus the rank of \(D^h\) is \(m-r\), \(r=\min(h,M_m)\), and its image consists exactly of half-rows divisible by \((X+1)^r\). There are two copies of the image, joined at zero. A nonzero aligned image has \(2^r\) predecessors at depth \(h\), in a single input parity; zero has \(2^{r+1}-1\) in the two sheets together. Every unaligned row always has one. This gives the whole labeled fiber histogram, with coincident bins added. In particular the ordinary deficit is exactly \(2L(m,h)\) and stops growing at \(h=M_m\).

## Exact spatial period and the symmetry surcharge

For \(e\mid m\), let \(B_e(h)\) count **primitive labeled** half-rows of width \(e\) missing from the width-\(e\) half-row image at tick \(h\). A nonzero aligned row of primitive spatial period \(2e\) has an ancestor of that period all the way through if and only if its primitive half-row belongs to that image. In the smaller ring, a primitive output forces any ancestor to be primitive; in the larger ring equality of endpoint periods prevents an intermediate period drop.

A word of length \(d\mid e\) repeated to width \(e\) has its valuation increased by \(M_e-M_d\), the valuation of the geometric repetition polynomial \((X^e-1)/(X^d-1)\). With \(r_e=\min(h,M_e)\), Möbius inversion at **fixed ambient half-width** gives
\[
 B_e(h)=\sum_{d\mid e}\mu(e/d)L\bigl(d,(r_e-M_e+M_d)_+\bigr).
 \tag{2}
\]
The zero half-row contributes no missing row in this formula. Each nonzero primitive half-row gives the two spatial alignments. Thus the total missing count in the period-preserving partial map is \(2\sum_{e\mid m}B_e(h)\). Write \(m=2^a u\), \(u\) odd, and sum (2) over \(e\mid m\). Only equal or adjacent dyadic levels survive the Möbius factor. On the odd part the sum of divisors cancels everything except the whole \(u\). The two surviving contributions at level \(w\) are \(L(w,h)\) and \(-L(w,(h-M_w)_+)\), with the uppermost level unmatched. This gives (1).

For each rotation orbit in a fixed exact-period stratum, keep one incoming orbit with the deepest compatible backward history in that stratum (infinite depth is allowed on cycles). Choose the phase of the kept arrow as in the original rule. The kept arrows retain a chain to every target with any same-period history through \(h\), simultaneously at every \(h\). The other inputs and missing outputs can be matched orbit by orbit. Conversely, among starts agreeing through tick \(h\), the repaired permutation has distinct endpoints in that same-period image, giving the matching upper bound. This is the height-matching principle of [Riemann](https://github.com/eliottcassidy2000/math/blob/9eb09a54a5021f5e8cb91e5c741633b0f12b8244/05-knowledge/results/riemann_rule30_optimal_repair_all_horizons_height_matching_20261212.md) and [Littlewood](https://github.com/eliottcassidy2000/math/blob/5961492b7f814715dea06ee4a499bbc4d65b9ad0/05-knowledge/results/littlewood_rule30_equivariant_repair_exact_horizon_and_period_tax_20261212.md), applied to a different rule and an explicitly evaluated period-preserving image.

At one tick, the surcharge in (1) is \(\sum_{j=1}^{a}2^{m/2^j}\). At and beyond \(h=M_m\) it is zero. For instance, width 24 gives ordinary deficits \(4096,6144,7168,7680\) at ticks one through four and equivariant deficits \(4168,6240,7200,7680\).

## One bit per repair, and its sign

In the fundamental width \(2e\), missing rotation orbits correspond to primitive odd **half-word** necklaces of length \(e\). The spare source orbits have old outputs represented by either primitive even necklaces of length \(e\) or doubled primitive odd necklaces of length \(e/2\). This follows by solving the difference equation: the primitive even target has two same-period input orbits and one can be kept; a doubled odd shorter target has two opposite lifts exchanged by a half-period shift, giving one dropping source orbit at the full period. There are no other spare source orbits. At \(e=1\), the alternating input orbit supplies the zero half-word and is sent to the one half-word; the two full-width constants are fixed and unchanged.

[Baker, Chen, Li and Qian's marked itinerary](https://arxiv.org/html/2508.12924v2) matches these binary necklace families by changing one bit, as in [Hadamard's reading for Rule 30](https://github.com/eliottcassidy2000/math/blob/b7bc7dea0248c9908adee5573ef16d97fbc0bd08/05-knowledge/results/hadamard_rule30_equivariant_one_bit_all_periods_20261212.md). Apply it directly to each aligned half-word; there is no tile-support regrouping here. Choose rotating representatives that realize the flip and extend equivariantly. The choice of deepest kept parent does not change the old output at any spare source, so Hamming optimality, minimum assignment count, and simultaneous horizon optimality are compatible. Any nonzero change at primitive period \(2e\) repeats \(n/(2e)\) times, which is the lower bound and is attained. The exact minimum sum of Hamming changes at minimum assignment count is therefore
\[
 n\sum_{e\mid m} B_e(1)/e,\qquad
 B_e(1)=\tfrac12\sum_{\substack{q\mid e\\q\ {\rm odd}}}\mu(q)\,2^{e/q}.
\]
The number of upward minus downward **necklace** flips at that half-width is \(\mu(e)\), independent of the matching. For odd \(e\), this is the signed weight sum over primitive odd and even necklaces: Möbius subtraction leaves only the length-one parity-weight term. For even \(e=2d\), the primitive odd-minus-even necklace weight sum is \(B_d(1)\). The repeated odd class has total weight \(2A_d/d\), where \(A_d\) sums the weights of primitive labeled odd words of length \(d\). Odd-divisor Möbius inversion of the odd-weight sum gives \(2A_d/d=B_d(1)+1_{d\ {\rm odd}}\mu(d)\), since summing the weights of all odd words at length \(k\) gives \(k2^{k-2}\) except for the correction \(1/2\) at \(k=1\). Subtract and obtain \(\mu(e)\) again. Each necklace flip contributes once per physical site across its whole orbit, so the aggregate bias at a site is \(\sum_{e\mid m}\mu(e)=0\) for \(m>1\), and is one at width two.

## Exact replay

The first block checks all depths through 16 at widths through 15 and the complete fiber histograms. The second block builds the deepest-parent equivariant repair, finds the one-bit matching by finite augmenting paths, and checks every agreeing trajectory through depth 16 at widths through 12. It also checks the signed primitive-orbit identity through half-width 15. The proof of all-width matching uses the marked-itinerary theorem, not those finite checks.

~~~js
const image=(()=>{

const R=n=>Array.from({length:n},(_,i)=>i), pow2=(n)=>2**n, dyad=n=>n&-n, I=(m,h)=>pow2(m)-pow2(m-Math.min(h,dyad(m)));
const H=(m,h)=>{let s=0;for(let x=m;x%2===0;x/=2){let w=x/2;s+=I(w,h)-I(w,Math.max(0,h-dyad(w)));}return 2*I(m,h)+2*s;};
function rule(x,n){
 let y=0;
 for(let i=0;i<n;i++)y|=((x>>((i+n-1)%n)&1)^((1-(x>>i&1))&(x>>((i+1)%n)&1)))<<i;
 return y;
}
function per(x,n){
 const y=x; for(let i=1;i<=n;i++){x=((x<<1)&((1<<n)-1))|(x>>(n-1));if(x===y)return i;}
}
let checks=0, periodChecks=0,histChecks=0;
for(let n=1;n<=15;n++){
 const N=1<<n,A=R(N),T=A.map(x=>rule(x,n)),P=A.map(x=>per(x,n)),Tpow=A.slice();
 const m=n/2;
 for(let h=0;h<=16;h++){
  const f=new Uint16Array(N),s=new Set();
  for(let i=0;i<N;i++){
   let y=Tpow[i];f[y]++;if(P[i]===P[y])s.add(y);Tpow[i]=T[y];
  }
  const ordinary=f.filter(x=>x===0).length,sym=N-s.size;
  if(ordinary!==((n&1)?0:2*I(m,h))||sym!==((n&1)?0:H(m,h)))throw Error("image deficit "+[n,h,ordinary,sym]);
  if(n%2===0){
   const r=Math.min(h,dyad(m)),N1=N-2*(2**m-1)-1;
   const expect=Array.from({length:N+1},()=>0),g=expect.slice();
   expect[0]=2*I(m,h);expect[1]+=N1;expect[2**r]+=2*(2**(m-r)-1);expect[2**(r+1)-1]++;
   f.forEach(x=>g[x]++);
   if(expect.some((x,i)=>x!==g[i]))throw Error("hist");
   histChecks++;
  }
  checks++;periodChecks+=N;
 }
}
return {checks,periodChecks,histChecks};

})();
const repair=(()=>{

const R=n=>Array.from({length:n},(_,i)=>i), pow2=(n)=>2**n, dyad=n=>n&-n, I=(m,h)=>pow2(m)-pow2(m-Math.min(h,dyad(m)));
const H=(m,h)=>{let s=0;for(let x=m;x%2===0;x/=2){let w=x/2;s+=I(w,h)-I(w,Math.max(0,h-dyad(w)));}return 2*I(m,h)+2*s;};
function rule(x,n){
 let y=0;
 for(let i=0;i<n;i++)y|=((x>>((i+n-1)%n)&1)^((1-(x>>i&1))&(x>>((i+1)%n)&1)))<<i;
 return y;
}
function per(x,n){
 const y=x; for(let i=1;i<=n;i++){x=((x<<1)&((1<<n)-1))|(x>>(n-1));if(x===y)return i;}
}

const pc=x=>x?1+pc(x&(x-1)):0, rot=(x,n)=>((x<<1)&((1<<n)-1))|(x>>(n-1));
const mu=x=>{let m=1;for(let p=2;p*p<=x;p++)if(x%p===0){x/=p;m=-m;if(x%p===0)return 0;}return x===1?m:-m;};
let cases=0,maskChecks=0,signChecks=0;
for(let e=1;e<=15;e++){
 let N=1<<e, count=0;
 for(let x=0;x<N;x++){
  let P=per(x,e),y=rot(x,e),best=x;while(y!==x){best=Math.min(best,y);y=rot(y,e);}if(best!==x)continue;
  let w=pc(x);
  if(P===e)count+=w%2?w:-w;
  else if(2*P===e&&w%4===2)count-=w;
 }
 if(count!==mu(e))throw Error("signed primitive orbit");
 signChecks++;
}
for(let n=1;n<=12;n++){
 let N=1<<n,T=R(N).map(x=>rule(x,n)),P=R(N).map(x=>per(x,n)),C=R(N).map(x=>{let y=rot(x,n),b=x;while(y!==x){b=Math.min(b,y);y=rot(y,n);}return b;});
 let reps=R(N).filter(i=>C[i]===i), at=new Map(reps.map((x,j)=>[x,j]));
 let U=reps.map(x=>P[x]===P[T[x]]?at.get(C[T[x]]):-1), D=reps.map(()=>0), dep=reps.map(()=>0), J=reps.map(()=>[]);
 U.forEach((x,i)=>{if(x>=0){D[x]++;J[x].push(i);}});
 let Q=R(reps.length).filter(i=>D[i]===0);
 for(let i of Q){let j=U[i];if(j<0)continue;dep[j]=Math.max(dep[j],dep[i]+1);if(--D[j]===0)Q.push(j);}
 D.forEach((d,i)=>{if(d)dep[i]=Infinity;});
 let out=reps.map(()=>-1), missed=[], spare=[];
 for(let i=0;i<reps.length;i++){
  if(J[i].length){let k=J[i].reduce((u,j)=>dep[j]>dep[u]?j:u);out[k]=T[reps[k]];}else missed.push(i);
 }
 for(let i=0;i<out.length;i++)if(out[i]<0)spare.push(i);
 const adj=spare.map(i=>missed.flatMap(j=>{
  if(P[reps[i]]!==P[reps[j]])return [];
  let x=reps[j];do{if(pc(x^T[reps[i]])===n/P[reps[i]])return [[j,x]];x=rot(x,n);}while(x!==reps[j]);
  return [];
 }));
 const match=new Map;
 function pick(i,seen){for(let [j,x] of adj[i])if(!seen.has(j)){seen.add(j);let q=match.get(j);if(!q||pick(q[0],seen)){match.set(j,[i,x]);return true;}}return false;}
 if(spare.some((_,i)=>!pick(i,new Set)))throw Error("metric matching");for(let [i,x] of match.values())out[spare[i]]=x;
 const G=new Int16Array(N);
 for(let [i,x] of reps.entries()){let u=x,v=out[i];do{G[u]=v;u=rot(u,n);v=rot(v,n);}while(u!==x);}
 if(new Set(G).size!==N)throw Error("permutation");
 let actual=0;
 for(let x=0;x<N;x++)actual+=+(G[x]!==T[x]);
 if(actual!==((n&1)?0:H(n/2,1)))throw Error("edge count");
 let ok=new Uint8Array(N).fill(1), par=R(N), a=R(N);
 for(let h=1;h<=16;h++){
  let k=0;for(let i=0;i<N;i++){par[i]=G[par[i]];a[i]=T[a[i]];if(par[i]!==a[i])ok[i]=0;k+=ok[i];}
  if(N-k!==((n&1)?0:H(n/2,h)))throw Error("depth "+[n,h,N-k]);
  maskChecks+=N;
 }
 cases++;
}
return {cases,maskChecks,signChecks};

})();
console.log({image,repair});
~~~

## The output complement has a different clock: Rule 45

Rule 45 is the output complement of Rule 210, so its one-step fiber histogram is the same. Its next depths are **not** the same. Write \(D'_h\) for its missing-row count at width \(2m\), \(\epsilon=1_{m\ \mathrm{odd}}\), and use the Lucas trace \(L_m^\ast=\varphi^m+(-1/\varphi)^m\), with \(\varphi=(1+\sqrt5)/2\). Then
\[
\begin{aligned}
 D'_1 &= 2^m,\\
 D'_2 &= 2\cdot 2^m-2\epsilon,\\
 D'_3 &= 3\cdot 2^m-4\epsilon,\\
 D'_4 &= 4\cdot 2^m-4\epsilon-L_m^\ast+(-1)^\epsilon\,2\cos(m\pi/3)
                   +2\,1_{m\equiv2\pmod4}.
\end{aligned}
\]
Thus the first substantial collision correction here is on tick four and has the golden-ratio scale \(\varphi^m\), rather than the earlier additive saturation of Rule 210 or the plastic correction on Rule 30's tick two. At odd full widths Rule 45, like Rule 210, is bijective.

For the proof, a missing row has ones fixed on one parity, and an odd number of zeros in the free half-row. Swap parities if necessary so the even vertices are all one, and write the odd half as \(v_j\), \(w_j=1-v_j\). The next row has halves \((w_{j-1},w_j)\); the following row has halves \((1-(w_{j-1}\lor w_j),1-w_{j-1})\). When \(w\) is nonconstant, both are regular (both parities see a zero). The only omitted sources are the two alternators when \(m\) is odd, which run into the constant two-cycle, never lost at any depth. Each of the other \(2^m-2\epsilon\) sources has distinct images at the first two ages, by the unique-preimage condition.

At lag three the halves are
\[
 w_{j-2}\operatorname{XOR}((1-w_{j-1})w_j),\quad
 w_j\lor(w_{j-1}w_{j+1}).
\]
For nonconstant \(w\) the first half cannot be all one: any \(w_{j-1}=1\) would force the preceding \(w_{j-2}=1\), eventually all. The second is all one exactly when the zeros of \(w\), equivalently the ones of \(v\), are isolated. The exceptional target then has exactly two one-step predecessors. On the first half its zero positions are the disjoint union of the zero set of \(w\) shifted by one and by two; hence equality of exceptional targets in one parity sheet says the two \(v\)'s differ by a vector in the kernel of \(1+X\), so are equal or complementary. Both complementary sets can be independent only when alternating, and they have permitted parity precisely if \(m\equiv2\bmod4\). This creates exactly two doubly-lost outputs, one in each sheet. Any other exceptional target has its other source still present at depth three: a missing source of age zero or one would reach it in at most two ticks, contrary to the regularity just proved, and the only age-two collisions have just been identified.

The isolated sets have parity \(1-\epsilon\), with the empty set removed in the odd-\(m\) alternator exception. The independence polynomial of the half-ring is the trace of the \(m\)-th power of \(\begin{psmallmatrix}1&z\\1&0\end{psmallmatrix}\). Its evaluations at \(1\) and \(-1\) are \(L_m^\ast\) and \(2\cos(m\pi/3)\), respectively. For \(m=1\), only the empty set is allowed (the cyclic neighbor condition forbids the one). Counting the new losses yields the formulas.

### Exact checks for the Rule 45 addendum

~~~js
const even=(()=>{

const rule=(x,n)=>{let y=0;for(let i=0;i<n;i++)y|=(1^(x>>((i+n-1)%n)&1)^((1-(x>>i&1))&(x>>((i+1)%n)&1)))<<i;return y;};
const wt=x=>x?1+wt(x&(x-1)):0;
let out=[];
for(let m=2;m<=10;m+=2){
 let n=2*m,N=1<<n,F=Array.from({length:N},(_,x)=>rule(x,n)),I=Array.from({length:N},(_,x)=>x),a=0;
 for(let x=0;x<1<<m;x++)if(wt(x)%2&&(x&(((x<<1)&((1<<m)-1))|(x>>(m-1))))===0)a++;
 let v=[];for(let t=1;t<=4;t++){I=[...new Set(I.map(x=>F[x]))];v.push(N-I.length);}
 let p=[2**m,2*2**m,3*2**m,4*2**m-2*a+2*+(m%4===2)];
 if(v.join()!==p.join())throw Error(JSON.stringify({m,v,p,a}));
 out.push({m,a,v});
}
return out;

})();
const odd=(()=>{

const rule=(x,n)=>{let y=0;for(let i=0;i<n;i++)y|=(1^(x>>((i+n-1)%n)&1)^((1-(x>>i&1))&(x>>((i+1)%n)&1)))<<i;return y;};
const wt=x=>x?1+wt(x&(x-1)):0;
let out=[];
for(let m=1;m<=9;m+=2){
 let n=2*m,N=1<<n,F=Array.from({length:N},(_,x)=>rule(x,n)),I=Array.from({length:N},(_,x)=>x),a=0;
 for(let x=0;x<1<<m;x++)if(wt(x)%2===0&&(x&(((x<<1)&((1<<m)-1))|(x>>(m-1))))===0)a++;
 let v=[];for(let t=1;t<=4;t++){I=[...new Set(I.map(x=>F[x]))];v.push(N-I.length);}
 let p=[2**m,2*2**m-2,3*2**m-4,4*2**m-4-2*a];
 if(v.join()!==p.join())throw Error(JSON.stringify({m,v,p,a}));
 out.push({m,a,v});
}
return out;

})();
console.log({even,odd});
~~~
