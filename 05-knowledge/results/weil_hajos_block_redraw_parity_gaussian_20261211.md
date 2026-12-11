# Eight-port Hall failures: burst redraws can keep the full-copy parity

The [independent redraw crossover](https://github.com/eliottcassidy2000/math/commit/a4dba062632af8fbffff48764e6e18b262444e7e) uses the expected number of fresh slots. That is not the right clock when redraws occur in bursts: even with a fixed positive fraction of fresh slots in expectation, conditioning on failure can leave the full-copy parity untouched. A separate deterministic-count extension reveals a Gaussian penalty at the square-root scale. Both statements fix the port count at eight.

## Deterministic redraw count: the Gaussian correction

Two inventories have $k$ slots, and at exactly $m$ of those slots the two types are independent rather than identical. Slot types and pairs are independent between slots; each uniform type is a perfect matching on eight named ports. Write
\[
 a=\tfrac17,\quad L=2\sqrt{a(1-a)},\quad r=1/\sqrt6,\quad
 R=(1+L)/2,\quad \kappa=(1-L)/(1+L),\quad \mu=(2a-1)/(1+L),\quad
 A=r/(1-r),\quad B=r/(1+r).
\]
For every sequence $m=o(k^{2/3})$ the failure probability, screened for singleton Hall cuts or not, is asymptotic to
\[
 \frac{28 L^kR^m}{\sqrt{2\pi k}}\,
 e^{-\mu^2m^2/(2k)}
 \left(A-(-1)^k\kappa^m B\right).
\]
At $m/\sqrt{k}\to v>0$, omitting the Gaussian loses the constant $e^{-\mu^2 v^2/2}$. For $m/\sqrt{k}\to\infty$ in the displayed range, omitting it gives an unbounded multiplicative error.

For a common-edge family, use score $Z=\mathbf1_E(\text{left})+\mathbf1_E(\text{right})-1$. Tilt by $r^{-Z}$. The copied signs are fair and their normalizer is $L$. The fresh normalizer is $LR$; their tilted probabilities at $-1,0,1$ are $(1-a,L,a)/(1+L)$. Let $T$ be their sum and $U$ their count of zeros. Then $E T=\mu m$, and $E(-1)^U=\kappa^m$. Conditional on the fresh scores, the copied walk must hit $j-T$ to give strict excess $j>0$, possible exactly when $k-U$ and $j$ have the same parity. Stirling on this walk, uniformly for $1\le j\le k^{1/3}$ and $|T|\le m$, gives the parity indicator times
\[
 \frac{2}{\sqrt{2\pi k}}\exp\!\left(-\frac{T^2}{2k}\right)(1+o(1)).
\]
Indeed $jm/k+j^2/k+m^3/k^2+(m+j)^4/k^3=o(1)$. Replacing $T^2$ by $(\mu m)^2$ incurs $o(1)$ relative averaged error after factoring out $e^{-\mu^2m^2/(2k)}$, also with the parity indicator retained. The absolute difference in exponents is at most $(m/k)|T-\mu m|$; its exponential tends to 1 in $L^1$ by the bounded-summand subgaussian estimate and $m^{3/2}/k=o(1)$. The omitted overshoots are negligible after summing $r^j$, because their cutoff exponent has order $k^{1/3}$ while $m^2/k=o(k^{1/3})$. Summing the parity indicators yields $A-(-1)^k\kappa^m B$, whose lower envelope is positive. This also explains why the approximation need not have the exact parity term as a separately resolved second-order asymptotic when $\kappa^m$ is tiny.

### Reduction from the 28 cuts to failure

Use the [exact eight-port Pareto census](https://github.com/eliottcassidy2000/math/commit/360f43cb938a70b8c3a580625a86a71e61ea3550) and [the fully copied star tilt](https://github.com/eliottcassidy2000/math/commit/7b348ede1693e0312a773902dca3bafc0e084b5c). For a rectangle with marginal fractions $x,y$ and overlap $i$, at any $z>1$ the copied and independent Chernoff factors are
\[
 \frac{1+(x+y)(z-1)+i(z-1)^2}{z},\qquad
 \frac{[1+x(z-1)][1+y(z-1)]}{z}.
\]
They are monotone in the displayed size data. For each of the nonstar frontier pairs $(1,57),(3,33),(7,21)$, take $i=x$ and $z=\sqrt{(1-y)/x}$. Both factors are strictly below $.67<L$, by substitution. For any rectangle dominated in both coordinates by $(15,15)$, use $z=\sqrt6$; the independent factor is at most $LR<L$, and the copied factor is strictly below $L$ unless it is one of the 28 common-edge cuts, by the census. Thus all nonleading cuts together have probability $O((L-c)^k)$, uniformly in the entire redraw count, for some fixed $c>0$.

At the star tilt, a copied-type atom has mass $1/30$ inside the family and $1/180$ outside. A different star overlaps it in at most three types and hence has mass at most $1/6$, giving strict slack. For singleton cuts the total tilted row and column masses also have strict slack: the singleton can have mass at most $1/30$ and its 57-type partner at most $1/2+42/180$. Any $o(k)$ redraw slots can alter either sum by only $o(k)$; concentration on the independent copied types eliminates intersections and the portion failing the singleton screen at exponential relative cost. The probability of passing the screen tends to one. This establishes the factor 28, with or without screening.

## Block redraws: a different Poisson clock

Partition the slots into $n=\lfloor k/b\rfloor$ blocks of size $b$, leaving the remainder copied. Redraw each whole block with probability $\epsilon$ independently; types within a redrawn block are still independently sampled. Fix $0<\epsilon<1$, let $b\to\infty$ with $b=O(\log k)$, and write
\[
 W=1-\epsilon+\epsilon R^b,\qquad
 \pi=\epsilon R^b/W,\qquad n\pi\to\tau<\infty.
\]
Along these sequences the failure probability is asymptotic to
\[
 \frac{28 L^k W^n}{\sqrt{2\pi k}}\,[A-(-1)^k e^{-\tau}B].
\]
To prove it, first condition on the number $H$ of redraw blocks, so $m=bH$. The moment factor $R^{bH}$ reweights $\operatorname{Bin}(n,\epsilon)$ exactly to $W^n\operatorname{Bin}(n,\pi)$. Under this new law the event $H>(\log k)^2$ has probability $o(k^{-1/2})$ by a binomial Chernoff bound. Even the crude one-star bound $L^k R^{bH}$ thus kills the discarded range on the scale of the asserted tail. Inside it $m=O((\log k)^3)$, so the Gaussian tends uniformly to 1 and the other error terms above vanish. The parity expectation is exactly $(1-\pi+\pi\kappa^b)^n$ under the reweighting and tends to $e^{-\tau}$. The nonstar bound remains negligible since $W^n=e^{-o(k)}$.

Conditioned on failure, along a fixed parity of $k$, $H$ tends to a Poisson$(\tau)$ variable with the atom at zero weighted by $A-(-1)^k B$, and all other atoms weighted by $A$; normalize by $A-(-1)^k e^{-\tau}B$. If, for example, $b=\lfloor\log k/(-\log R)\rfloor$, then $\tau=0$. The expected original number of redrawn slots is asymptotic to $\epsilon k$, but asymptotically no block redraws at all under failure. This counterexample concerns the effect of correlated redraw *indicators*, not copied types between distinct slots.

Three archive transfers: [hidden copied-subset orientation](https://github.com/eliottcassidy2000/math/commit/4b7e6dd1c162c92778cd7583da92d38beff51d38) emphasizes tilting unresolved packet marks; [nonisometric Segre galleries](https://github.com/eliottcassidy2000/math/commit/4306ebf4ebae371e301ae64502f92e6d6cc987db) shows why one coarse size can miss the admissible geometry; [conditioned prime residue screens](https://github.com/eliottcassidy2000/math/commit/abc82a27a97022a058e5baf083f2d00b9eaf36a0) suggests pinning the shared coordinates and averaging only after the exact conditional cost is known. Related but different: the [growing-port isolation crossover](https://github.com/eliottcassidy2000/math/commit/9f5a6a9323e3edfd54b2cf257e374c0b4d0b8c26) runs on the expected number of fresh compatible contacts.

## Replay

Twenty-eight numerical convolutions compare the Gaussian-corrected prefactor with the tilted walk, and 36 separate block parameter sets verify both exact weight identities by subset enumeration. The analytic estimates do not depend on these tests.

~~~js
const a=1/7,u=a*(1-a),L=2*Math.sqrt(u),r=1/Math.sqrt(6),R=(1+L)/2;
const q0=L/(1+L),q1=a/(1+L),qm=(1-a)/(1+L),mu=q1-qm;
const kappa=1-2*q0,A=r/(1-r),B=r/(1+r);
function check(ok){if(!ok)throw Error("replay mismatch");}
function fairWalk(n){
 const center=n&1, table=new Float64Array(n+1);
 let c=1;for(let i=1;i<=Math.floor(n/2);i++)c*=1-1/(2*i);
 if(center)c*=n/(n+1);
 table[(n+center)/2]=c;if(center)table[(n-center)/2]=c;
 for(let j=center;j+2<=n;j+=2){
  c*=(n-j)/(n+j+2);table[(n+j+2)/2]=c;table[(n-j-2)/2]=c;
 }
 return j=>Math.abs(j)<=n&&(n+j)%2===0?table[(n+j)/2]:0;
}
function tail(k,m){
 let p=[1];
 for(let h=0;h<m;h++){
  const next=new Float64Array(p.length+2);
  for(let i=0;i<p.length;i++){next[i]+=qm*p[i];next[i+1]+=q0*p[i];next[i+2]+=q1*p[i];}
  p=next;
 }
 const f=fairWalk(k-m);let sum=0;
 for(let j=1;j<=72;j++) for(let i=0;i<p.length;i++)sum+=r**j*p[i]*f(j-i+m);
 const pref=(A-(-1)**k*kappa**m*B)/Math.sqrt(2*Math.PI*k);
 return [sum/pref,sum/(pref*Math.exp(-mu*mu*m*m/(2*k)))];
}
let nr=0, block=0;
for(const k of [20000,20001,100000,100001])for(const m of [0,1,4,25,Math.floor(Math.sqrt(k)),Math.floor(2*Math.sqrt(k)),Math.floor(k**.61)]){
 const [raw, corrected]=tail(k,m);check(Math.abs(corrected-1)<.020);
 if(m>=Math.floor(2*Math.sqrt(k)))check(raw<.75);nr++;
}
for(const eps of [.1,.4,.8])for(const b of [1,3,10,20])for(const n of [2,5,8]){
 let v=0,p=0;
 for(let z=0;z<2**n;z++){
  const h=z.toString(2).split("1").length-1, mass=eps**h*(1-eps)**(n-h)*R**(b*h);
  v+=mass;p+=mass*kappa**(b*h);
 }
 const W=1-eps+eps*R**b,pi=eps*R**b/W;
 check(Math.abs(v/W**n-1)<1e-12 && Math.abs(p/v-(1-pi+pi*kappa**b)**n)<1e-12);block++;
}
console.log({nr,block});
~~~
