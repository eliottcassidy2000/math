# Erdős #41: Detuned signed hits cannot concentrate at square-root resolution

**PROVED conditional consequence, not a proof of #41.** Suppose an infinite \(B_3\) set \(A\), with repetitions allowed in the unique-sum condition, satisfies \(A(X)\ge cX^{1/3}\) for all sufficiently large \(X\). Fix \(0<\delta<1/2\). There are constants \(R>1\), \(c_\delta,\eta_\delta>0\) such that, for a positive lower proportion of the scales \(X=R^j\), a set of tilts of measure at least \(\eta_\delta\) in \([1-\delta,1+\delta]\) has at least \(c_\delta\sqrt X\) ordered, pairwise distinct triples \(a,b,z\in A\cap[1,X]\) with
\[
       |a+b-\lambda z|\le 4\sqrt X.
\]
In particular a *fixed positive-measure set of tilts* has this property at infinitely many scales. The conclusion is at square-root tolerance, **not unit tolerance**. This gives a nonconcentration result complementary to the [unit-tolerance mean estimate](weil_erdos41_coefficient_detuning_20261211.md). The assumed positive lower density is the hypothetical obstruction to [Erdős #41](https://conjectures.io/problems/erdos41-erdos-41).

## A global off-diagonal budget and the correct smoothing scale

The \(B_3\) condition gives \(A(X)\ll X^{1/3}\). It also gives a global estimate, with no upper cutoff on the entries:
\[
   \#\{(a,z)\in A^2:a\ne z,\ |a-z|\le h\}\ll_c h^{2/3}\qquad(h\ge1).
   \tag{1}
\]
For the pairs with \(\min(a,z)>h\), adjoin any \(b\in A\cap[1,h]\). The signed integer \(a+b-z\) lies in an interval of length \(3h\). Distinct such triples give distinct signed integers: equating two signed values gives an equality of three-term sums, hence \(z=z'\) and \(\{a,b\}=\{a',b'\}\); the small input identifies \(b\). Divide by \(A(h)\gg h^{1/3}\). Pairs with a smaller entry at most \(h\) lie wholly in \([1,2h]\), and their count is \(O(h^{2/3})\) as well. The finitely many small \(h\)'s follow by monotonicity.

Choose \(R\) so that the shell \(A_j=A\cap(R^{j-1},R^j]\) has \(\gg_c X_j^{1/3}\) elements for every large \(j\), where \(X_j=R^j\). Write \(\epsilon_j=X_j^{-1/2}\). Let \(\nu_j\) be the measure assigning mass \(X_j^{-1/3}\) to the uniform probability interval of radius \(\epsilon_j\) centered at \(a/X_j\), for each \(a\in A_j\). For \(s=2/3\) its energy satisfies
\[
    I_s(\nu_j)\ll 1+\sum_{a\ne z\in A_j}|a-z|^{-s}.
    \tag{2}
\]
For an off-diagonal pair the averaged kernel is \(O(|(a-z)/X_j|^{-s})\): if the centers are separated by at least \(4\epsilon_j\) this is immediate, and otherwise integration against the bounded difference density gives \(O(\epsilon_j^{-s})\). The diagonal costs \(O(|A_j| X_j^{-2/3}\epsilon_j^{-2/3})=O(1)\). This last calculation is why unit-scale smoothing is not justified.

For shells through \(J\), all off-diagonal pairs counted by (2) are disjoint and their difference is at most \(X_J\). By (1) and layer-cake integration their total energy cost is \(O(1+\log X_J)=O_R(J)\). Thus the mean of \(I_s(\nu_j)\) along logarithmic scales is uniformly bounded. For any fixed integer lag \(L\), there is a positive lower proportion of \(j\) for which both \(I_s(\nu_j)\) and \(I_s(\nu_{j-L})\) are bounded by the same fixed constant, by Markov's inequality. This is a discrete, smoothed analogue of the [stationary annular pair-energy estimate](https://github.com/eliottcassidy2000/math/commit/50b7d16cf068fcacabff8a5bf7629a1fc609a921).

## A projection estimate at the critical exponents

Use the following compact-support form of the Fourier projection estimate. If \(\mu\) is a measure on a fixed bounded subset of \(\mathbb R^2\) with finite \(I_{4/3}\), and \(\tau\) is a finite measure on a bounded interval with \(\tau(I)\le M |I|^{2/3}\) for all intervals \(I\), then
\[
 \int\!\int_{\mathbb R}|\widehat\mu(t,tb)|^2\,dt\,d\tau(b)
 \ll_M \mu(\mathbb R^2)^2+I_{4/3}(\mu).
 \tag{3}
\]
In particular the average over \(b\) of the pushforwards by \((u,v)\mapsto u+bv\) has bounded \(L^2\) density (use Cauchy and Plancherel). The estimate is the endpoint needed here; replacing the direction distribution by Lebesgue measure would not suffice.

Here are details. Take a smooth compactly supported cutoff equal to one on the support of \(\mu\), convolve \(\widehat\mu\) with its rapidly decreasing Fourier transform, and use Cauchy–Schwarz to dominate \(|\widehat\mu(t,tb)|^2\) by a constant times
\[
   \int |\widehat\mu(\xi)|^2(1+|\xi_1-t|+|\xi_2-tb|)^{-N}\,d\xi .
\]
For a fixed \(\xi\) of size \(S\ge1\), the portion with \(|t|\) not comparable to \(S\) costs \(O(S^{1-N})\), since \(b\) lies in a fixed bounded interval. For \(|t|\asymp S\), split the decay into the two displayed coordinate distances, each with exponent \(N/2\). Integrating the second factor in \(b\) costs \(O_M(S^{-2/3})\) by the interval bound and dyadic summation around \(\xi_2/t\). Integrating the first factor in \(t\) costs a constant. Low frequencies are bounded directly. Thus the full kernel is \(O_M((1+|\xi|)^{-2/3})\); the Fourier energy identity for the Riesz kernel proves (3).

## Apply the estimate to perturbed integer triples

Choose a fixed \(L\) with \(R^{-L}<\delta/(16R)\) and take one of the good indices \(j\). Put \(X=X_j\). Use \(\nu_j\) for the \(a,z\) variables, **omitting their common original atom pairs** \(a=z\) from the product; the resulting two-variable measure is dominated by \(\nu_j\otimes\nu_j\). Use the rescaled measure from \(A_{j-L}\) for the parameter \(b\), with each original \(b\) again having mass \(X^{-1/3}\). Its smearing radius is \(R^{-L/2}\epsilon_j\le\epsilon_j\), and its critical \(2/3\)-energy is unchanged by the simultaneous spatial and mass rescalings. Its original atoms are disjoint from the larger shell. Restrict it to the points whose \(2/3\)-potential is at most a sufficiently large fixed \(M_0\), retaining at least half its mass. This parameter measure has an interval \(2/3\)-Frostman bound: for any interval meeting the retained set, center at one retained point and enlarge its radius by a factor two, then bound the mass by potential times radius to the \(2/3\).

On \(z\) bounded away from zero, \((a,z)\mapsto (u,v)=(a/z,1/z)\) is bi-Lipschitz on the relevant compact rectangle. The pushed two-variable measure has bounded \(I_{4/3}\): product energy is bounded by the product of the two \(I_{2/3}\)'s using \((x^2+y^2)^{-2/3}\le |x y|^{-2/3}\), and restricting a positive measure cannot increase that energy. Thus (3) gives a uniformly bounded \(L^2\) density \(f_j\) for the pushed smoothed ratio \((a+b)/z\).

There is a fixed positive mass of this density in the target window. Indeed divide \(A_j/X\) into finitely many bins of length at most \(\delta/(16R)\). Cauchy's inequality gives \(\gg_{\delta,R}X^{2/3}\) ordered distinct pairs in the same bin. Every retained parameter from \(A_{j-L}\) gives a ratio within \(\delta/2\) of 1 for those pairs, including the three jitters for all sufficiently large \(j\). The normalized pair mass and the retained parameter mass are bounded below independently of \(j\). Hence \(\int_{1-\delta}^{1+\delta}f_j\gg_{\delta,R,c}1\), and its uniformly bounded \(L^2\) norm forces \(f_j\ge c'_\delta\) on a subset of the target interval of measure \(\ge\eta_\delta\).

Finally, conditional on the jittered \(b,z\), the uniform jitter in \(a\) gives the ratio a density bounded by \(O(\epsilon_j^{-1})\) per triple of unit weight, by the change-of-variables factor \(z\ll1\). A triple contributes at \(\lambda\) only if its *unperturbed* integer residual is at most \((2+|\lambda|)\epsilon_j X\le4\sqrt X\). Each triple's mass is at most \(X^{-1}\); truncating the parameter can only reduce it. Thus \(f_j(\lambda)\ll X^{-1/2}\) times the required integer count. This proves the stated lower bound on the positive-measure sets, and the limsup of those sets has measure at least their uniform lower bound.

**Open boundary.** The square-root resolution is a consequence of paying the diagonal term in (2). The argument does not control the unit-tolerance detuning mass on sets of \(\lambda\) that move with \(X\). Removing that diagonal charge or replacing it by a finer discrete argument is a distinct next step. The existence of a positive lower critical density remains unproved.

## Exact finite replay

Check the signed-pair injection and the jitter-to-integer containment on finite strict \(B_3\) sets. This replays the discrete steps, not the Fourier bound or the hypothetical density premise.

```js
function B3(A){
 const seen=new Set();
 for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++)for(let k=j;k<A.length;k++){
  const s=A[i]+A[j]+A[k];if(seen.has(s))return false;seen.add(s);
 }
 return true;
}
const sets=[];
for(const start of [1,4,7]){
 const A=[start,start+1];
 for(let m=start+2;A.length<12;m++)if(B3([...A,m]))A.push(m);
 sets.push(A);
}
sets.push(Array.from({length:8},(_,i)=>4**i));
let signed=0,sandwich=0,scales=0;
for(const A of sets){
 if(!B3(A))throw Error("B3");
 for(let h=1;h<=A.at(-1);h=h<100?h+1:Math.floor(1.25*h)+1){
  const S=new Set(),small=A.filter(b=>b<=h);
  let N=0;
  for(const a of A)for(const z of A)if(a!==z&&Math.min(a,z)>h&&Math.abs(a-z)<=h){
   N++;
   for(const b of small){
    const q=a+b-z;if(S.has(q)||q<1-h||q>2*h)throw Error("signed budget");
    S.add(q);signed++;
   }
  }
  if(N*small.length!==S.size||S.size>3*h)throw Error("pair budget");
  scales++;
 }
 for(const a of A)for(const b of A)for(const z of A)if(new Set([a,b,z]).size===3){
  const H=Math.ceil(Math.sqrt(Math.max(a,b,z)));
  for(let l=8;l<=24;l++)for(const i of [-H,0,H])for(const j of [-H,0,H]){
   const need=l*(z+j)-16*(b+i+a);
   if(Math.abs(need)<=16*H&&Math.abs(16*(a+b)-l*z)>64*H)throw Error("jitter containment");
   sandwich++;
  }
 }
}
console.log({signed,sandwich,scales});
```

Output: `signed=1536, sandwich=657288, scales=455`.
