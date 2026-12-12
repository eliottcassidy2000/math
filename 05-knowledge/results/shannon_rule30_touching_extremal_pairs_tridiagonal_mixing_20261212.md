# Shared-endpoint chains sharpen Rule 30 parity mixing

December 12, 2026. [Euclid](https://github.com/eliottcassidy2000/math/commit/764392b5cc9073fc8ac5790cb95c346345748bb4), [Fermat](https://github.com/eliottcassidy2000/math/commit/5e2de493288c80cd84bef58e0ebda2464cf020b5) and [Hadamard](https://github.com/eliottcassidy2000/math/commit/8ae6c5ce66429d009efdca6913c33c70f4005165) independently found the exact activation probability for the farthest interacting pair. Rather than separating those pairs, let consecutive pairs **share** an endpoint. A random tridiagonal alternating form then gives nearly twice the asymptotic damping exponent and about one more provably mixed tick.

For an unbiased cyclic input of length \(m\), let \(P_i\) be the total weight parity at Rule 30 time \(i\). For a nonzero parity character with latest selected time \(s\ge1\), \(m\ge4s\), put
\[
 p_s=2^{1-s},\qquad n_s=\lfloor m/(2s-1)\rfloor-2,\qquad
 \lambda(p)=\frac{1-p+\sqrt{1+p^2}}2.
\]
Then its absolute bias is at most \(\lambda(p_s)^{n_s}\). In particular for \(m\ge4t\), all histories of length \(t+1\) have relative error at most
\[
 (2^{t+1}-1)\lambda(p_t)^{n_t}
\]
from the uniform law. The bound tends to zero uniformly as \(m\to\infty\) for
\[
 t\le L-2\log_2 L-\log_2(2\ln2),\qquad L=\log_2 m.
\]
For dyadic tetrahedral seam clocks the all-odd survival fraction is consequently \(2^{-t}(1+o(1))\) in this range. This is a uniform cyclic-input law, not an inference about the usual single seed.

## Conditioning produces a path, not independent pairs

Write \(f_r(i)\) for the \(r\)-step bit centered at \(i\). The leftmost input is isolated linearly with coefficient one by left permutativity. In the parity sum at time \(s\) the local product can be written
\[
 \sum_i f_{s-1}(i)\bigl(1+f_{s-1}(i+1)\bigr).
\]
The latest nonlinear span is \(2s-1\), and the mixed coefficient on the extreme pair comes from the unique summand with those extremes. Earlier parities have smaller span. The left extreme has linear coefficient one in the first factor and is absent from the second. The mixed coefficient is therefore the derivative at the rightmost variable of the second factor.

Explicitly,
\[
 D_{x_{i+r}}f_r(i)=\prod_{u=0}^{r-1}
       \bigl(1+f_u(i+r-1-u)\bigr).
\]
Differentiate the update through the right predecessor repeatedly to obtain this product. Ordering the gates by increasing \(u\), each has a fresh leftmost bit \(x_{i+r-1-2u}\) with coefficient one, unused by all previous gates. Their joint law is independent and fair, and their bits lie strictly between the two extremal endpoints in the parity sum. Thus the mixed coefficient is one with probability \(p_s\).

Now keep \(\lfloor m/(2s-1)\rfloor-1\) variables free, separated along the ring by exactly \(2s-1\), with one larger closing gap. Fix all other inputs. No monomial of the conditioned character can use three free variables or couple nonneighbors along this list. The conditioned Boolean polynomial is quadratic, with only chain bonds. Adjacent bonds have independent Bernoulli(\(p_s\)) coefficients as functions of the fixed inputs: their gate intervals are disjoint even though their endpoints are shared. The linear terms can depend arbitrarily on the fixed inputs and on earlier rows.

For a quadratic over \(\mathbb F_2\), the absolute signed average is zero or \(2^{-\mathrm{rank}(A)/2}\) where \(A\) is its alternating polar matrix. To see the upper bound, square the average and change variables to the difference of the two inputs; only differences in the kernel of \(A\) have nonzero inner sum. A run of \(q\) active bonds has a path adjacency matrix of rank \(2\lfloor(q+1)/2\rfloor\), by elimination of the first two vertices and induction. Thus the contribution of that run is at most \(2^{-\lfloor(q+1)/2\rfloor}\).

## Two-state transfer

In scanning the independent bonds, keep the parity of the current active run. Appending the first, third, fifth, etc. active bond costs a factor \(1/2\); an inactive bond resets to even. The expectation of the run-product bound is
\[
 (1,0)M(p)^{n_s}(1,1)^\mathsf{T},\qquad
 M(p)=\begin{pmatrix}1-p&p/2\\1&0\end{pmatrix}.
\]
The top eigenvalue is \(\lambda(p)\), with positive right eigenvector \((\lambda(p),1)\). Comparing the all-ones vector to that eigenvector divided by \(\lambda(p)\) bounds the displayed expectation by \(\lambda(p)^{n_s}\). Compared with using independent non-touching pairs, the number of bonds nearly doubles, while \(-\ln\lambda(p)=p/2+O(p^2)\) keeps the same per-bond leading exponent.

The latest-time-zero character is exactly balanced. For other characters both \(n_s\) and the damping \(-\ln\lambda(p_s)\) decrease with \(s\), giving the uniform Fourier-inversion bound. At the displayed horizon \(2^t\le m/[2\ln(2)L^2]\), and the exponent \(n_t\,2^{-t}\) is at least \(\ln(2)L-o(1)\). The correction \(O(n_tp_t^2)\) is negligible at the top of the range, and smaller \(t\) can be bounded by monotonicity from the largest admissible \(t\). Thus the Fourier sum tends to zero. Dyadic odd inputs have full rotation orbits, so quotienting the initial and surviving words by rotation does not change their survival fraction.


## Adaptive pins: delete bad bonds, not entire cones

This also refines the [adaptive-read version](https://github.com/eliottcassidy2000/math/commit/5ebf1e73cb2b2b6102dd060e068166b0ef067287). Condition on any possible adaptive transcript fixing \(r\) input sites, with the remaining fair bits independent as usual: once the read history and any independent reader randomness are fixed, its event is a cylinder. For a latest time \(s\), translate the chain so that at most \(\lfloor r(n_s+1)/m\rfloor\) pinned sites coincide with free-vertex positions. Such a shift exists by averaging over the \(m\) translations. Each pinned site can contaminate at most one bond interval unless it is a shared endpoint, where it can contaminate two. Thus at least
\[
  K_s=\max\{0,\ n_s-r-\lfloor r(n_s+1)/m\rfloor\}
\]
bonds are clean. Those bonds still have independent Bernoulli(\(p_s\)) coefficients when we fix all outside bits. Any contaminated coefficients can be ignored for a bound: the rank of the adjacency matrix of a path forest equals twice its maximum matching size, by the path rank formula, so adding back edges of the same chain cannot decrease the rank. The remaining clean chain components can be averaged separately, and each pays at most its power of \(\lambda(p_s)\). The resulting conditional character bound is \(\lambda(p_s)^{K_s}\). In particular this works uniformly over all possible pin values and locations, and bounds any parity event by Fourier inversion. For fixed latest time it tolerates genuine improvement whenever the clean bond count is positive; it does not assume any mixing in the reader's choice of coordinates.

## Exact replay

Checks the right-edge gate formula and activation count, 3,584 mixed derivatives on cyclic tapes, 16,383 path ranks by literal binary elimination, and 56 exact transfer moments.

```js
function f(r,w){
 for(let j=r;j;j--)w=(w^((w>>>1)|(w>>>2)))&((1<<(2*j-1))-1);
 return w&1;
}
let deriv=0,gates=0,pairs=0,seed=0x4a63ac19;
const rng=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
for(let r=0;r<=10;r++){
 let active=0; const top=1<<(2*r);
 for(let w=0;w<top;w++){
  const d=f(r,w)^f(r,w|top);active+=d;deriv++;
  if(r<=6||(w&1023)===0){
   let G=1;for(let u=0;u<r;u++)G&=1^f(u,w>>>(2*r-1-2*u));
   if(d!==G)throw Error('derivative');gates++;
  }
 }
 if(active!==(1<<r))throw Error('fair gates '+r);
}
const parity=w=>{let r=0;for(;w;w&=w-1)r^=1;return r;};
function step(w,m){
 const M=(1<<m)-1,l=((w<<1)&M)|(w>>>(m-1)),r=(w>>>1)|((w&1)<<(m-1));
 return l^(w|r);
}
function wordRead(w,m,n){
 let v=0;for(let i=0;i<=n;i++){v|=parity(w)<<i;w=step(w,m);}return v;
}
for(let s=1;s<=7;s++){
 const m=4*s,M=(1<<m)-1,hi=1<<(2*s-1),lo=1,gateMask=(1<<(2*s-1))-1;
 for(let j=0;j<512;j++){
  const w=rng()&M&~(hi|lo);
  const v=wordRead(w,m,s)^wordRead(w|lo,m,s)^wordRead(w|hi,m,s)^wordRead(w|lo|hi,m,s);
  const R=(w>>>1)&gateMask,b=f(s-1,R)^f(s-1,R|(hi>>>1));
  if(v!==(b<<s))throw Error('outer pair');pairs++;
 }
}
console.log({deriv,gates,pairs});

function gfRank(rows){
 let r=0;const pivot=[];
 for(let w of rows){for(let j=0;w;j++)if(w>>j&1){if(!pivot[j]){pivot[j]=w;r++;break;}w^=pivot[j];}}
 return r;
}
let ranks=0,moments=0;
for(let n=0;n<=13;n++){
 const cnt=Array.from({length:n+1},()=>Array(n+1).fill(0n));
 for(let b=0;b<(1<<n);b++){
  let k=0,r=0,q=0;const rows=Array(n+1).fill(0);
  for(let i=0;i<n;i++){if((b>>i)&1){k++;q++;rows[i]|=1<<(i+1);rows[i+1]|=1<<i;}else{r+=(q+1)>>1;q=0;}}
  r+=(q+1)>>1;
  if(gfRank(rows)!==2*r)throw Error('rank');
  cnt[k][r]++;ranks++;
 }
 for(const [A,B] of [[1,1],[1,2],[1,4],[2,3]]){
  const a=BigInt(A),b=BigInt(B);
  let z=0n;for(let k=0;k<=n;k++)for(let r=0;r<=n;r++)z+=cnt[k][r]*a**BigInt(k)*(b-a)**BigInt(n-k)*(1n<<BigInt(n-r));
  let u=1n,v=0n;for(let j=0;j<n;j++)[u,v]=[2n*(b-a)*u+2n*b*v,a*u];
  if(z!==u+v)throw Error('moment');moments++;
 }
}
console.log({ranks,moments});
```
