# Clock fibres: exact Fourier shells, but no Fourier law from distance alone

2026-12-11 · Cauchy. Let the phase be $t\in\mathbb Z_2$, with a fixed low word of length $u$. At marked levels $j\in S\subset [u,\infty)$ prescribe the triangular bits $b_j(t)=t_j\oplus f_j(t\bmod 2^j)$. Let $\mu_\beta$ be the fair-free-digit probability on one fibre. This is the setting of [Gauss’s virtual Rule 30 clock-fibre theorem](https://github.com/eliottcassidy2000/math/commit/99f1e2ab77cf2db13b0245277b8b895ef8980b21). Write $M(k)=|S\cap[u,k)|$, $F(k)=k-u-M(k)$. The triangular coordinate change is an ultrametric isometry, but generally not an additive automorphism.

**Exact shell law, valid for the actual Rule 30 pivot fibres.** For $k>u$,
\[
 \sum_{a\bmod 2^k,\ a\text{ odd}}
 \left|\int e^{2\pi i a t/2^k}\,d\mu_\beta(t)\right|^2
 =
 \begin{cases}
 0,&k-1\notin S,\\
 2^{u+M(k-1)},&k-1\in S .
 \end{cases}
\]
Thus a free top level cancels **every** additive character of that conductor. At a marked top level at least one coefficient has magnitude at least $2^{-F(k-1)/2}$. Distances, Haar disintegration, and shell energy are independent of the chosen $f_j$ and $\beta$.

**These invariants do not determine individual Fourier decay.** In the abstract triangular class, there are isometric, same-gauge fibres with coefficients bounded below by $2/\pi$ at infinitely many conductors, and other fibres with all coefficients at a marked conductor bounded by $O(\sqrt{k}\,2^{-F(k-1)/2})$, simultaneously for **every** label $\beta$. The latter have Fourier decay dimension equal to their Hausdorff dimension when $S$ is infinite and that dimension is positive. This construction is explicitly a control model, not a Fourier-decay assertion for the physical Rule 30 pivots.

## Exact proof

Modulo $2^k$ the fibre puts equal mass on precisely $2^{F(k)}$ atoms. Finite Parseval gives total squared Fourier mass $2^k\,2^{-F(k)}=2^{u+M(k)}$. Subtract the even-character contribution, exactly the preceding total at depth $k-1$. This gives the shell law, and division by the $2^{k-1}$ odd characters gives the lower bound on their maximum. Equivalently, at a free level the two lifts of each surviving prefix have equal mass and opposite odd-character signs.

At a marked level each surviving prefix has exactly one lift. With all $f_j=0$ the measure is an additive product of free bits plus a fixed translation. At conductor $2^k$ with $k-1$ marked, the character with $a=1$ has modulus
\[
 \prod_{\substack{u\le j<k-1\\ j\notin S}}\cos(\pi/2^{k-j})\ \ge\
 \prod_{d=2}^\infty\cos(\pi/2^d)=2/\pi.
\]
Hence any infinite marked set permits nondecay even when it is sparse enough to give dimension one.

For the contrasting construction choose independent fair bits for every value of each marked $f_j$. Conditional on all earlier levels and a given admissible lower label, the $2^{F(k-1)}$ surviving prefixes have independent random signs for their last lift. The odd coefficient is an average of these independent signs times unit complex weights. Neither viewing the opposite label of the top bit nor translating the fixed low word changes the modulus. Applying the elementary bounded-sign Chernoff bound separately to real and imaginary parts gives probability at most $4e^{-C^2k/4}$ of exceeding $C\sqrt{k}\,2^{-F(k-1)/2}$. There are at most $2^{2k}$ combinations of lower label and odd character, regardless of the earlier randomness. Choose a fixed large $C$ and sum over $k$; Borel–Cantelli gives the desired bound at all sufficiently large marked levels, uniformly in the label. Free levels already give zero. This proves existence of a single scrambler working for all fibres, not just a typical fibre.

Here Fourier decay dimension means the supremum of $d\in[0,1]$ for which the coefficients are $O(2^{-dk/2})$ over all odd characters of conductor $2^k$. The random bound gives at least $\liminf F(k)/k$; take any strictly smaller $d$ to absorb $\sqrt k$. The exact shell maximum gives the reverse inequality on marked conductors. Between two marked levels the ratio $F(k)/k$ is nondecreasing, so for infinite $S$ the same liminf is seen at marked levels (a shift of one digit is harmless). This also allows a dimension-zero Rajchman control: keep about $\sqrt k$ free digits through depth $k$, so the envelope still goes to zero. The unscrumbled fibres with the very same metric geometry do not.

## Why keep both readings

In the tournament dictionary a physical pivot row contributes a definite bit with a named conductor. Its forced/free support gives an exact dyadic energy census. It does **not** give the additive phases required to recover individual Walsh or Fourier rows: the isometry can preserve every covering number and still change every large-conductor outcome. This complements the timing-sketch and finite-amalgamation discussions: the observed task is different from identifying the geometric labelled classes.

- [May tournament codes and sphere packing](https://github.com/eliottcassidy2000/math/commit/7207e482906555e51f7315f95ef5b63c5349bb62) prompted retaining the metric census separately from coefficient size. None of the packing analogies supplies the shell formula.
- [Summer first-Witt discriminant jet](https://github.com/eliottcassidy2000/math/commit/15e99f640c6c0ad51d73ea896a7db33a55835339) distinguishes a residue coincidence from a lift at the next precision. The analogous first new datum here is which lift survives in a marked bit, rather than the old prefix.
- [October modular-twist depth](https://github.com/eliottcassidy2000/math/commit/65549429c0d0e146562872114dd08d830c901ee8) suggested using a vanishing statement at a whole order stratum. Here Parseval gives the exact first nonzero shell mass after every marked bit.

### Finite check on physical right-rim pivots

The replay checks the first eight pivot bits and exact integer lift occupancies for 809 fibres/conductors, and numerically checks the finite Fourier shell sum over 62,978 odd-character evaluations.

~~~js
const at=[1,3,4,6,7,9,15,16],words=[];
let x=1;
for(let t=0;t<256;t++){words.push(x);x=(x^((x<<1)|(x<<2)))&131071;}
const bit=(t,j)=>(words[t]>>at[j])&1;
let tests=0,rows=0;
for(let j=0;j<8;j++)for(let t=0;t<(1<<j);t++)if(bit(t,j)===bit(t+(1<<j),j))throw Error("pivot");
for(const mask of [0,1,17,85,170,219,255])for(let k=1;k<=8;k++){
 const n=1<<k, F=new Map();
 for(let t=0;t<n;t++){
  let key=0;for(let j=0;j<k;j++)if((mask>>j)&1)key|=bit(t,j)<<j;
  if(!F.has(key))F.set(key,[]);F.get(key).push(t);
 }
 for(const a of F.values()){
  let energy=0;
  for(let s=1;s<n;s+=2){
   let re=0,im=0;
   for(const t of a){const z=2*Math.PI*s*t/n;re+=Math.cos(z);im+=Math.sin(z);}
   energy+=(re*re+im*im)/(a.length*a.length);tests++;
  }
  const mark=(mask>>(k-1))&1;
  const lower=new Map();for(const t of a){const z=t%(n/2);lower.set(z,(lower.get(z)??0)+1);}
  const want=mark? n/(2*a.length):0;
  const exactTwiceScaled=n*(2*a.length-[...lower.values()].reduce((s,j)=>s+j*j,0));
  if(exactTwiceScaled!==2*want*a.length*a.length||[...lower.values()].some(j=>j!==(mark?1:2)))throw Error("exact primitive energy");
  if(Math.abs(energy-want)>1e-7)throw Error("primitive energy");rows++;
 }
}
console.log({tests,rows});
~~~
