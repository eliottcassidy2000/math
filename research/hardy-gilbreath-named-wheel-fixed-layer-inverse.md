# Exact named-wheel inverse price when the early size is fixed

The [downset inverse](https://github.com/eliottcassidy2000/math/blob/1b080c44afca5510069c943630e1740fd2d5747e/research/cauchy-gilbreath-named-wheel-inverse-on-downsets.md) allows all subsets beneath its top states. What if the early mixture is known to have **exactly \(h\)** holes on a board of \(M\) named holes? The sharp inverse changes: the arbitrary-mixture alternating column argument is no longer an admissible perturbation.

Let \(P_j=\prod_p(1-jb_p)\), with each after-span draw hitting at most one named hole, at probability \(b_p\) for each, and assume \(Mb_p<1\) and at least one nonzero hit probability. If all early states are \(h\)-sets, the sharp total-variation amplification is at most \(P_h^{-1}\). For the entire \(h\)-layer it **equals** \(P_h^{-1}\) exactly when \(1\le h\le M/2\). For \(h>M/2\) with more than one allowed state the improvement is strict. More generally on any family of \(h\)-sets, equality holds if and only if its immediate-shadow incidence columns are linearly dependent.

## Exact shadow criterion

For an early signed direction \(\sigma\) and a final named set \(B\) of size \(r\le h\), the output is
\[
(K\sigma)(B)=q_{h,r}\sum_{A\supset B}\sigma(A),\qquad
q_{h,r}=\sum_{i=0}^{h-r}(-1)^i\binom{h-r}{i}P_{r+i}.
\]
The factor \(q_{h,r}\) is the probability of precisely that output on any early set containing it. In particular the top layer alone contributes \(P_h\lVert\sigma\rVert_1\) to the output norm. The next-layer coefficient is \(P_{h-1}-P_h>0\). Equality therefore requires vanishing of the immediate shadow, and that already makes all lower shadows vanish by iterated summation (each lower incidence is counted a constant number of times). A vector in that kernel automatically has total mass zero, because each early set contributes to exactly \(h\) shadow coordinates. Normalizing its positive and negative parts gives actual probability laws attaining the ratio.

For \(h\le M/2\), choose \(h\) disjoint pairs and give their transversals alternating signs according to how many second choices they take. Every immediate shadow cancels in pairs. For \(h>M/2\), let \(D_h\) delete one site from an \(h\)-set and \(U_h\) add one site, using the adjoint operators on adjacent layers. Directly counting add-then-delete versus delete-then-add gives \(D_{h+1}U_h-U_{h-1}D_h=(M-2h)I\). Thus \(\lVert D_hv\rVert^2=\lVert U_hv\rVert^2+(2h-M)\lVert v\rVert^2\); the immediate shadow has no kernel, even on a subfamily of columns. Compactness gives a strict inequality in the inverse bound. When \(h=M\) there is only one possible early law and no nonzero contrast.

## Exact formula on co-singletons

Take \(h=M-1\) and write \(\sigma_j\) for the signed mass of the early state missing site \(j\). For a fixed partition into positive and negative sides, convexity of the output L1 norm lets us average within each side without increasing that norm. Zero coordinates can be assigned to either side before averaging. Under normalization to positive and negative mass one, an optimal contrast thus gives mass \(1/k\) to each of \(k\) names and mass \(-1/(M-k)\) to the rest, for some \(1\le k\le\lfloor M/2\rfloor\). Consequently the exact sharp inverse is the maximum over those \(k\) of the reciprocal of
\[
\sum_{r=0}^{M-1}\frac{q_{M-1,r}}{2k(M-k)}
 \sum_j \binom{k}{j}\binom{M-k}{r-j}\,|Mj-rk|.
\]
Indeed the signed mass of the missing names outside \(B\) is the negative of the signed mass of the names inside, giving the indicated binomial weights. For one draw this simplifies to
\[
\boxed{\quad \frac{1}{1-\lfloor M/2\rfloor b}\quad}.
\]
Only the top layer and the layer with two missing labels contribute. The latter's normalized sum for side size \(k\) is \((M-2+|M-2k|)/2\), minimized by a balanced split.

Example: for four names, known early size three, and one draw with \(b=1/10\), the sharp factor is **5/4**, not \(10/7\) from the top layer alone. With two draws of denominators 19 and 23 it is **437/359**. These formulas quantify distortion in phase-distribution inference; they make no claim about actual prime runs.

## Exact rational replay for the examples

```js
const text=console.log;

const abs=a=>a<0n?-a:a,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const frac=(a,b=1n)=>{if(b<0n)[a,b]=[-a,-b];const d=gcd(a,b);return [a/d,b/d];};
const plus=([a,b],[c,d])=>frac(a*d+b*c,b*d),times=([a,b],[c,d])=>frac(a*c,b*d);
const choose=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
function cosingle(M,D){
 const h=M-1,P=Array.from({length:h+1},(_,j)=>D.reduce((x,d)=>times(x,frac(BigInt(d-j),BigInt(d))),frac(1n)));
 const Q=P.map((x,k)=>P.slice(k).reduce((t,z,i)=>plus(t,times(z,frac(choose(h-k,i)*(i%2?-1n:1n)))),frac(0n)));
 const out=[];
 for(let k=1;k*2<=M;k++){
   let v=frac(0n);for(let r=0;r<=h;r++){
     let z=0n;for(let j=0;j<=k;j++)z+=choose(k,j)*choose(M-k,r-j)*abs(BigInt(j*M-r*k));
     v=plus(v,times(Q[r],frac(z,2n*BigInt(k*(M-k)))));
   }
   out.push(frac(v[1],v[0]).map(String).join("/"));
 }
 return out;
}
text([[4,[10]],[5,[10]],[4,[19,23]],[5,[19,23]],[8,[19,23,29]],[9,[19,23,29]]].map(([m,d])=>[m,d,cosingle(m,d)]));

if(cosingle(4,[10]).at(-1)!=="5/4"||cosingle(4,[19,23]).at(-1)!=="437/359")
throw Error("rational examples");
```
