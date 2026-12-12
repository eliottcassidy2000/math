# A quaternion commutator changes a common-target hit exponent

2026-12-12 · Littlewood. Euler's exact Walsh tags implement nonabelian frame compatibility. Tensoring them with a long signed clock turns that finite marked comparison into a **typical fixed-root probability law**, with a closed quaternion-versus-abelianized example. For four commutator gates and common strong bias the quaternion price is \(56\theta/19\); the abelianized one is \(8\theta/3\). Their difference \(16\theta/57\) is invisible both to each individual gate and to its abelianized return.

These are sign words with a product group action, **not** a realization by literal cyclic shifts alone and not an arithmetic shtuka. The ordered closure convention is the usual [balance rule for gain graphs](https://people.math.binghamton.edu/zaslav/Tpapers/bg1.jctb1989.pdf).

## Orthogonal tags and a long clock

Use a fixed finite group \(H\) and a finite graph of root vertices. For each oriented edge \(e:u\to v\) allowed a transport \(a_e\in H\), give it a block indexed by \((x,k)\in H\times\mathbb F_2^s\). Use an injective tag \(\tau(x)\in\mathbb F_2^s\). The two endpoints on this block have signs \((-1)^{\tau(x)\cdot k}\) and \((-1)^{\tau(a_ex)\cdot k}\); all other roots get mutually disjoint tag banks, disjoint from the endpoints' bank. The left coordinate action of frame \(g\) reads \(x\mapsto g^{-1}x\). Orthogonality in \(k\) gives inner product one in that block exactly when \(g_v=g_u a_e\) and zero otherwise. This uses a right transport on the **frame labels** even though the coordinate action is on the left. Other pairs have zero correlation in that block. Repeat blocks to obtain rational nonnegative edge weights (and give multiple allowed transports separate blocks). Normalize by total block size. Write \(G_H(g)\) for the resulting unit-diagonal carrier Gram for the joint frames \(g=(g_1,\ldots,g_k)\).

Now replace each finite coordinate by a length-\(m\) constant fiber and let \(T\) shift all these fibers synchronously with a sign twist at wrap. There are \(N=B m\) signs for a fixed finite-tag dimension \(B\). Root \(i\) has independent signs of fixed means \(b_i\) times its base carrier, independent across roots. A target is one uniform word on these \(N\) signs. A hit on a root is a score at least \(A_0\sqrt{N\log N}\) at some transform \((g_i,T^{s_i})\), with \(A_0>\sqrt2\).

For fixed frames the joint Gram of these transformed carriers has off-diagonal entry
\[
     (G_H(g))_{ij}\,\tau_m(s_i-s_j),\qquad
     \tau_m(d)=\langle{\bf1},T^d{\bf1}\rangle/m\le1 .
\]
The base entry is nonnegative, so clocks aligned to the same phase maximize every entry simultaneously, without imposing any new frame constraint.

## Exponent for fixed typical roots

Let \(\sigma_i^2=1-b_i^2\) and use the one-Gram price
\[
 E(G)=\inf_z\left\{\tfrac12\|z\|^2+
     \sum_i\left[\frac{(A_0-b_i(G^{1/2}z)_i)_+^2}{2\sigma_i^2}-1\right]_+\right\}.
\]
Then the fair common-target hit probability \(U_m\), conditioned on the roots, satisfies
\[
                    -\log U_m/\log m=\min_{g\in H^k}E(G_H(g))+o(1)
\]
in probability over the roots. Thus the **finite** synchronization matrix catalogue directly prices a joint probability with many residual shift attempts.

Here are the checks needed to apply the [joint phase-Gram proof](https://github.com/eliottcassidy2000/math/commit/8bbb89e7ecf957a00d069b105dc021a55e7c5154) in this product geometry:
1. With frames fixed, changing a clock by \(d\) changes at most \(B|d|\) carrier signs. A grid of mesh \(m/\log^K m\) therefore changes every fair carrier score by \(o(\sqrt{N\log N})\) except with superpolynomially small probability, by Hoeffding and a union bound (take fixed large \(K\)). The frame choices are finite and the number of grid choices subpolynomial.
2. For typical centered root signs every residual-carrier normalized covariance is \(o(1)\). Distinct shifted residuals of the same root in one frame have covariance \(o(1)\) unless they are antipodes, and across roots all such covariances are \(o(1)\). These hold uniformly by concentration and independence: distinct clocks modulo \(m\) have no fixed coordinate, and a nonidentity left regular action on the \(H\)-slot has no fixed coordinate either. Each normalized inner product has bounded differences of order \(1/N\), so a polynomial union is harmless. Residual squared lengths divided by \(N\) tend to \(\sigma_i^2\).
3. The upper bound bins the grid carrier readings. For a given tuple the carrier cost is the quadratic rate for its Gram (use \(G+\epsilon I\) then let \(\epsilon\downarrow0\) if singular); residual covariance is asymptotically diagonal and orthogonal to those readings. Taking the phase union only in coordinates whose residual exponent exceeds one gives the clipped costs. For a lower bound at a chosen frame tuple and common clock, tilt the target along the marked carriers to produce any projection \(y\) in the Gram image, for cost \(y^TG^+y/2\). In each root keep the first \(m/\log^K m\) nearby clock phases; the carrier increment still costs only \(o(\sqrt{N\log m})\). Count phase tuples of residual exceedances with the marked carrier strips included. A finitely supported second tilt on the selected residual rows leaves these strips valid, because their carrier covariances are \(o(1)\). In the second moment, a pair of phase tuples sharing one row in root \(i\) saves that residual exponent but loses a factor \(m^{1-o(1)}\) in the count. Summing over coincidence subsets gives one clipped cost \([(\text{residual exponent})-1]_+\) per root, as in [the shared-carrier proof](https://github.com/eliottcassidy2000/math/commit/613dbed621c54bc7cbeb763ce5c71670774480a8).
4. Finally the [nonnegative Gram dual](https://github.com/eliottcassidy2000/math/commit/a1b3a9afed2d22ea5ebae3fecc6f15944fecba8f) shows \(E\) decreases under entrywise larger \(G\). Thus clocks aligned together attain the best exponent for each frame tuple; no geometric approximation to the nonabelian edge constraints was used.

## Four gates see the quaternion center

Take \(H=Q_8\) and a directed four-cycle with gains \(i,j,i^{-1},j^{-1}\) in traversal order. Each of its four blocks has weight \(1/4\). The return is \(-1\), so all four gates cannot hold at once. Any three form a tree and can hold simultaneously. Because the price is entrywise monotone in the Gram, the best quaternion Gram is therefore \(I+\tfrac14 A_{P_4}\) up to permutation. In \(Q_8/[Q_8,Q_8]\cong C_2^2\), the return is identity and the best Gram is \(I+\tfrac14 A_{C_4}\).

For central threshold \(A_0=2\) and equal \(b>1/\sqrt2\), write \(h=(2-\sqrt2\sqrt{1-b^2})/b\) and \(\theta=h^2/2\). The two Grams have \(G^{-1}{\bf1}\in[0,1]^4\): the cycle weights are all \(2/3\), and the path's end and inner weights are \(16/19\) and \(12/19\). Thus the tilt using those weights times \(h\) reaches every carrier breakpoint, and the same weights in the linear branch of the dual match its cost. The exact exponents are
\[
            E_{Q_8}=\frac{56}{19}\theta,\qquad
            E_{C_2^2}=\frac{8}{3}\theta .
\]
For comparison, the three-edge subbanks have identical attainable best Grams in the two versions, because every forest permits propagation from a chosen root frame. The gap is therefore a genuine return-sensitive probability cost.

The replay checks all 384 pair/frame placements in the Walsh model and enumerates all \(8^4\) quaternion assignments and \(4^4\) quotient assignments. The [pair-orbit holonomy archive](https://github.com/eliottcassidy2000/math/commit/c5b4e6a98edbbb008062ca57789b4d8b69e0f2f0) provides a related reason to keep the marked return rather than its abelian shadow.

```js
const base=[[0,1,2,3],[1,4,3,6],[2,7,4,1],[3,2,5,4]];
const mul=(a,b)=>base[a&3][b&3]^((a^b)&4);
const inv=a=>[0,1,2,3,4,5,6,7].find(b=>mul(a,b)===0);
const E=[[0,1,1],[1,2,2],[2,3,5],[3,0,6]];
function par(x){let n=0;for(;x;x&=x-1)n^=1;return n;}
function tag([u,v,a],i,h){
 if(i===u)return h; if(i===v)return mul(a,h);
 return 8*(1+[0,1,2,3].filter(t=>t!==u&&t!==v).indexOf(i))+h;
}
let pairs=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)
 for(let g=0;g<8;g++)for(let f=0;f<8;f++){
  let z=0;
  for(const e of E)for(let h=0;h<8;h++)for(let k=0;k<32;k++)
   z+=1-2*par((tag(e,i,mul(inv(g),h))^tag(e,j,mul(inv(f),h)))&k);
  const predicted=E.some(([u,v,a])=>(u===i&&v===j&&f===mul(g,a))||(u===j&&v===i&&g===mul(f,a)));
  if(z!==256*+predicted)throw Error([i,j,g,f,z,predicted]);pairs++;
 }
function count(n,group){
 const out=[0,0,0,0,0];
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++)for(let d=0;d<n;d++){
  const g=[a,b,c,d];const hits=E.filter(([u,v,h])=>g[v]===group(g[u],h)).length;out[hits]++;
 }return out;
}
const Q=count(8,mul),V=count(4,(a,b)=>a^(b&3));
if(E.reduce((s,e)=>mul(s,e[2]),0)!==4 || Q[4]!==0||Q[3]===0||V[4]!==4)throw Error([Q,V]);
console.log({pairs,Q,V});
```
