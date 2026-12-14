# Gaussian fluctuations and exact skew of the random Rule 90 diagnostic budget

Use [Neményi's independent Steinhaus holes](https://github.com/eliottcassidy2000/math/blob/0ffc30452cf0539cdedca0c37efe140a7aae4b73/research/gilbreath_mod16_diagnostic_read_budget_independent_steinhaus_holes_20261214.md). At depth \(N=2^m\), independently fair frozen comparison signs give a read count \(R_m\) equal to \(L=3^m\) compulsory signs plus independent Steinhaus weights. For \(1\le k<m\) there are \(3^{m-1-k}\) holes of side \(2^k-1\). There are \(T=N(N+1)/2\) gates.

**Theorem.** With \(\mu_m=(T+L)/2\), \(\sigma_m^2=(T-L)/4\), the variable \((R_m-\mu_m)/\sigma_m\) converges in law to the standard Gaussian. Its exact unnormalized third central moment is
\[
 -\frac34\sum_{k=1}^{m-1}3^{m-1-k}\sum_{j=0}^{k-1}\binom{2^k-2^j}{2}
 =-\frac38(m+O(1))4^m.
\]
In particular its standardized skew is \(-6\sqrt2\,(m+O(1))2^{-m}\). The limiting statement does not model actual prime comparison signs as random.

## 1. Reveal a Steinhaus seed from left to right

In a side-\(n\) hole, let \(\chi_f=(-1)^{\langle f,b\rangle}\) be the Walsh character of the uniform seed \(b\) at support polynomial \(f\in\mathbf F_2[x]\). The hole weight minus its mean is \(-\frac12\sum_{0\le i\le j<n}\chi_{f_{i,j}}\) with \(f_{i,j}=x^i(1+x)^{j-i}\). Group the terms by right endpoint \(j\) and reveal seed bit \(j\) last. The group is a martingale difference \(D_j\), since every group character contains that bit.

After removing the last bit from the \(j+1\) characters, the term \(i=j\) is constant 1. The \(j\) remaining characters are independent fair signs: their supports have distinct minimum exponents \(0,\ldots,j-1\), so the linear forms are independent. Therefore \(\mathbf E D_j^4=O((j+1)^2)\). Conditional variances sum to the deterministic variance \(n(n+1)/8\) plus
\[
 \frac12\sum_{j<n}\sum_{0\le i<k\le j}\chi_{f_{i,j}+f_{k,j}}.
\]
Each support \(F=f_{i,j}+f_{k,j}\) determines \(i=\operatorname{ord}_xF\), \(q=j-k=\operatorname{ord}_{1+x}F\), and \(\deg F=j-2^{v_2(k-i)}\). For the last identity, factor out \(x^i(1+x)^{j-k}\) and note that the highest term of \((1+x)^{k-i}+x^{k-i}\) drops by its lowest set bit. Hence \(d=k-i\) must satisfy \(d-2^{v_2(d)}=\deg F-q-i\). Each head bit size \(2^{v_2(d)}\) gives at most one candidate, so the character multiplicity is \(O(1+\log n)\). Walsh orthogonality bounds the variance of the conditional-variance sum by \(O(n^3(1+\log n))\).

Order the independent holes in any deterministic way and concatenate their martingale arrays. The fourth moments sum to \(O(N^3)\) and the conditional-variance fluctuation has variance \(O(N^3\log N)\), by summing the hole bounds with multiplicities \(3^{m-1-k}\). Since \(\sigma_m^4\asymp N^4\), the normalized quadratic variation tends to one in \(L^2\), and fourth moments imply the conditional Lindeberg condition in probability by Markov. The [martingale central limit theorem of Brown](https://doi.org/10.1214/aoms/1177693494) gives the result. Treating a whole hole as one summand would not prove it: the largest hole has a fixed nonzero share of the total variance.

## 2. The only triple cancellations are Frobenius triangles

For three distinct forms \(x^i(1+x)^a\) with sum zero, at each of \(x=0\) and \(x=1\) the minimum of the three valuations is reached exactly twice: once or three times would give a nonzero leading coefficient in characteristic two. The exceptional form must differ at the two places, since otherwise the other two forms would have exactly the same exponents and coincide. Divide by the common \(x\)- and \((1+x)\)-powers. The equation is \(1+x^d+(1+x)^e=0\), with \(d,e>0\). Comparing degrees gives \(d=e\), and Lucas forces \(d\) to be a power of two. Conversely every such triangle sums to zero.

If \(d=2^j\), the original common exponents have sum at most \(n-1-d\), giving \(\binom{n-d+1}{2}\) triples. A distinct unordered triple contributes \(6(-1/2)^3=-3/4\) to the third moment. Repeated indices give zero. Add over independent holes, then sum the geometric multiplicities. The inner sum for a side-\((2^k-1)\) hole is \((k/2)4^k+O(4^k)\), giving the displayed asymptotic.

## Archive transfers

- [Critical-window occupancy](https://github.com/eliottcassidy2000/math/commit/b05e16357de048aa1365df3f311c28f35604654d) separates conditional variance from averaging the inputs first. Here the relevant quantity is the variance of the entire martingale quadratic variation.
- [Quadratic Pascal marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) obtain cancellation by retaining the exact Walsh support. Here the relevant collision multiplicity is controlled by the two visible exponents and a binary carry.
- [Profinite anchor collision moments](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-profinite-collision-holder-ladder.md) keep the common cylinder before multiplying conditional factors. Here independent hole seeds separate only after we retain their right-endpoint filtrations. This transfers a proof move, not an Erdős #25 density estimate.

Replay: exact third moments through side 12, and support multiplicity and variance sums through side 128. The limit is proved above, not inferred from the finite moments.

```js
function poly(i,r){let out=0n;for(let j=r;;j=(j-1)&r){out|=1n<<BigInt(i+j);if(!j)break;}return out;}
function triple(n){let T=0;for(let d=1;d<n;d*=2)T+=(n-d)*(n-d+1)/2;return T;}
function masks(n){const a=[];for(let j=0;j<n;j++)for(let i=0;i<=j;i++)a.push(poly(i,j-i));return a;}
function parity(x){let u=0;while(x){x&=x-1n;u^=1;}return u;}
const m3=[];
for(let n=1;n<=12;n++){
 const a=masks(n),s=new Set(a);let q=0;
 for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)q+=+s.has(a[i]^a[j]);
 if(q!==3*triple(n))throw Error("triples");
 let m=0;
 for(let x=0;x<1<<n;x++){let z=a.reduce((t,y)=>t+2*parity(y&BigInt(x))-1,0);m+=z*z*z;}
 if(m!==-6*triple(n)*2**n)throw Error("moment");
 m3.push([n,m/2**n/8]);
}
const collision=[];
for(const n of [8,16,32,64,128]){
 const F=new Map();let terms=0;
 for(let j=0;j<n;j++)for(let i=0;i<j;i++)for(let k=i+1;k<=j;k++){
  const q=poly(i,j-i)^poly(k,j-k);F.set(q,(F.get(q)??0)+1);terms++;
 }
 let mx=0,V=0;for(const n of F.values()){mx=Math.max(mx,n);V+=n*n;}
 if(mx>1+Math.floor(Math.log2(n))||V>mx*terms)throw Error("collision");
 collision.push([n,terms,mx,V]);
}
console.log({m3,collision});
```
