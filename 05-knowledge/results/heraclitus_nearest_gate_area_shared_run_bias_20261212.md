# Two shared slots predict how far the original tournament was from its gate

[Nemenyi's joint excursion decomposition](https://github.com/eliottcassidy2000/math/commit/cdbef2bf8209d5766eda8a100ec6075b2751ef0d) expresses the limiting scaled gate distance \(A=2D_n/n^{3/2}\) as \(\sum_i P_i^{3/2}E_i\), with iid standard excursion areas \(E_i\) independent of the Poisson–Dirichlet run fractions \(P_i\). [Ramanujan's size-biased rule](https://github.com/eliottcassidy2000/math/commit/ea24a21a281d80be163c53cacdd7786ac29bcfa9) gives beta-distributed relative lengths. An observable connection between these two results is that just asking whether two uniform completion slots are in the same run predicts the original gate distance. In the [archived three-comb average](https://github.com/eliottcassidy2000/math/commit/3399855dc9e1f1ca8d08d36d0be93cd4c066c15a), independent marks turned a physical overlap into a product of masses; here they turn a run into a power of its mass.

Sample \(r\ge1\) slots independently, with replacement, in the completion window, and let \(H_r\) mean all lie in one twisted run. In the limit set \(\mu=\sqrt{\pi/8}=\mathbf E E_i\). Then
\[
 \mathbf E[A\mid H_r]
 =\mu\frac{\Gamma(r)}{\Gamma(r+3/2)}
 \left(\frac{\Gamma(r+1)}{\Gamma(r-1/2)}
             +\frac1{2\sqrt\pi}\right).
\]
In particular \(\Pr(H_2)=1/2\), and
\[
 \mathbf E[A\mid H_2]=\frac65\,\mathbf E[A],\qquad
 \mathbf E[A\mid H_2^c]=\frac45\,\mathbf E[A],\qquad
 \mathbf E[A]=1/\sqrt{2\pi}.
\]
These limits also apply to the corresponding finite conditional expectations, for uniform sources, not for uniform completion classes.

**Derivation.** The first slot picks a size-biased run of fraction \(X\sim\operatorname{Beta}(1/2,1/2)\). The subsequent \(r-1\) slots all land in it with conditional probability \(X^{r-1}\). Thus given success \(X\sim\operatorname{Beta}(r-1/2,1/2)\), and the normalized remaining partition is independent. Its successive size-biased fractions start at the second beta variable of Ramanujan's sequence, so the size selected by one fresh slot from the remainder is \(\operatorname{Beta}(1/2,1)\). In particular the expected sum of the \(3/2\) powers of the remaining *normalized* masses is the expected square root of that selected mass, exactly \(1/2\). Therefore the conditional mean is \(\mu\,\mathbf E[X^{3/2}+(1-X)^{3/2}/2\mid H_r]\). The two beta moments give the formula. For finite sources, the distance divided by \(n^{3/2}\) is bounded by a constant times the maximum absolute simple-walk height divided by \(\sqrt n\). Doob's \(L^2\) bound gives uniform integrability even after restricting to the even-height chart, which has probability \(1/2\). Short-period exceptions also vanish for uniform unmarked sources because their counts are exponentially small and the distance is deterministically \(O(n^2)\). The joint partition limit then gives finite conditional-mean convergence (the collision test can be integrated out as the continuous functional \(\sum_i P_i^r\)).

## Exact finite coefficients

Let \(C(z)\) be the Catalan series, \(U=C-1\) the positive-run inventory, and \(T(z)\) the series for total Dyck height-sum over all paths. Put \(W=T-zC'\), the excess height-sum inventory, and write \(\partial=z\,d/dz\). At bit length \(k\), the marked conditional expectation of \(2D_{2k}\) given \(H_r\) is exactly
\[
 \frac{[z^k]\left(\frac{\partial^r W}{1-U^2}
          +\frac{2U W\,\partial^r U}{(1-U^2)^2}\right)}
 {[z^k]\frac{\partial^r U}{1-U^2}} .
\]
Indeed a source with \(j\) runs is counted by \(2k/j\) times its Catalan composition (with \(j\) odd). One marked collision run contributes weight \(\ell^r/k^r\) and cancels \(j\) by the choice of its index. For the area, if it comes from that run the inventory is \(\partial^r W\); if it comes from a different run the extra \(j-1\) choices differentiate the geometric series in \(U^2\). The common \(2k/k^r\) cancels. The replay checks both total coefficients against 10,922 literal even-chart sources for the first three slot counts.

```js
function replay(){
const C=[1],T=[0];for(let l=1;l<=7;l++){
 C[l]=T[l]=0;for(let r=0;r<l;r++){let s=l-1-r;C[l]+=C[r]*C[s];T[l]+=T[r]*C[s]+C[r]*T[s]+(2*r+1)*C[r]*C[s];}}
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function comp(n,j,f,a=[]){if(!j){if(n===0)f(a);return;}for(let i=1;i<=n-j+1;i++)comp(n-i,j-1,f,[...a,i]);}
let checks=0;
for(let k=1;k<=7;k++){
 const literal=Array.from({length:3},()=>[0,0]);
 for(let s=0;s<1<<(2*k);s++)if(!((pop(s)-k)&1)){
  let u=k-pop(s),area=0,b=[];
  for(let j=0;j<k;j++){
   u+=2*(s>>(2*j)&1)-1;area+=Math.abs(u);b.push(u>0?1:0);
   u+=2*(s>>(2*j+1)&1)-1;area+=Math.abs(u);
  }
  const ext=[...b,...b.map(x=>1-x)];let i=0;
  while(ext[i]===(i?ext[i-1]:1-b[k-1]))i++;
  const L=[];for(let h=i;h<i+k;h++){if(h===i||ext[h]!==ext[h-1])L.push(1);else L[L.length-1]++;}
  for(let r=1;r<=3;r++){let p=L.reduce((v,l)=>v+l**r,0);literal[r-1][0]+=p;literal[r-1][1]+=p*(area-k);}checks++;
 }
 const expected=Array.from({length:3},()=>[0,0]);
 for(let j=1;j<=k;j+=2)comp(k,j,L=>{
  const weight=2*k/j*L.reduce((v,l)=>v*C[l],1);
  const ex=L.reduce((v,l)=>v+T[l]/C[l]-l,0);
  for(let r=1;r<=3;r++){let p=L.reduce((v,l)=>v+l**r,0);expected[r-1][0]+=p*weight;expected[r-1][1]+=p*weight*ex;}
 });
 if(literal.flat().some((v,i)=>Math.abs(v-expected.flat()[i])>1e-6))throw Error([k,literal,expected]);
}
return checks;
}
console.log(replay());
```
