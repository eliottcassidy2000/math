# Exact 2-adic valuation of the square-root curvature determinant

The entrywise popcount charge in [Euler's dyadic estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797010190569619) misses an additional determinant-level divisibility. At order four this improves the lower bound to an **exact valuation**, already for nodes constant modulo eight on each axis. The key is a second alternant, now on Taylor *indices* rather than spatial nodes. The [archived Lucas-carry Wronskians](https://github.com/eliottcassidy2000/math/commit/cea096cffb996cc8277011da0daea5bbb14f6755) motivate keeping the whole minor through the Newton transform.

## Exact formula

With the [curvature-grid notation](https://github.com/eliottcassidy2000/math/commit/682ffcbf052451ad26d4e93b7820da1137e515cc), take distinct \(x_0,\ldots,x_k\) and \(y_0,\ldots,y_k\) on each axis, each axis fixed modulo \(2^{L+2}\), \(L\ge1\). Suppose all observed square roots lie in one odd residue class modulo four, or evaluate instead on that common branch in \(\mathbb Z_2\). Set
\[
 e_k=\binom{k}{2}+\sum_{j=1}^{k-1}v_2(j!)+2\sum_{i=1}^k\operatorname{popcount}(i).
\]
If the \(k\) smallest values of \(Lr+\operatorname{popcount}(r)\), indexed by positive \(r\), occur strictly as a group at \(r=1,\ldots,k\), then
\[
 v_2(\det D)=v_2(V_xV_y)-2k(k+1)+e_k .
\]
The criterion holds for all \(k\ge1\) with \(L\ge1+\lfloor\log_2 k\rfloor\), and for \(k=4\) already at \(L=1\): the first four weights are \(2,3,5,5\), and later weights exceed 5. At \(k=4\), \(e_4=18\), so the exact answer is \(v_2(V_xV_y)-22\). The earlier entrywise bound gave \(v_2(V_xV_y)-30\).

In the integral five-by-five grid on a common odd branch this yields \(v_2(\det D)\ge48\): each axis has ten differences divisible by eight, and after dividing out the three bits per difference its integer Vandermonde has five more compulsory bits. Combining with the [sharp Gamma and Fekete bound](https://github.com/eliottcassidy2000/math/blob/5e10e42edbf6c267492b54abe7245025b962df2b/05-knowledge/results/fermat_erdos885_sharp_curvature_determinant_fekete_20261211.md) gives the necessary span product \(>373.389\,R^{9/5}\), with sharper exclusions using actual node spacings. This applies to the common-branch box only; it does not rule out arbitrary grids.

## Proof

Scale \(X_i=(x_i-x_0)/4\), \(Y_j=(y_j-y_0)/4\). Their entries are multiples of \(2^L\). Write \(R=x_0+y_0\), an odd unit, and \(q_0\) for its branch root. On this box each root is \(q_0(1+4(X+Y)/R)^{1/2}\) on the common odd branch. Its mixed coefficient at \(r,s\ge1\), apart from the unit factors \(q_0R^{-r-s}(-1)^{r+s-1}\), is
\[
 C_{rs}= \frac{2^{r+s}(2r+2s-3)!!}{r!s!}.
\]
Removing \(\operatorname{popcount}(r)\) and \(\operatorname{popcount}(s)\) powers of two from row and column respectively, and removing row/column units, leaves the odd moment matrix \(M_{rs}=(2r+2s-3)!!\).

Every \(k\times k\) minor of \(M\) is divisible by \(2^{B_k}\), where \(B_k=\binom{k}{2}+\sum_{j=1}^{k-1}v_2(j!)\). Indeed remove the odd factor \((2r-1)!!\) from each selected row; the entry at column \(s\) is a monic polynomial in \(2r\) of degree \(s-1\). Its alternating determinant is divisible over the integer polynomial ring by the Vandermonde in the \(2r\)'s. For integer indices \(r_i\), the additional factor \(\prod_{j=1}^{k-1}j!\) divides the Vandermonde in the \(r_i\)'s, by expressing their power evaluation determinant in the basis of binomial coefficients. For the successive indices \(r,s=1,\ldots,k\) both statements are exact for valuations: the monic column degrees are successive and the consecutive integer Vandermonde is exactly the factorial product. The same integer Vandermonde argument applies to the scaled spatial nodes.

The curvature matrix cancels pure terms, so apply Cauchy–Binet twice to its positive-order Taylor sum. For an increasing index tuple \(r_1,\ldots,r_k\), divide \(\det[X_i^{r_j}]_{i,j=1}^k\) by \(V_X\) (including \(X_0=0\)). The quotient is an integral homogeneous polynomial of degree \(\sum r_j-k(k+1)/2\): first remove one \(X_i\) in each row, then divide the alternating determinant by the Vandermonde on indices \(1,\ldots,k\). The same holds on the \(Y\) side. In the term indexed by tuples \(r,s\), the resulting normalized valuation is at least
\[
 B_k +\sum_j\big(\operatorname{popcount}(r_j)+L(r_j-j)\big)
     +\sum_j\big(\operatorname{popcount}(s_j)+L(s_j-j)\big).
\]
For \(r_j=s_j=j\) both polynomial quotients are one and the bound is exact. The assumed weight separation means every other tuple pair is strictly higher. Terms converge after division by \(V_X V_Y\), since their valuation bound tends to infinity as indices do. Therefore the normalized determinant has valuation exactly \(e_k\). Undoing the scaling subtracts \(2k(k+1)\) powers of two, as there are \(k(k+1)\) pairwise differences across both axes. The sufficient logarithmic depth follows because inside the first \(k\) the weight is at most \(Lk+1+\lfloor\log_2 k\rfloor\), and afterward it is at least \(L(k+1)+1\).

For the span constant, use \(K_4=175/2^{22}\) and the maximum unit-span Vandermonde \(F=r^3(1-r^2)^2/256\), \(r=\sqrt{3/7}\), from the cited sharp real bound. The inequality is \(2^{48}< K_4F^2(\operatorname{span}(x)\operatorname{span}(y))^{10}R^{-18}\), giving the stated value. Neither sharpness of the branch valuation in \(\mathbb Z_2\) nor sharpness of the confluent real constant asserts that an integer grid achieves both.

## Independent exact replay

The replay computes the root on the indicated branch bit by bit, applies integer Bareiss elimination to the resulting residue representatives, and checks 280 tables of orders one through seven. The lowest order-four determinant valuation seen is 48.

```js
console.log((()=>{
function v(x){if(!x)throw Error("zero");let t=0;while((x&1n)===0n){x>>=1n;t++;}return t;}
function pop(r){return r.toString(2).replaceAll("0","").length;}
function root(a,p){
 if((a&7n)!==1n)throw Error("no branch");
 let u=1n;
 for(let b=3n;b<=BigInt(p);b++)if(((u*u-a)>>b)&1n)u+=1n<<(b-1n);
 return u;
}
function det(A){
 A=A.map(a=>[...a]);let n=A.length,z=1n,sgn=1n;
 for(let i=0;i<n-1;i++){
  if(!A[i][i]){
   let j=i+1;while(j<n&&!A[j][i])j++;
   if(j===n)return 0n;
   [A[i],A[j]]=[A[j],A[i]];sgn=-sgn;
  }
  const p=A[i][i];
  for(let j=i+1;j<n;j++)for(let l=i+1;l<n;l++){
   const x=p*A[j][l]-A[j][i]*A[i][l];
   if(x%z)throw Error("division");
   A[j][l]=x/z;
  }
  z=p;
 }
 return sgn*A[n-1][n-1];
}
const vand=X=>X.reduce((z,x,i)=>z+X.slice(0,i).reduce((s,y)=>s+v(x-y),0),0);
let seed=100983n;
function rand(n){seed=(1664525n*seed+1013904223n)&0xffffffffn;return seed%BigInt(n);}
let tests=0,min4=Infinity;
for(let k=1;k<=7;k++)for(let t=0;t<40;t++){
 const L=[0,1,1,2,1,1,1,3][k], p=400;
 function grid(){
  let a=[0n];
  for(let i=1;i<=k;i++)a.push(a.at(-1)+1n+(t?rand(40):0n));
  return a.map(x=>x<<(BigInt(L)+2n));
 }
 const X=grid(),Y=grid(),R=(2n*rand(100)+1n)**2n;
 const Q=X.map(x=>Y.map(y=>root(R+x+y,p)));
 const D=X.slice(1).map((_,i)=>Y.slice(1).map((_,j)=>Q[i+1][0]+Q[0][j+1]-Q[i+1][j+1]-Q[0][0]));
 const B=k*(k-1)/2+Array.from({length:k-1},(_,i)=>{const j=i+1;return j-pop(j);}).reduce((a,b)=>a+b,0);
 const E=B+2*Array.from({length:k},(_,i)=>pop(i+1)).reduce((a,b)=>a+b,0);
 const exp=vand(X)+vand(Y)-2*k*(k+1)+E;
 if(exp>=p||v(det(D))!==exp)throw Error("valuation mismatch");
 if(k===4)min4=Math.min(min4,exp);
 tests++;
}
return {tests,min4};
})());
```
