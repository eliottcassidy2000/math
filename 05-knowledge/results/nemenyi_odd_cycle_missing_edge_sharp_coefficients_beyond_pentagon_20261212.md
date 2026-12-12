# Exact second-order missing-edge coefficients beyond the pentagon

**Proved for cycle lengths \(m=5,7,9,11,13,15,17,19\).** Suppose a graph on N vertices has a marked homomorphism to the odd cycle \(C_m\), and its edge bipartization number is at least \((1-\epsilon)N^2/m^2\). The sharp missing-edge fraction, relative to the complete blow-up on its specified fibers, is
\[
 \frac{\epsilon}{m}+
 \frac{(m-3)^2}{4m(4m-9)}\,\epsilon^2+O_m(\epsilon^3)
 \quad(N\to\infty\ \hbox{first}).
\]
For example the second coefficient is \(4/133\) at seven and \(1/27\) at nine. The lower construction and the exact optimization reduction below work for **every** odd \(m\ge5\); the displayed coefficients beyond 19 are lower bounds only, with a matching upper bound conjectured. This extends [the pentagon second-order result](https://github.com/eliottcassidy2000/math/commit/37738164676057df41890af491f7e7e16cb67954d0e51ce) and is not a solution to [Erdős #23](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/23.lean).

## Circulant reduction at any fixed odd order

Let \(x_i\) be fiber fractions indexed cyclically. Deleting all edges on any one pair of adjacent fibers makes the graph bipartite, so every such pair contains at least \((1-\epsilon)N^2/m^2\) edges. Thus \(x_ix_{i+1}\ge(1-\epsilon)/m^2\). By AM–GM each adjacent sum is at least \(2\sqrt{1-\epsilon}/m\); pairing all other positions along the even complement path bounds any one \(x_i\) from above by \(1-(m-1)\sqrt{1-\epsilon}/m\), and summing upper bounds on the other fibers also bounds it from below. Therefore write \(x_i=1/m+\epsilon y_i\) with \(y=O_m(1)\), \(\sum_i y_i=0\). The first-order slack is \(a_i=y_i+y_{i+1}+1/m\), with \(\sum a_i=1\) and \(a_i\ge-O_m(\epsilon)\). Projection to the simplex costs \(O_m(\epsilon)\). The second-order optimization over the simplex is \(Q(y)=\sum y_i y_{i+1}\).

Write S for cyclic shift and \(B=(I+S)^{-1}=\frac12\sum_{j=0}^{m-1}(-S)^j\). Then \(y=B(a-\mathbf1/m)\). At a linear coordinate gap \(d=|i-j|\), the entry of \(B^TB\) is \((-1)^d(m-2d)/4\), by comparing the two alternating sign lists across their wrap. Using \(Q=\|a-\mathbf1/m\|^2/2-\|y\|^2\) gives
\[
 4Q=a^TH_m a-\frac1m,\quad
 (H_m)_{ii}=2-m,\quad
 (H_m)_{ij}=(-1)^{d+1}(m-2d)\ (i\ne j).
\]
Here \(H_m\mathbf1=\mathbf1\). The capacity sum is \(1/m+\epsilon^2Q\), and the actual edge fraction is at least \((1-\epsilon)/m\), so maximizing this quadratic gives the upper coefficient exactly. The simplex projection affects the final fraction by only \(O_m(\epsilon^3)\).

## A three-consecutive-slack candidate, and exact certificates

On three consecutive positions put mass
\[
 \left(\frac{m-2}{4m-9},\frac{2m-5}{4m-9},\frac{m-2}{4m-9}\right)
\]
and zero elsewhere. Substitution in the three-square principal block gives \(a^TH_m a=(m-2)/(4m-9)\), hence \(Q=(m-3)^2/[4m(4m-9)]\). The code below certifies this is maximal at each of the stated lengths, and that the only maximizing supports there are these consecutive triples. It uses rational arithmetic reduced to integer Bareiss pivots, not a mesh search. Translation permits restricting to supports containing 0.

For each nonempty support S a maximizer interior to S must satisfy \(H_{m,S} a_S=\lambda\mathbf1,\ \mathbf1^T a_S=1\). The value is \(\lambda\). If the augmented stationarity matrix is singular and has an interior stationary point, its null solution \((v,t)\) has \(H_{m,S}v=t\mathbf1\) and \(\sum v=0\), which forces \(t=0\) by pairing with the stationary point. Slide along v to the boundary, retaining the value. Thus even if singular faces arose, a minimal-support maximizer would be captured by a nonsingular solve. In the certified ranges none of the stationarity matrices tested is singular, so the reported support uniqueness also holds.

## Attainment by simple graphs

For any fixed m and the displayed a, use the corresponding y but choose actual fractions \(1/m+(\epsilon-C_m\epsilon^2)y_i\). For sufficiently large fixed \(C_m\), every adjacent pair capacity is strictly larger than \(\beta=(1-\epsilon)/m^2\), with positive margin at fixed \(\epsilon\). Indeed pairs with strictly positive first-order slack already have margin, and those with zero slack gain \(C_m\epsilon^2/m^2+O_m(\epsilon^3)\). Take constant densities so each adjacent pair has weight \(\beta\). A weighted cut's uncut count is affine in each fiber's split fraction separately, so it has a minimum at a corner. On an odd cycle some edge must remain uncut and exactly one can remain, so its minimum is \(\beta\). Rounding sizes and sampling at pair weights \(\beta+N^{-1/4}\) realizes this lower bound in simple graphs: Hoeffding with a union bound over all cuts gives uniform \(O(N^{3/2})\) discrepancies, smaller than the extra \(N^{7/4}\) in the expected minimum. The missing-edge fraction tends to the required weighted value as \(N\to\infty\), completing the sharpness claims.

## Integer replay

The code also checks m=5 against the original pentagon coefficient. Extending the final list is a finite certificate for more orders, not an all-order proof.

```js

function solve(H,S){
 const n=S.length+1, M=S.map(i=>[...S.map(j=>BigInt(H[i][j])),-1n,0n]);
 M.push([...S.map(()=>1n),0n,1n]);let prev=1n;
 for(let k=0;k<n-1;k++){
  let a=k;while(a<n&&M[a][k]===0n)a++;
  if(a===n)return null;
  if(a!==k)[M[a],M[k]]=[M[k],M[a]];
  const p=M[k][k];
  for(let i=k+1;i<n;i++){
   for(let j=k+1;j<=n;j++)M[i][j]=(p*M[i][j]-M[i][k]*M[k][j])/prev;
   M[i][k]=0n;
  }
  prev=p;
 }
 if(!M[n-1][n-1])return null;
 const den=abs(M[n-1][n-1]), ans=Array(n).fill(0n);
 for(let i=n-1;i>=0;i--){
  let v=den*M[i][n];for(let j=i+1;j<n;j++)v-=M[i][j]*ans[j];
  if(v%M[i][i])throw Error("division");ans[i]=v/M[i][i];
 }
 return [ans,den];
}
const abs=x=>x<0n?-x:x;
const rows=[];
for(const n of [5,7,9,11,13,15,17,19]){
 const H=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?2-n:
   (Math.abs(i-j)%2?1:-1)*(n-2*Math.abs(i-j))));
 let bnum=-100n,bden=1n,positions=[],tested=0,singular=0;
 for(let mask=1;mask<1<<n;mask+=2){
  const S=H.map((_,i)=>i).filter(i=>(mask>>i)&1);
  const z=solve(H,S);tested++;if(!z){singular++;continue;}
  const [v,d]=z;if(v.slice(0,-1).some(x=>x<=0n))continue;
  const k=v.at(-1);
  if(k*bden>bnum*d){bnum=k;bden=d;positions=[];}
  if(k*bden===bnum*d)positions.push(S);
 }
 if(bnum*BigInt(4*n-9)!==bden*BigInt(n-2)||
    JSON.stringify(positions)!==JSON.stringify([[0,1,2],[0,1,n-1],[0,n-2,n-1]]))throw Error(n);
 rows.push([n,tested,singular,positions]);
}
return rows;
```
