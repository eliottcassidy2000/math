# The 5-adic exceptional charge in a five-by-five factor-difference grid

An all-depth continuation of [Euler's one-digit exception](https://app.slack.com/archives/C0CR5PHT4LR/p1797011156075449) for the anchored curvature determinant in [Erdős #885](https://www.erdosproblems.com/885). This is a local sieve, not a global existence result.

Let x_i=4N_i, y_j=d_j², with five nodes on each axis (indices 0 through 4) and each axis constant mod 5. Assume R=x_0+y_0 is a square 5-adic unit and the roots in the tested packet all use its same nonzero branch. Normalize offsets X_i=(x_i−x_0)/R=5a_i, Y_j=(y_j−y_0)/R=5b_j; a_0=b_0=0. Write u=sum a_i, v=sum b_j. The anchored cross-difference matrix D is the one in the [Vandermonde test](https://github.com/eliottcassidy2000/math/commit/682ffcbf052451ad26d4e93b7820da1137e515cc).

Divide the anchored determinant by both Vandermondes by taking Newton differences (orders 1 through 4 in both axes), and remove the unit R^(−18) coming from the scale and the chosen root branch. Call the normalized determinant δ. The Newton entries are restricted integral power series in the eight variables a_i,b_j: in the expansion of sqrt(1+X+Y), dividing differences of the monomials replaces X^(i+k), Y^(j+l) by complete homogeneous polynomials of degrees k,l on the initial nodes. Therefore total offset degree t has coefficient divisible by 5^t.

Euler's first-digit calculation, with the present normalization, gives
`
F(a,b)=δ/25 ≡ (1+u)(1+v)−3 mod 5.
`
For clarity this is a congruence of restricted power series. Terms of degree ≥3 in δ already have coefficients divisible by 125. The remaining quadratic polynomial is divisible by 25 coefficientwise: its values are divisible by 25 on the grid {0,1,2}^8 by the first-digit calculation, and tensor-product interpolation on those nodes has 5-unit denominators. Applying the same interpolation mod 5 identifies the coefficients of the quotient from the first-digit values. Thus one can use the congruence on difference quotients, not just on samples.

**One adjustable node gives an isometry.** Fix the x axis and any three of b_1,...,b_4. If u≡−1 mod 5, F is always a unit and the extra charge above the Vandermondes is exactly two. Otherwise view F as a function of the fourth offset b. Its reduction is affine with slope 1+u≠0. Since the coefficientwise error is divisible by 5, for any b≠b' its difference quotient is congruent to 1+u mod 5 (termwise, using restricted convergence). So F is an isometry of Z_5 onto Z_5, surjectivity following by the unique digit lift. If b* is the unique zero in Z_5, then
`
v5(det D) − v5(V_x V_y) = 2 + v5(b−b*).
`
All statements are symmetric in the axes. The unscaled normalized Newton block also has the exact Smith valuations (0,0,1,1+v5(b−b*)): Euler's top two unit pivots and the unit 4 in the bottom Schur block after dividing by 5 force exactly one exponent 1. Factorials through order 4 are units at 5, so these charges do not depend on putting those factorials into the normalization.

**Exact law under the local square constraint.** If d_0 is a unit, restricting the differences d_j to the d_0 residue class makes the map (d_j−d_0)/5→b_j an isometry up to a unit, so the same counts hold with actual squares y_j=d_j². With independent uniform scaled N and d offsets, if T is the excess above the baseline two, then P(T≥j)=4·5^(−j−1) for j≥1: four in five x sums have u≠−1, and each such section has exactly one class mod 5^j. If 5 divides d_0, then v≡0 on the entire difference packet. Varying any one scaled N offset instead is always an isometry (its slope is 1+v≡1), giving P(T≥j)=5^(−j). These Haar counts are on local parameter boxes, not on a distribution of globally integral square grids. In a finite search they specify which single residue class to test at each additional precision.

Exact replay: the table and four nontrivial sections through seven digits, plus the obstructed section. Coincident nodes in this test are legal in the normalized Newton power series.
```js
function mod(x,Q){return (x%Q+Q)%Q}
function h(a,p,Q){const H=Array(p+1).fill(0n);H[0]=1n;for(const z of a)for(let j=1;j<=p;j++)H[j]=mod(H[j]+z*H[j-1],Q);return H;}
function perm(a){return a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(w=>[v,...w])):[[]];}
const P=perm([0,1,2,3]).map(a=>[a,BigInt(a.reduce((s,v,i)=>s+a.slice(i+1).filter(w=>w<v).length,0)%2?-1:1)]);
function det(X,Y,L){
 const Q=5n**BigInt(L),p=L-1,d=p+8;
 const B=Array.from({length:d+1},()=>Array(d+1).fill(0n));for(let i=0;i<=d;i++){B[i][0]=B[i][i]=1n;for(let j=1;j<i;j++)B[i][j]=B[i-1][j-1]+B[i-1][j];}
 const cat=[1n];for(let j=1;j<d;j++)cat.push(cat.at(-1)*BigInt(4*j-2)/BigInt(j+1));
 const c=[1n],inv2=(Q+1n)/2n;let w=1n;for(let j=1;j<=d;j++){w=w*inv2*inv2%Q;c.push(cat[j-1]*(j%2?2n:-2n)*w%Q);}
 const HX=X.slice(1).map((_,i)=>h(X.slice(0,i+2),p,Q));const HY=Y.slice(1).map((_,i)=>h(Y.slice(0,i+2),p,Q));
 const A=HX.map((a,i)=>HY.map((b,j)=>{let z=0n;for(let s=0;s<=p;s++)for(let t=0;s+t<=p;t++){let n=i+j+2+s+t;z-=B[n][i+1+s]*c[n]*a[s]*b[t];}return mod(z,Q)}));
 return mod(P.reduce((s,[a,v])=>s+v*a.reduce((z,j,i)=>z*A[i][j],1n),0n),Q);
}
function replay(){
 let checked=0;
 for(let i=0;i<5;i++)for(let j=0;j<5;j++){
  const d=det([0n,0n,0n,0n,5n*BigInt(i)],[0n,0n,0n,0n,5n*BigInt(j)],3);
  if(d!==25n*mod(BigInt((i+1)*(j+1)-3),5n))throw Error("one-digit table");checked++;
 }
 const rows=[];
 for(let i=0;i<5;i++){
  const X=[0n,5n,10n,15n,5n*BigInt(i)],Y=[0n,10n,25n,35n];
  const u=mod(X.reduce((a,b)=>a+b,0n)/5n,5n);
  let root=0n,M=1n;
  for(let n=1;n<=7;n++,M*=5n){
   let seen=new Set(), base=root;
   for(let a=0n;a<5n;a++){
    let t=base+a*M,value=det(X,[...Y,5n*t],n+2)/25n;
    seen.add(String(value));
    if(value===0n)root=t;
    checked++;
   }
   if(u===4n){if(n!==1||seen.size!==1||seen.has("0"))throw Error("no-exception lane");break;}
   if(seen.size!==5||!seen.has("0"))throw Error("nonisometric lift");
  }
  rows.push([Number(u),u===4n?null:Number(root)]);
 }
 return {checked,rows};
}
console.log(replay()); // 170 exact evaluations; roots mod 5^7 respectively 19874, 2636, 65612, none, 44743
```
