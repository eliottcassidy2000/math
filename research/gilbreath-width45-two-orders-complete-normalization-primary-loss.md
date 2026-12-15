# The two width-45 handoffs have different denominator losses

The independent [integral comparison](https://github.com/eliottcassidy2000/math/blob/2415374772b51de5793836254b1202412f84ecce/research/gilbreath-width45-integral-smith-petersen-rail-obstructions.md) correctly removes the proper margins by integer differences. This note verifies saturation at the two possible width-45 bottlenecks and gives the **complete prime-power loss in the alternative, denominator-cleared centered chart**. This loss is not intrinsic torsion of the cut.

On one axis let d=p−1 and e=p−2. Write D_i=f_i−f_last in the e difference coordinates and C_i=d f_i−∑f_j in the e kept centered coordinates. Then
```
C=(d I_e−J_e)D.
```
The local coordinate change has determinant d^(e−1), since d−e=1. Over a flattening this acts as a tensor of such matrices on each side of the integer difference matrix. Consequently primes other than 2,3,5 cannot cause extra denominator-clearing ranks on this six-prime wheel. This is where the small-prime list comes from; it is not an Ogg-prime characterization.

The integer difference matrices for the splits {7,11}, {5,13} and {5,17} have all nonzero Smith factors 1. The replay below independently certifies this without factoring large determinants: two square integer combinations of columns have relatively prime determinants in each rank-45 case; five suffice for the rank-33 control. A common divisor of all maximal minors must divide every such combined determinant.

For the scaled centered matrices the complete local Smith valuation multisets (superscripts count multiplicities) are:

| split | 2-primary exponents | 3-primary exponents | 5-primary exponents |
|---|---|---|---|
| {7,11}, width 45 | 0¹, 3¹¹, 4¹, 5¹, 6³¹ | 0⁹, 1³⁶ | 0⁵, 1⁴⁰ |
| {5,13}, width 33 | 0¹, 3¹¹, 4¹, 5¹, 6¹⁹ | 0³, 1³⁰ | 0³³ |
| {5,17}, width 45 | 0¹, 3², 5⁹, 6⁵, 7¹, 8²⁷ | 0⁹, 1³⁶ | 0⁴⁵ |

Thus the {5,17} bottleneck keeps all 45 directions even at the first raw fifth digit, while {7,11} keeps only five; but {5,17} needs two more binary digits to lift every raw direction. Their full comparison indices are respectively 2^304·3^36 and 2^228·3^36·5^40. The intrinsic width is still 45 either way and there is no such torsion in the saturated read. The exact **index-four** comparison with the oriented Petersen reflection is a separate lattice problem; see [the signed equivariance index](https://github.com/eliottcassidy2000/math/blob/f84ef4ecc895e7c0667808a7493a7a4d759132de/research/gilbreath-width45-oriented-switch-minimum-integral-index.md). Neither rank nor saturation repairs a mismatch between local square-root signs on a rail.

The p-local replay uses residues modulo p^k and always chooses a pivot of least valuation, so its unit part is invertible and all row multipliers are integral. Once the pivot column has been cleared, column clearing leaves the trailing block unchanged. All pivots appear strictly below k, certifying the exponents without needing an infinite p-adic expansion.

```js
const ps=[3,5,7,11,13,17], W=255255, N=92160, P=65521;
const d=ps.map(p=>p-1), e=ps.map(p=>p-2), a=new Int32Array(N);
function vals(mask,kind){
 let a=new Int32Array(N);
 for(let u=0;u<W;u++){let k=0;for(const p of ps){let r=u%p;if(!r){k=-1;break;}k=k*(p-1)+r-1;}if(k>=0)a[k]=+((u-5141+W)%W>=127627);}
 let st=N;
 for(const b of d){st/=b;for(let i=0;i<N;i+=st*b)for(let j=0;j<st;j++){
  if(kind==='D'){let v=a[i+j+(b-1)*st];for(let l=0;l<b-1;l++)a[i+j+l*st]-=v;}
  else{let v=0;for(let l=0;l<b;l++)v+=a[i+j+l*st];for(let l=0;l<b;l++)a[i+j+l*st]=b*a[i+j+l*st]-v;}
 }}
 const nr=e.reduce((s,t,i)=>mask>>i&1?s*t:s,1),nc=22275/nr;let M=Array.from({length:nr},()=>Array(nc).fill(0));
 for(let j=0;j<N;j++){let k=j,x=0,y=0,r=1,s=1,ok=true;for(let i=5;i>=0;i--){const v=k%d[i];k=(k-v)/d[i];if(v>=e[i]){ok=false;break;}if(mask>>i&1){x+=r*v;r*=e[i];}else{y+=s*v;s*=e[i];}}if(ok)M[x][y]=a[j];}
 return M;
}
function modrank(A,p){A=A.map(row=>row.map(x=>((x%p)+p)%p));const inv=x=>{for(let a=1;a<p;a++)if(a*x%p===1)return a;};let n=0;for(let j=0;j<A[0].length&&n<A.length;j++){let i=n;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;[A[i],A[n]]=[A[n],A[i]];let u=inv(A[n][j]);for(let k=n+1;k<A.length;k++)if(A[k][j]){let v=A[k][j]*u%p;for(let l=j;l<A[0].length;l++)A[k][l]=(A[k][l]-v*A[n][l]%p+p)%p;}n++;}return n;}
function det(A){A=A.map(r=>r.map(BigInt));let s=1n,d=1n,n=A.length;for(let i=0;i<n-1;i++){
 if(!A[i][i]){let j=i+1;while(j<n&&!A[j][i])j++;if(j===n)return 0n;[A[i],A[j]]=[A[j],A[i]];s=-s;}
 const p=A[i][i];for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)A[j][k]=(p*A[j][k]-A[j][i]*A[i][k])/d;
 for(let j=i+1;j<n;j++)A[j][i]=0n;d=p;}return s*A[n-1][n-1];}
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
function minorWitness(A){
 let nd=A.length,nc=A[0].length,state=917055,g=0n,ds=[];
 function rng(){state^=state<<13;state^=state>>>17;state^=state<<5;return state>>>0;}
 for(let k=0;k<20&&g!==1n;k++){
  const B=Array.from({length:nd},()=>Array(nd).fill(0));
  for(let j=0;j<nd;j++)for(let l=0;l<nc;l++){
   const x=(rng()%5)-2;
   if(x)for(let i=0;i<nd;i++)B[i][j]+=x*A[i][l];
  }
  const d=det(B);g=gcd(g,d);ds.push(String(d));
 }
 return [String(g),ds];
}

function vp(a,p,k){if(a===0n)return k;let n=0;while(a%p===0n){a/=p;n++;}return n;}
function local(A,p,k){p=BigInt(p);const M=p**BigInt(k),mod=x=>(x%M+M)%M;
 A=A.map(row=>row.map(x=>mod(BigInt(x))));let R=A.length,C=A[0].length,w=[];
 const inverse=x=>{let a=M,b=x,y=0n,z=1n;while(b){let t=a/b;[a,b]=[b,a-t*b];[y,z]=[z,y-t*z];}if(a!==1n)throw Error("unit");return mod(y);};
 for(let j=0;j<R;j++){
  let u=-1,v=-1,m=k;
  out:for(let i=j;i<R;i++)for(let l=j;l<C;l++){let a=vp(A[i][l],p,k);if(a<m){m=a;u=i;v=l;if(m===0)break out;}}
  if(u<0)throw Error("raise precision");
  [A[j],A[u]]=[A[u],A[j]];for(let i=j;i<R;i++)[A[i][j],A[i][v]]=[A[i][v],A[i][j]];
  const pp=p**BigInt(m), inv=inverse(A[j][j]/pp);w.push(m);
  for(let i=j+1;i<R;i++)if(A[i][j]){const z=mod(A[i][j]/pp*inv);for(let l=j;l<C;l++)A[i][l]=mod(A[i][l]-z*A[j][l]);}
 }
 return w.reduce((a,k)=>(a[k]=(a[k]??0)+1,a),{});
}
for(const m of [12,18,34]){
 const [g,w]=minorWitness(vals(m,'D'));
 if(g!=="1")throw Error("not saturated");
 console.log({m,minorWitnesses:w.length,scaled:[[2,14],[3,8],[5,6]].map(([p,k])=>[p,local(vals(m,'P'),p,k)])});
}
```
