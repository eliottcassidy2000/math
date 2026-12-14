# Leaving the augmentation-only branch reaches two digits from the upper bound

The [quarter-turn false lift](https://github.com/eliottcassidy2000/math/blob/945d8143717bc251b118971169e9da7f8b6adfe8/research/nemenyi_rule90_frobenius_precision_exponential_lower_bound_20261214.md) passes 3D/2−h digits on D=2^h rails when only its augmentation fails. That mechanism is [sharp in its own class](https://github.com/eliottcassidy2000/math/blob/65ad354c400395bc34c236e74aea0bf65a7a7ed0/research/ramanujan_rule90_sharp_augmentation_only_clock_precision.md). Allowing errors on other characters, an exact linear correction in the full group ring gets the **same four-tap seed through 3D/2−2 digits** for D=16,32,64,128,256. Thus on these widths the first universally deciding exponent is one of 3D/2−1 and 3D/2, using the existing [3D/2 upper bound](https://github.com/eliottcassidy2000/abstract-structures/blob/073dc802e9459c0e7eac38a8c102933b02f02909/abstract-concepts/rule90-zero-clock-kummer-half-integral-terminal-bound.md). No all-width extrapolation is proved.

For a base specimen U and target r, set t=ceil(r/2). Work in the whole coefficientwise ball U+2^t X, not on a chosen next digit. In σ(U+2^t X)−(U+2^t X)^2, the quadratic remainder is zero modulo 2^r. Thus exactly the finite linear system
`(σ−2 multiplication-by-U)X = −(σ(U)−U²)/2^t mod 2^(r−t)`
decides this ball when the old residual is divisible by 2^t, as it is here. Minimum-valuation elimination retains every linear correction, including mixtures across the conductor blocks. After back substitution the replay verifies by **literal convolution**, independent of the linear expression, that the constructed lift passes exactly the displayed precision and retains four taps.

| D | Augmentation-only base | Corrected passing exponent | Next exponent in its own linear ball |
|---:|---:|---:|---:|
| 8 | 9 | 10 | no lift in that ball (an independent deeper branch passes 11) |
| 16 | 20 | 22 | no lift in that ball |
| 32 | 43 | 46 | no lift in that ball |
| 64 | 90 | 94 | no lift in that ball |
| 128 | 185 | 190 | no lift in that ball |
| 256 | 376 | 382 | no lift in that ball |

The failed last row test concerns only X within the specified ball for its target r. The eight-clock already shows why it cannot be promoted to an exclusion of all lifts of the seed. For larger widths a last extra passing digit, if attainable, has to leave that ball as well as leave the augmentation-only class. This is a cyclic integral-comparison calculation, not a global descent claim.

```js

const v2=x=>{if(x===0n)return Infinity;let j=0;while(x%2n===0n){j++;x/=2n;}return j;};
const mod=(x,M)=>(x%M+M)%M;
function unitInv(a,n){let b=n,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("inv");return mod(x,n);}
function solve(A,b,r){
 const M=1n<<BigInt(r),n=A.length;A=A.map(B=>B.map(x=>mod(x,M)));b=b.map(x=>mod(x,M));const perm=Array.from({length:n},(_,j)=>j);let rank=n;
 for(let t=0;t<n;t++){let w=Infinity,a=-1,s=-1;
  for(let i=t;i<n;i++)for(let j=t;j<n;j++)if(v2(A[i][j])<w){w=v2(A[i][j]);a=i;s=j;}
  if(w===Infinity){if(b.slice(t).some(x=>x!==0n))return null;rank=t;break;}
  [perm[s],perm[t]]=[perm[t],perm[s]];
  for(let i=0;i<n;i++)[A[i][s],A[i][t]]=[A[i][t],A[i][s]];
  [A[a],A[t]]=[A[t],A[a]];[b[a],b[t]]=[b[t],b[a]];
  const d=1n<<BigInt(w);if(b[t]%d)return null;
  const iv=unitInv(A[t][t]/d,M/d);
  for(let i=t+1;i<n;i++){const c=mod(iv*(A[i][t]/d),M/d);
    for(let j=t;j<n;j++)A[i][j]=mod(A[i][j]-c*A[t][j],M);b[i]=mod(b[i]-c*b[t],M);}
 }
 let u=Array(n).fill(0n),ans=u.slice();
 for(let i=rank-1;i>=0;i--){let w=v2(A[i][i]),d=1n<<BigInt(w),z=b[i];for(let j=i+1;j<n;j++)z-=A[i][j]*u[j];if(z%d)throw Error('rhs');u[i]=mod(z/d*unitInv(A[i][i]/d,M/d),M/d);}
 for(let i=0;i<n;i++)ans[perm[i]]=u[i];return ans;
}

function resid(U){const D=U.length,R=U.map(()=>0n);for(let j=0;j<D;j++){R[2*j%D]+=U[j];for(let i=0;i<D;i++)R[(i+j)%D]-=U[i]*U[j];}return R;}
function specimen(h){
 const D=2**h,a=D/8,U=Array(D).fill(0n);
 U[a]++;U[D-a]++;U[D/2+a]--;U[D/2-a]--;
 function E(k,x){for(let j=0;j<2**(h-k);j++)U[j*2**k]+=x/BigInt(2**(h-k));}
 for(let k=0;k<h;k++){let x=1n<<BigInt(3*2**(h-k-1));E(k,x);if(k)E(k-1,-x);}
 return U;
}
function test(h){
 const U=specimen(h),D=U.length,R=resid(U),base=Math.min(...R.map(v2)),A=Array.from({length:D},(_,i)=>U.map((_,j)=>BigInt(+(2*j%D===i))-2n*U[(i-j+D)%D]));
 let res=[];
 for(let r of [3*D/2-2,3*D/2-1]){
  let t=Math.ceil(r/2),q=1n<<BigInt(t);
  let X=solve(A,R.map(x=>-x/q),r-t);
  if(X){
   let V=X.map((x,i)=>U[i]+q*x),d=Math.min(...resid(V).map(v2));
   if(d<r||V.some((x,i)=>(x-U[i])%q))throw Error("wrong correction");
   res.push([r,t,d,V.filter(x=>x&1n).length]);
  }else res.push([r,t,"none in ball"]);
 }
 console.log({D,base,res});
}
for(let h=3;h<=8;h++)test(h);

```
