# A 362-slot disjoint placement for the sharp 142-mark sixth-moment library

The independently obtained [142-mark certificate](https://github.com/eliottcassidy2000/math/blob/05f2eb31cb84d095b6de7143ce1d3032941642fc/research/weil-prouhet-degree-six-sharp-142-marks.md) and [Riemann's proof](https://github.com/eliottcassidy2000/math/blob/2cf3c73f7099eb85245e7375d1e889fd118c723d/research/riemann-prouhet-sharp-sixth-moment-142-mark-library.md) leave a separate layout question. The latter gives a 380-slot shared window. The following is a 362-slot **disjoint writable** construction, not a lower bound on the best width. It does not require separating the small and large supports into two blocks.

Use the same fourteen-mark Gloden switch of trimmed span 102 and place its first mark at slot 259. Take the large switch with steps 1,23,31,41,47,103,107 and first mark at zero. Its distinct subset sums fill 128 slots with span 353. In the intersection of their bounding intervals, none of the small switch's active sites is a large subset sum. The last small mark is at 361. Reflection gives the alternative placement, but no claim of uniqueness among all layouts is made.

The remaining degree-24 factor of the divided small switch has absolute resultants with the geometric sums for prime steps 23,31,41,47,103,107 equal to the squares of 1,61,409,563,7454933,166295119, respectively. Apart from 1 these are prime, certified by division, and each is −1 modulo its step. So as before there are no rational roots at candidate common primes, despite the nonunit norms. A shift of the small switch contributes only a radix power, and the large switch has unit constant term. This proves universal gcd and simultaneous writability, not a prime-density estimate.

```js
function div(a,b){let c=a.slice(),D=c.length-b.length;if(D<0)return null;let q=Array(D+1).fill(0n);for(let i=D;i>=0;i--){if(c[i+b.length-1]%b.at(-1))return null;q[i]=c[i+b.length-1]/b.at(-1);if(q[i])for(let j=0;j<b.length;j++)c[i+j]-=q[i]*b[j];}return c.some(x=>x!==0n)?null:q;}
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a)}
function poly(A){let m=Math.max(...A.map(Math.abs)),p=Array(2*m+1).fill(0n);for(let i of A){p[m+i]++;p[m-i]--;}if(p.filter(Boolean).length!==14||p.some(x=>x>1n||x< -1n))return null;for(let j=0;j<7;j++){p=div(p,[-1n,1n]);if(!p)return null;}return p;}
function gl(f,k){return [-(f*f-k*f+k*k)*(-3*k*f*f+k**3+f**3),-(k-f)*(f+k)*(f*f-3*k*f+k*k)*f,(-f+2*k)*(-f*f-k*f+k*k)*k*f,(k-f)*(k-2*f)*(-f*f+k*f+k*k)*k,(k-f)*(f**4-2*k*f**3-k*k*f*f+k**4),-(k**4-2*f*k**3-k*k*f*f+4*k*f**3-f**4)*k,-(k**4-5*k*k*f*f+4*k*f**3-f**4)*f]}
const phi=[null];for(let n=1;n<=350;n++){let a=Array(n+1).fill(0n);a[0]=-1n;a[n]=1n;for(let d=1;d<n;d++)if(n%d===0)a=div(a,phi[d]);phi.push(a);}
function factor(p){let fac=[];for(let n=1;n<phi.length;n++)for(;;){if(p.length<phi[n].length)break;const q=div(p,phi[n]);if(!q)break;p=q;fac.push(n);}return [fac,p]}
const A=[-51,-33,-24,7,13,38,50];
const R0=poly(A), Z=factor(R0);if(Z[0].join()!=="2,3,4,5,7,11,13,17,19")throw "cyclotomic list";
const Qn=Z[1].map(Number);const Q=Qn.map(x=>BigInt(-x));const d=Q.length-1;
const mulX=a=>{let u=a.at(-1);return Array.from({length:d},(_,i)=>(a[i-1]??0n)-u*Q[i]);}
function det(B){let M=B.map(x=>x.slice()),s=1n,prev=1n;for(let k=0;k<M.length-1;k++){if(!M[k][k]){let i=k+1;while(i<M.length&&!M[i][k])i++;if(i===M.length)return 0n;[M[k],M[i]]=[M[i],M[k]];s=-s}const p=M[k][k];for(let i=k+1;i<M.length;i++){for(let j=k+1;j<M.length;j++){let z=M[i][j]*p-M[i][k]*M[k][j];if(z%prev)throw k;M[i][j]=z/prev}M[i][k]=0n}prev=p;}return s*M.at(-1).at(-1);}
function resultant(n){let a=Array(d).fill(0n);a[0]=1n;let u=Array(d).fill(0n);for(let i=0;i<n;i++){u=u.map((x,j)=>x+a[j]);a=mulX(a);}const M=[];for(let i=0;i<d;i++){M.push(u);u=mulX(u);}const D=det(M);return D<0n?-D:D;}

const S=[1,23,31,41,47,103,107];
let T=[0];for(const s of S)T=T.concat(T.map(t=>t+s));
if(T.length!==128||new Set(T).size!==128||Math.max(...T)!==353)throw "large switch";
for(let e=0;e<=6;e++){
 const B=A.map(a=>-a),p=(R)=>R.reduce((s,x)=>s+BigInt(x+51)**BigInt(e),0n);
 if(p(A)!==p(B))throw "moments";
}
const norms=[1n,61n,409n,563n,7454933n,166295119n], Fs=[[],[61],[409],[563],[7454933],[166295119]];
function trial(p){if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true}
for(let i=1;i<S.length;i++){
 const n=S[i],f=Fs[i-1],v=norms[i-1];if(!trial(n)||!f.every(p=>trial(p)&&p!==n&&p%n!==1)||f.reduce((s,p)=>s*BigInt(p),1n)!==v||resultant(n)!==v*v)throw [n,"norm"];
}
const A2=[...A,...A.map(x=>-x)].map(x=>x+51+259);if(A2.some(x=>T.includes(x))||Math.max(...T,...A2)!==361)throw "placement";
```
