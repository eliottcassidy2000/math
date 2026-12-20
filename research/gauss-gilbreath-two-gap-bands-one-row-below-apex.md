# Exact two-gap bands one row below the full Gilbreath apex

Freeze the actual prime half-gap ancestry through 80,420,113, then append two synthetic half-gaps u and v. At depth **4,692,519**, one row below the apex of that tape, for **every u ≥ 2,345,741** there are exactly **1,376,364,148,547** positive v giving rightmost output 1. They form **2,346,260** disjoint parity bands. The u threshold is sufficient, not claimed minimal. Neither synthetic endpoint is assumed prime. The result is an exact fiber census on a fixed ancestry, not a bound uniform over the primes.

The [row-129 alternating-suffix law](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-gilbreath-row129-band-radii-alternating-diagonal.md) extends to this depth by computing the earlier diagonal once with [Littlewood’s finite collar and Pascal XOR method](https://github.com/eliottcassidy2000/math/blob/244cd4cf245798f332b82dad9e79a56f99f75536/research/littlewood-gilbreath-row129-witness-full-apex-ramp-pascal.md) and reducing the potentially quadratic reverse-branch check to linear size. Let m=4,692,518, let B be the old diagonal, and let S_i=sum_{j<i} B_j and A_i=sum_{j≤i} S_j. For even i between 0 and m, the description is
```
center = (i+1)u - A_i
radius = R_i = 1 + B_(i+1) + B_(i+3) + ... + B_(m-1).
```
The interval is taken in steps of two from center minus radius to center plus radius. The count is the sum of all R_i+1. The finite ledger has max B_i=6, S_m=2,345,738, and R_0=1,173,054.

## No missed branches, no merged bands

The replay verifies the interval condition B_(i-1)≤R_i+1 for every even i>0. Exactly as in the row-129 source, reverse pairs then keep the slope-zero register a parity interval, and emit the slope-one interval at even i. A propagating higher-slope branch must not reflect into the other side. For slope l=k-i≥2, its lower endpoint exceeds C_i=u-S_i precisely when
```
u > (sum_{j=i+1}^k S_j + R_k - S_i)/(l-1).
```
For l=2 the right side is S_k+B_(k-2)+R_k, checked for every even k. For l≥3, the numerator equals sum_{j=i+2}^k S_j+B_i+R_k. Thus it suffices to compare against S_k+R_k whenever B_i≤(l-2)R_k. Since R_k≥1, only l≤max B+1 can escape this shortcut; the replay checks those finitely many lengths per k. All reverse branches are therefore covered by a linear-time ledger check, besides the initial fixed-width collar and the Pascal transform.

Positivity follows from u>S_i+R_i. Separation between even k-2 and k follows from 2u>S_(k-1)+S_k+R_(k-2)+R_k. Both need only 2,345,740; branch exclusion needs 2,345,741. These checks apply to every larger u, so no extrapolation from sampled u is involved.

```js
const run=()=>{const p0=80420113,D=174,M=p0,S=new Uint8Array((M>>1)+1);S[0]=1;
for(let p=3;p*p<=M;p+=2)if(!S[p>>1])
  for(let n=p*p;n<=M;n+=2*p)S[n>>1]=1;
let g=new Uint8Array(4800000),N=0,last=3;
for(let p=5;p<=M;p+=2)if(!S[p>>1]){
 let h=(p-last)/2;if(h>255)throw Error(h);g[N++]=h;last=p;
}
if(N!==4692519||last!==p0)throw Error("endpoint");
let L=[],q=N;
for(let d=0;d<D;d++){
 L.push(g[q-1]);for(let i=0;i<q-1;i++)g[i]=Math.abs(g[i]-g[i+1]);q--;
}
if(L.slice(16).some(x=>x>1)||g.subarray(0,q).some(x=>x>1))throw Error("binary left side");

let a=g.subarray(0,q);a.reverse();
for(let k=1;k<q;k*=2)for(let j=k;j<q;j+=k*2)
 for(let i=j;i<Math.min(j+k,q);i++)a[i]^=a[i-k];
const Drow=N,m=Drow-1,B=i=>i<D?L[i]:a[i-D];
const S2=new Int32Array(m+1),R=new Int32Array(m+1);
let maxB=0;for(let i=0;i<m;i++){S2[i+1]=S2[i]+B(i);maxB=Math.max(maxB,B(i));}
let sum=0n, weighted=0n,rad=1;
for(let i=m;i>=0;i-=2){R[i]=rad;if(i){let b=B(i-1);if(b>rad+1)throw Error("hole "+i);rad+=b;weighted+=BigInt(i/2)*BigInt(b);}sum+=BigInt(R[i]+1);}
let Ubranch=1,Usep=1,Upos=1,branchArg=null,sepArg=null,posArg=null;
for(let k=0;k<=m;k+=2){
 const p=S2[k]+R[k]+1;if(p>Upos){Upos=p;posArg=k;}
 if(k<2)continue;
 let t=S2[k]+B(k-2)+R[k]+1;
 if(t>Ubranch){Ubranch=t;branchArg=[k-2,k];}
 t=Math.floor((S2[k-1]+S2[k]+R[k-2]+R[k])/2)+1;
 if(t>Usep){Usep=t;sepArg=k;}
 for(let l=3;l<=Math.min(k,maxB+1);l++){
  let i=k-l;if(B(i)<=(l-2)*R[k])continue;
  let A=0;for(let j=i+1;j<=k;j++)A+=S2[j];
  t=Math.floor((A+R[k]-S2[i])/(l-1))+1;
  if(t>Ubranch){Ubranch=t;branchArg=[i,k];}
 }
}
return {N,Drow,m,maxB,sum:String(sum),weighted:String(weighted),bands:m/2+1,Ubranch,Usep,Upos,branchArg,sepArg,posArg,R0:R[0],Smax:S2[m]};
};
if(JSON.stringify(run())!=="{\"N\":4692519,\"Drow\":4692519,\"m\":4692518,\"maxB\":6,\"sum\":\"1376364148547\",\"weighted\":\"1376359456027\",\"bands\":2346260,\"Ubranch\":2345741,\"Usep\":2345740,\"Upos\":2345740,\"branchArg\":[4692516,4692518],\"sepArg\":4692518,\"posArg\":4692518,\"R0\":1173054,\"Smax\":2345738}")throw Error("two-gap ledger");
```
