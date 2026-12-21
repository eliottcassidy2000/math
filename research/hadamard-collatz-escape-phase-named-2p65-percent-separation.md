# Two named phases differ by more than 2.65% in the Collatz escape coefficient

The [stationary entrance asymptotic](https://github.com/eliottcassidy2000/math/blob/c9c88529439005e8a1b075b4648099c8928de08d/research/hadamard-collatz-small-wall-leading-stationary-entrance-asymptotic.md) gives the dyadic escape profile A(u)=F(u)/(2u). The values at two **named phases** satisfy
```
0.14528095 < A(3/8) < 0.14538460,
0.14141281 < A(1/4) < 0.14151763,
A(3/8)/A(1/4) > 1.0265.
```
This strengthens the [phase-independent 1.2% separation](https://github.com/eliottcassidy2000/abstract-structures/blob/c43f4d7f105b15d727fab210375e10086270105c/abstract-concepts/collatz-dyadic-escape-profile-quantified-oscillation.md); it does not claim that either named phase is the global extremum. The proof uses directed rounding and conservation of probability mass, not empirical sampling or assumed equilibration.

## Finite-time comparison with stationarity

Let X have the stationary affine law for the fair maps x/2 and (3x+1)/2. Its square-root moment is less than 11 by the backward series and concavity: at each step the drift multiplier is (1+√3)/(2√2)<.966 and the added square-root term is 1/(2√2)<.354. Thus P(X>2^32)≤11/65536.

Start a lower copy at zero and round each bit's output downward to a dyadic grid, capping at its highest state. Start a separate upper copy at 2^32 and round each output upward, going to an absorbing +∞ if it exceeds the grid. All transitions are monotone and use exact binary rationals. Couple either copy to X with the same bits. At every finite depth T, F(u) is at most the lower copy's CDF at u, and at least (1−11/65536) times the upper copy's CDF at u. The factor is multiplicative because the event that the stationary initial state is at most 2^32 is independent of the future bits. No mixing-rate estimate is needed, and hitting the cap cannot manufacture a lower bound on F.

## Exact mass ledger

Use 4,096 marks per octave from 2^-18 through 2^54, plus zero and an overflow register. Start each copy with mass 2^50. Each step sends floor(w/2) integer mass along each arrow. Missing bits of mass are never silently reassigned. They contribute nothing for a CDF lower bound, and all of them are restored in a CDF upper bound. Every stored mass and partial sum is an exact integer no larger than 2^50. T=850 suffices. At u=3/4 and 1 respectively the replay gives
```
u       upper-copy stored CDF mass        lower-copy stored CDF mass
3/4              245398907576804                    245532685225535
1                318486805762487                    318669288962042
```
The lower copy dropped 66,608,052 units in total. By the dyadic identity F(v)=F(2v)/2 for v<1/2 (also at 1/2 since X>0), these two tests give the stated A(3/8) and A(1/4). The exact quotient lower bound is 64319053675880328400 / 62652944659925041152 > 1.0265.

```js

const D=4096,Klo=-18,Khi=54,scale=1n<<BigInt(-Klo+12),cap=scale<<BigInt(Khi),V=[0n];
for(let k=Klo;k<=Khi;k++)for(let j=D;j<2*D;j++){let x=BigInt(j)<<BigInt(k-Klo);if(x<=cap)V.push(x);}
const N=V.length,top=N;
function idx(n,d,up){let l=-1,r=N;while(l+1<r){const m=(l+r)>>1;if(d*V[m]<=n)l=m;else r=m;}return !up||d*V[l]===n?l:r;}
const LE=new Int32Array(N),LO=LE.slice(),UE=LE.slice(),UO=LE.slice();
for(let i=0;i<N;i++){const x=V[i];LE[i]=idx(x,2n,false);LO[i]=idx(3n*x+scale,2n,false);UE[i]=idx(x,2n,true);UO[i]=idx(3n*x+scale,2n,true);}
const P=2**50,T=850;
function process(start,even,odd){let a=new Float64Array(N+1),z=a.slice();a[start]=P;
for(let j=0;j<T;j++){z.fill(0);z[top]=a[top];for(let i=0;i<N;i++)if(a[i]){const y=Math.floor(a[i]/2);z[even[i]]+=y;z[odd[i]]+=y;}[a,z]=[z,a];}
let total=0;for(const x of a)total+=x;
const F=q=>{const end=idx(q,1n,false);let s=0;for(let i=0;i<=end;i++)s+=a[i];return s;};
return {lost:P-total,f075:F(3n*scale/4n),f1:F(scale)};}
const L=process(0,LE,LO), U=process(idx(scale<<32n,1n,false),UE,UO);
const den=65536n, good=den-11n;
const ratA=4n*good*BigInt(U.f075),ratB=3n*den*BigInt(L.f1+L.lost);
if(10000n*ratA<=10265n*ratB)throw Error('spread');
console.log({N,L,U,numerator:ratA.toString(),denominator:ratB.toString()});

```
