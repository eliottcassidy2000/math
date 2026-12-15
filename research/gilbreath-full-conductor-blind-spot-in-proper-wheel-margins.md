# Every proper CRT margin can miss the synchronized Gilbreath cut

The [actual three-loss cut](https://github.com/eliottcassidy2000/math/blob/c2283ff5afb751533e205c23e72a8cf2dd2ed6f9/research/nine-clock-joint-petersen-seams-divisor-obstruction-and-residue-fence.md) requires at least B*=172872095063 occurrences in a marked unit-residue interval, among the first N=345744867380 labels, if the hypothetical slab is shorter than its stated cap. The wheel is W=255255=3·5·7·11·13·17. Normalize as u=p/4, and mark A={u unit: [u−5141]_W≥127627}; it contains 46071 of the 92160 unit classes. [The pooling result](https://github.com/eliottcassidy2000/math/blob/982ae1b5889ef2093ab8d4546ae90ef083f68809/research/reconnection-pooling-exact-information-budget.md) and [rotating-pool overlap](https://github.com/eliottcassidy2000/math/blob/8ece98298f0d85028c2db2236fb9668a82c6e5f4/research/reconnection-rotating-pools-projector-overlap.md) motivate asking which pooling loses this particular linear read. This note concerns histograms, not random switch models or prime equidistribution.

**Exact finite obstruction.** There are two nonnegative integer histograms, each of total N, with identical full residue histograms at *every proper divisor of W*, yet their counts in A are exactly B* and B*−1. Endpoints may be held fixed as marks: give both histograms at least one occurrence of the desired initial unit (all entries are positive), and keep the same extra terminal unit outside the counted N. The pair is not asserted realizable by gap walks or by actual primes. It rules out a certificate that uses only proper CRT margins for this count.

## Rectangular proof

On each local unit set pair 1 with 2, 3 with 4, and so on. The CRT product partitions into 1,440 Boolean six-cubes. In each cube give a unit sign + or − according to its parity among these choices. Summing a checkerboard along any dropped axis gives zero, regardless of its coefficient on the cube. Thus every proper margin is unchanged by independent checkerboard shifts. If D_j is the signed A-total on cube j, the replay gives sum |D_j|=6319 and at least one D_j=1. Within these cubes, the sum of absolute values is the sharp gain if each independent shift has absolute amplitude at most one.

Set baseline b=floor(N/92160)=3751571 at every unit plus all 84020 remainder counts at the same unit outside A. Its A-total is 172838627541. Add amplitude 5296 with the optimal sign in each cube, then add amplitude 2098 in one D_j=1 cube. Nonnegativity follows from 5296+2098<b. The result has A-total B*. Lower the extra amplitude by one to obtain the second histogram. The signed correction has zero total too, so endpoints and total do not reveal the difference. As a separate scale check, in the real relaxation with exactly uniform proper margins, the amplitude-one perturbation of the uniform density changes the marked mass by 6319/92160≈6.8566 percentage points. This dwarfs the needed enrichment; the point is failure of the readout, not likelihood of that perturbation.

## What analytic input this isolates

For the product of the six unit groups, let E_i average over coordinate i, with uniform measure. The orthogonal kernel of all proper margins is the range of P=prod_i(I−E_i). A product of characters belongs to this kernel precisely if its six factors are nontrivial, equivalently its conductor is W. The dimension is prod_(p|W)(p−2)=22275. For any histogram difference with the same proper margins, pairing against 1_A is exactly pairing against P1_A. The replay also gives the exact squared uniform L² norm of that essential part:
```
||P1_A||² = 77829449/566231040.
```
Thus after controlling proper-divisor errors, the additional prime estimate has to control a weighted full-conductor contribution or use stronger physical gap information. Mere per-factor equidistribution, even all five-factor histograms exactly, cannot determine it. A direct binary prime count in A and its complement remains sufficient for the fixed cut; this obstruction concerns replacing that mark by proper-modulus aggregate counts.

```js
const ps=[3,5,7,11,13,17],W=255255,phi=92160,cut=5141,start=127627;
const boxes=phi/64, ds=new Int16Array(boxes), A=new Uint8Array(W), idx=new Int16Array(W), sign=new Int8Array(W);
let count=0;
for(let u=0;u<W;u++){
 let k=0,s=1;for(const p of ps){let t=u%p;if(!t){s=0;break;}k=k*((p-1)/2)+((t-1)>>1);if(!(t&1))s=-s;}
 if(s){idx[u]=k;sign[u]=s;if((u-cut+W)%W>=start){A[u]=1;ds[k]+=s;count++;}}
}
let h={};for(const x of ds)h[x]=(h[x]??0)+1;
let gain=Array.from(ds).reduce((a,b)=>a+Math.abs(b),0);
if(boxes!==1440||count!==46071||gain!==6319||h[1]!==72)throw Error('boxes');const a=new Int32Array(phi);for(let u=0;u<W;u++)if(sign[u]){
let k=0;for(const p of ps)k=k*(p-1)+(u%p-1);a[k]=A[u];
}
let st=phi;for(const p of ps){const d=p-1;st/=d;
for(let i=0;i<phi;i+=st*d)for(let j=0;j<st;j++){let s=0;for(let l=0;l<d;l++)s+=a[i+j+l*st];for(let l=0;l<d;l++){let k=i+j+l*st;a[k]=d*a[k]-s;}}
}
let n2=0n, mn=Infinity,mx=-Infinity;for(const y of a){n2+=BigInt(y)**2n;mn=Math.min(mn,y);mx=Math.max(mx,y);}
const dd=BigInt(phi)**3n;const gcd=(a,b)=>b?gcd(b,a%b):a;const g=gcd(n2,dd);
if(n2/g!==77829449n||dd/g!==566231040n)throw Error('projection');
const N=345744867380n,B=172872095063n, b=N/92160n,r=N%92160n;
const base=b*BigInt(count);
if(r!==84020n||base+5296n*BigInt(gain)+2098n!==B)throw Error("integer witnesses");
```
