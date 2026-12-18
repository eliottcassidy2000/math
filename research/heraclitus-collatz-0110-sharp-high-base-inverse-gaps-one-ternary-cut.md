# The first changed ternary digit locates the inverse seam

The [five-step split](https://github.com/eliottcassidy2000/math/blob/ca0382c2dfb1df4266aa45ffc4aaf2a9744f877a/research/collatz-0110-fifth-inverse-split-sharp-gap-period.md) and the [exact minima through depth eight](https://github.com/eliottcassidy2000/abstract-structures/blob/dde0d4171d5dffbde762689478df3c08d46cbbfa/abstract-concepts/collatz-0110-inverse-seam-order-wrap-and-depth-eight.md) have a shortcut at high band base. For each fixed inverse depth d, the least gap achievable at arbitrarily high bases comes from at most d possible splits and one unsplit option. This avoids enumerating exponentially many pairs of inverse words.

For the forward word 122 in bands 0110, let f_j=floor(log₂ 3^j), and keep the inverse indices j≤d for which 3^j/2^f_j>16/9. For each retained j, let u_j be the least positive residue of 3^(j−1)·2^(−f_j−7) modulo 3^d. Then the least gap at arbitrarily high bases is

    64 · min(3^d, u_j over retained j).

For d through eight this reproduces the earlier values. At depths 9–18 the results are:

| Depth | Sharp high-base gap | Split index |
|---:|---:|---:|
| 9 | 782,784 | 5 |
| 10 | 1,259,712 | 10 |
| 11 | 5,038,848 | 10 |
| 12 | 27,713,664 | 10 |
| 13 | 61,725,888 | 10 |
| 14 | 61,725,888 | 10 |
| 15 | 367,835,904 | 10 |
| 16 | 470,655,360 | 5 |
| 17 | 470,655,360 | 5 |
| 18 | 470,655,360 | 5 |

The lower bounds in this table hold at every base m≥2^64, and there are witnesses with both oldest sites prime to 3 at arbitrarily large bases. This is an itinerary construction, not adjacency among cycle sites.

## Why one cut controls all d inverse comparisons

For an in-band target x of phase θ=log₂(x/m), its cumulative halvings H_i for i in-band inverse moves obey H_i=ceil(i log₂3+E_i−θ), where 0≤E_i≤d/(3m ln 2) is the sum of positive log-carries. Thus the i-th possible threshold is log₂(3^i/2^f_i) before those small shifts. For two targets separated by Δ, the two phases are at most Δ/(m ln 2) apart. If cumulative halvings differ, an ideal threshold lies between the lower phase minus d/(3m ln 2) and the upper phase. The thresholds and endpoints are separated: in height coordinates, any two of the ratios 3^i/2^f_i and the endpoints 1,16/9,2 differ by at least 1/(9·3^d), by cross-multiplying. In log coordinates their distance is at least 1/(18·3^d ln 2). Since the 122 band word has x≥(16m−5)/9 and x<2m, a sufficient condition is m>18·3^d(Δ+d+2). Under it at most one cumulative mark differs, and a differing index must have ratio strictly above 16/9. If necessary, use this bound only for Δ no larger than the candidate minimum. It suffices for the whole displayed table at m≥2^64.

If only H_j differs, the lower start uses f_j+1 and the upper uses f_j. They have the same inverse word through i<j, so their sites are still in increasing order until that branch cut. Below the cut the inverse requires exponent 2, above it exponent 1. For a specified inverse word, its admissible initial value x satisfies

    x ≡ Σ_(i=1)^d 3^(i−1)·2^(−H_i)   (mod 3^d).

This follows by iterating (2^a x−1)/3; the congruence for d also ensures integrality at every earlier step. Taking the difference leaves the single term 3^(j−1)·2^(−f_j−1). In particular **v₃(Δ)=j−1**, so the starting gap itself identifies which cut split. The terminal forward address requires both starts to be 43 mod 64, which gives the extra factor 64 in the formula. If no mark differs, 3^d divides Δ and the least candidate is 64·3^d.

## Why each retained split can actually occur

Choose x by CRT so that x≡43 mod 64 and the lower d-step inverse word is integral. Choosing Δ in the corresponding positive difference class makes the upper inverse word integral as well. Put the start phase near the j-th threshold. At that split the lower path's j-th inverse site L is close to 2m, and the upper path's j-th inverse site U is close to m. As x grows on its CRT progression, the common allowed bases locally are L/2<m≤U. The exact width of this interval is Δ/(3^j/2^f_j)−1/6, by subtracting the two inverse-affine formulas. It is larger than one, since Δ≥64. All other band checks are strictly interior in the phase limit, including the forward 122 checks, so for large x this interval really contains an acceptable integer base. Requiring the oldest two points to be prime to 3 removes at most two of the three next CRT classes. In the unsplit case take any strictly interior phase in (16/9,2) avoiding the finite cut list; the full allowed band window then grows with x.

The [coprime marked seam](https://github.com/eliottcassidy2000/math/blob/03fd2d7e8fadd300f95302252ed04ac8f3d75dbc/research/heraclitus-collatz-primitive-gap-seam-coprime-rescaling.md) explains the 64 and 3^d clocks. The new point is that crossing a named inverse cut changes precisely one digit of that ternary constraint, with a prescribed sign, leaving repeated plateaus rather than a universal factor-three rule.

## Exact replay of the formula and actual large witnesses

```js
function inv(a,m){let b=m,x=1n,y=0n;while(b){const q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}return (x%m+m)%m;}
const pow=j=>3n**BigInt(j),floor=j=>BigInt(pow(j).toString(2).length-1);
function best(d){
 const M=pow(d);let a=[64n*M,0];
 for(let j=1;j<=d;j++){
   const f=floor(j),v=pow(j);
   if(9n*v<=16n*(1n<<f))continue;
   const delta=64n*(pow(j-1)*inv(1n<<(f+7n),M)%M);
   if(delta<a[0])a=[delta,j];
 }return a;
}
function witness(d){
 const [delta,j]=best(d),M=pow(d);
 const H=[0n],G=[0n];
 for(let i=1;i<=d;i++){
  const u=pow(i)*(1n<<floor(j)),v=pow(j)*(1n<<floor(i));
  H.push(floor(i)+(u>=v?1n:0n));G.push(floor(i)+(u>v?1n:0n));
 }
 let res=0n;
 for(let i=1;i<=d;i++)res=(res+pow(i-1)*inv(1n<<H[i],M))%M;
 let x=43n+64n*(((res-43n)*inv(64n,M)%M+M)%M);
 const T=64n*M;x+=T*((1n<<70n)/T+1n);
 function track(x,A){const list=[x];for(let i=1;i<A.length;i++){const n=(x<<(A[i]-A[i-1]))-1n;if(n%3n)throw Error("inverse");x=n/3n;list.push(x);}return list;}
 let L=track(x,H),R=track(x+delta,G);
 while(L.at(-1)%3n===0n||R.at(-1)%3n===0n){x+=T;L=track(x,H);R=track(x+delta,G);}
 const m=L[j]/2n+1n;
 for(const v of [...L,...R])if(v<m||v>=2n*m)throw Error("bands");
 for(let y of [x,x+delta])for(const [a,b] of [[1n,1n],[2n,1n],[2n,0n]]){
   const n=3n*y+1n;y=n>>a;
   if(n!==(y<<a)||!(y&1n)||y<(m<<b)||y>=(2n*m<<b))throw Error("forward");
 }
 return [d,delta,j,x,m].map(String);
}

const got=[9,10,11,12,13,14,15,16,17,18].map(witness);
if(got.map(r=>r[1]).join()!=="782784,1259712,5038848,27713664,61725888,61725888,367835904,470655360,470655360,470655360")
  throw Error(got);
```
