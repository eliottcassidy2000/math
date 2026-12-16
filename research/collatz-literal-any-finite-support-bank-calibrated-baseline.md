# Literal Collatz cells realize any finite calibrated support bank at a sufficiently large square crop

This supplies an existence complement to the [32-wrap Petersen exclusion](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md). It uses the [actual distance-two merger progressions](https://github.com/eliottcassidy2000/math/blob/c626a369e121c56af686a3da011e423a52a1c80d/research/collatz-actual-mergers-sharp-square-crop-parity-gap.md) and calibrates the raw baseline across *all* hidden scales, not just which parities differ. The resulting wrap constants are very large; nothing here settles the smallest wrap count.

For any finite collection of nonempty supports on G hidden scales, there are actual merger pairs on either prescribed rail and a single shared square crop with this property: each specified support has a distinct physical cell whose parity, after a rail-dependent **global** flip, is zero on every intact history and is one on precisely the broken histories in that support. The crop radius is O(sqrt(M)) as the common parameter M tends to infinity, with constants allowed to depend on the finite support bank. In particular a pure Petersen bank really exists with all 15 edge reads. The same construction permits any fixed triple supports, although the one-hidden-scale promise is not the arbitrary-cut model.

## Equal orders after calibration, not equal scales

Let r=297 on the plus rail or 1227 on the minus rail. Pick distinct pairwise coprime odd A_i>2, all 1 mod 1536. An explicit choice is A_i=1+D(i+1), with D divisible by 1536 and every positive difference of the indices: a common prime factor of A_i,A_j would divide D(j−i), hence D, which is impossible. Put
```
M=r z^2,       z=1 mod 1536,       m_i=A_i M.
```
Each m_i is in the required merger progression, and the two actual order candidates at that scale are m_i,m_i+12. The clean history (hop lengths 1,3,3) has the larger order on the plus rail and the smaller on the minus rail. The broken history (2,4,1) has the other order. All sufficiently large z give actual positive starts and the two histories merge after seven shortcuts, by the cited construction.

For a desired support E choose B=product_(i in E) A_i. Choose an odd multiplier j by CRT, imposing for every i not in E
```
j B = 1 mod A_i on the plus rail,
j B = 2 mod A_i on the minus rail.
```
B is invertible modulo every outsider A_i, and the outsider moduli are pairwise coprime and odd. The physical cell has product P=j B M, and can be read at the named factors (j B r z, z). For large z both factors are less than every table order. This is also the square-root crop bound. For each of finitely many prescribed reads, j can be made larger by its common CRT period, so that no two physical cells have the same product.

For i in E, P/m_i=jB/A_i is an odd integer. For large M, changing the order to m_i+12 lowers the quotient by exactly one. The smaller order has residue zero and the larger order has odd residue. For an outsider the quotient at m_i is nonintegral, at fractional distance 1/A_i on plus and 2/A_i on minus. The change of table size shifts this real quotient by O(1/M), so for sufficiently large M there is no wrap crossing. Its integer quotient is even on plus and odd on minus: to see this, jB is odd, so its residues modulo 2A_i are respectively 1 and A_i+2. As P is odd, the literal residue parity is therefore one on plus and zero on minus, for both outsider histories. These outsider values are also the intact baseline for every insider. Thus one rail-wide bit flip on plus gives the desired calibrated support exactly.

For Petersen take the 15 edge supports. The [singleton edge-reader theorem](https://github.com/eliottcassidy2000/math/blob/d522c7c04ff956aad529ecac13fe5eb1b6d525f8/research/tournament-moore-cubic-star-reader-exact-adaptive-fault-budget.md) now applies literally: the fixed bank has 15 edge checks and the adaptive bank detects a break in 12 physical queries despite one wrong bit and no rereads. This does **not** say 12 is optimal among all cells in the much larger crop. For instance a support containing every scale gives a global test, and three distinct cells of that same support correct one bad report. The geometry matters when the permitted supports or the wrap aperture are constrained. Nor does this realize arbitrary XORs of many simultaneous scale bits with one single table: the physical family has one hidden scale and one of its two histories.

## Exact BigInt check of the Petersen template on both rails

The following verifies all actual mergers and all 300 branch/query parities. The large orders make the constant-factor aperture tradeoff explicit.

```js
const mod=(a,m)=>(a%m+m)%m;
function inv(a,m){let b=m,x=1n,y=0n;a=mod(a,m);while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("nonunit");return mod(x,m);}
const D=161280n;
const A=Array.from({length:10},(_,i)=>1n+D*BigInt(i+1));
const edges=[];for(let i=0;i<5;i++)edges.push([i,(i+1)%5],[i,i+5],[i+5,(i+2)%5+5]);
for(const [s,r] of [[1n,297n],[-1n,1227n]]){
 const qs=edges.map(E=>{
  const B=A[E[0]]*A[E[1]];let j=1n,L=2n;
  for(let i=0;i<10;i++)if(!E.includes(i)){
   const a=A[i],target=s===1n?1n:2n;
   const want=mod(target*inv(B,a),a);
   j+=L*mod((want-j)*inv(L,a),a);L*=a;
  }return j*B;
 });
 const F=qs.reduce((a,b)=>a>b?a:b);
 const z=((12n*F)/1536n+1n)*1536n+1n, M=r*z*z;
 function T(n){return n%2n?(3n*n+s)/2n:n/2n;}
 function hopList(n){const ans=[];for(let h=0;h<3;h++){let a=0;n=3n*n+s;while(!(n%2n)){n/=2n;a++;}ans.push(a);}return ans.join();}
 for(let i=0;i<10;i++){
  const m=A[i]*M,x=(m+(s===1n?9n:3n))/6n,y=x-2n*s;
  if(hopList(x)!=="1,3,3"||hopList(y)!=="2,4,1")throw Error("branches");
  let u=x,v=y;for(let k=0;k<7;k++){u=T(u);v=T(v);}if(u!==v)throw Error("no merge");
  const clean=4n*T(x)+s,broken=4n*T(y)+s;
  if(clean!==(s===1n?m+12n:m)||broken!==(s===1n?m:m+12n))throw Error("order");
  for(let h=0;h<15;h++){const c=qs[h]*r*z,P=c*z;
   if(c>=m||z>=m)throw Error("out of bounds");
   const c0=Number((P%clean)&1n),c1=Number((P%broken)&1n),baseline=s===1n?1:0;
   if(c0!==baseline||c1!==(baseline^Number(edges[h].includes(i))))throw Error("read");
  }
 }
 console.log({s:String(s),mDigits:String(M).length,sideDigits:String(F*r*z).length,wrapBound:String(F/A[0]+1n)});
}
```
