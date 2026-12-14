# Exact rational-neck Hart transition with growing midpoint allowance

This combines the [one-center rational-neck rule](https://github.com/eliottcassidy2000/math/blob/f9a06cdfb51dc860e4ed5b8454f7580cf2416d33/research/gilbreath_hart_rational_neck_exact_first_multiplier_20261214.md) with the [growing-center worst-case tradeoff](https://github.com/eliottcassidy2000/math/blob/7fa4ced9990f540d2dd649b3d44b5e2dbd32feef/research/gilbreath_balanced_semiprime_worst_case_multiplier_square_root_barrier.md). It covers fixed rational ratios of arbitrary parity, with L consecutive integer midpoint tests, uniformly for L=o(q).

Take odd primes q<r, fixed coprime integers A≥B≥1, and g=Br−Aq>0. Put t₀=1 when A,B are both odd, and t₀=2 otherwise. Let j=2 in the first case and j=1 in the second. Assume g/√(Lq) remains in a compact positive interval, separated from the transition sqrt(8A/t₀).

* **Below** that transition the least multiplier is exactly AB t₀².
* **Above** it, let v₋ be the smaller root of
  `(jq−vg)² = 4BL[(2Aq+g)v+jq−BL]`.
  The least multiplier is exactly v(Av+j)/B, where v is the smallest integer strictly above v₋ for which u=(Av+j)/B is an integer of the same parity as v. Uniformly,
  `k = (A/B)j²q²/g² − 2(A/B)j sqrt(8ABjL)·q²/g^(5/2) + O(sqrt(q/L)).`

The zero-rail parity distinction matters: near 2:1, for example, the zero-rail threshold is sqrt(8), not sqrt(16), in the normalized g/√(Lq) variable.

## Proof

A successful split puts q on one side and r on the other because the accepted gcd is proper. Write its factors as uq and vr, so k=uv and u,v have the same parity. Their integer midpoint a and half-difference b pass precisely when a−sqrt(kn)<L. For the competitive splits here a≥L, so this is b²<2La−L². On rail j'=Bu−Av, the transformed strict inequality is the displayed quadratic with j' substituted for j. The allowed rails are multiples of gcd(B−A,2B)=j.

On rail zero, (u,v)=(At,Bt), with t a multiple of t₀. Its exact inequality is t²g²<4L[t(2Aq+g)−L], or equivalently (tg−2L)²<8ALqt. After division by t² the right side of the original inequality decreases for t≥t₀ because L=o(q). Thus the first admissible t bounds the entire zero rail, giving the stated transition. If that first t passes, any smaller multiplier would have bounded u,v. A nonzero rail has factor difference of order q, too large to pass against midpoint allowance o(q); hence the zero-rail multiplier is already minimal.

Above the transition, the j rail passes in a growing root interval about v₀=jq/g, because its half-width is order (q/L)^(1/4). Its allowed v form a fixed progression of step 2B/j, and uv increases with v. This construction has k=O(q/L). For any competitor at most that large, the midpoint bound gives u,v=O(sqrt(q/L)) and the square discrepancy gives j'q−vg=O(q^(3/4)L^(1/4))=o(q). A negative rail is impossible; positive j' are bounded, and a rail j'>j costs (A/B)(j')²q²/g²+o(q/L), strictly more by order q/L. Thus the winning progression member is exactly the first above v₋.

For the expansion write v=v₀−w in the quadratic. The constant on the right at v₀ is 8ABjL q²/g times (1+O(sqrt(L/q))); the linear term in w divided by g² is O(1). Hence w=sqrt(8ABjL)q/g^(3/2)+O(1), including progression rounding. Substitute into uv to obtain the claimed remainder, since w²=O(sqrt(q/L)). All the asymptotics are uniform with the given compact separation. The replay tests 224 finite cases in the upper neck across four ratios and L=1,3,12,64, comparing every smaller multiplier and all allowed centers.

~~~js

const P=[],S=new Uint8Array(220001);
for(let p=2;p<S.length;p++)if(!S[p]){P.push(p);for(let j=p*p;j<S.length;j+=p)S[j]=1;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function first(q,r,A,B,L){
 const g=B*r-A*q,j=(A%2&&B%2)?2:1;
 const Q=v=>4*B*L*((2*A*q+g)*v+j*q-B*L)-(j*q-v*g)**2;
 let lo=0,hi=Math.round(j*q/g);if(Q(hi)<=0)throw Error("center");
 while(lo<hi){const m=Math.floor((lo+hi)/2);if(Q(m)>0)hi=m;else lo=m+1;}
 while((A*lo+j)%B||((A*lo+j)/B+lo)%2)lo++;
 if(Q(lo)<=0)throw Error("parity");return lo*((A*lo+j)/B);
}
function hit(n,k,L){
 const m=k*n, a0=Math.ceil(Math.sqrt(m));
 for(let i=0;i<L;i++){const a=a0+i,d=a*a-m,b=Math.floor(Math.sqrt(d));if(b*b!==d)continue;
  const g=gcd(n,a-b),h=gcd(n,a+b);if(g>1&&g<n||h>1&&h<n)return true;
 }return false;
}
let cases=0,probes=0;
for(const [A,B] of [[1,1],[2,1],[3,2],[5,3]])for(const L of [1,3,12,64]){
 const lo=18000,hi=45000;
 for(let i=0;i<P.length;i+=191){
  const q=P[i];if(q<lo||q>hi)continue;
  const r=P.find(p=>B*p>A*q+Math.sqrt((8*A+20)*L*q));
  const k=first(q,r,A,B,L);
  for(let t=1;t<=k;t++){if(hit(q*r,t,L)!==(k===t))throw Error(JSON.stringify({q,r,A,B,L,k,t}));probes++;}
  cases++;
 }
}
if(cases!==224||probes!==174052)throw Error("replay census");console.log({cases,probes});
~~~

This prices the necessary multiplier for an already specified arithmetic input. It does not find a multiplier without its factors or establish that the actual Gilbreath fold visits the upper neck.
