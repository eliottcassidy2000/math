# A spanning forest narrows the nonordinary Type II prime density

For numerator four, let the event be that a prime has at least one nonordinary double Type II row with Y<p. The limiting density lies in
```
0.0401734% < density < 0.0401768%.
```
This uses the existing [prime-to-Haar transfer reproduced in the density work](https://github.com/eliottcassidy2000/math/blob/79553f6d38ae31b53712084a88021e23d22fddfd/research/erdos242_prime_distribution_of_nonbasic_double_fibers_20261214.md) and the [inverse Pell row ledger](https://github.com/eliottcassidy2000/math/blob/ff43946c3c6ccca49389ee0a20613b3e00b7987c/research/erdos_straus_pell_ray_ordering_cutoff_and_cubic_quintic_terms_20261214.md). It improves the [earlier numerical certificate](https://github.com/eliottcassidy2000/math/blob/08cc69927c2f391ec146ba74faac02e3b22c2ef4/research/erdos_straus_nonordinary_double_prime_density_certificate_20261214.md); it says nothing about ordinary double rows, first witnesses, or a proof of Erdős–Straus.

## Lower and upper using the same CRT edges

Use parameter cutoffs 1024,32,4,1,1 for rungs 1,…,5. There are 1,062 parameter-row bundles and 7,391 distinct listed unit classes over those bundles. A single bundle contains all g divisors of its parameter, whose residues are mutually disjoint. For bundles with moduli D,E, count compatible ordered choices of one class from each. They agree precisely when their residues are congruent modulo gcd(D,E). Each compatible combination is one unit class modulo lcm(D,E) and has mass φ(gcd(D,E))/(φ(D)φ(E)). Distinct class choices within the same two bundles give disjoint intersections.

The first Bonferroni lower bound for the union uses **all** pair intersections. For an upper bound, retain only the edges of a spanning forest. Pointwise, if k bundles occur, their induced forest has at most k−1 edges for k>0, giving
```
1_(some bundle occurs) ≤ sum_v 1_v − sum_(uv in forest) 1_u 1_v .
```
Use a maximum-weight spanning forest on the rounded-down intersection masses (cycles cannot supply unrestricted upper-bound credits). This deducts 36,470,619,737 units of 10^−18 from the upper estimate. The total pair bound subtracted for the lower estimate is 39,686,340,678 such units. Add the infinite tail only to the upper estimate. Rounded bounds before conversion to percentages are the integers 401734285594546 and 401767739958087 divided by 10^18.

## Certified tail

For odd D and α=63/64, prime factors at least 23 do not reduce φ(D)/D^α: (p−1)^64≥p^63 for p≥23. Smaller odd primes contribute at worst the product of p/(p−1) in the inverse bound. Here D=4Y−1≥4895, so the checked product and the factor 4896/4895 give 1/φ(D)≤3(4Y)^−α.

At rung j, 4Y≥4^(4j+2)w^(2j+1). To bound parameters above W=2^L, use the elementary count sum_(n≤x)τ(n)≤x(1+log x) in dyadic slabs. With β=α(2j+1), sum the series in r=2^(1−β), using r≤1/3 for j=1 and r≤1/8 thereafter, and log 2<7/10. This yields the upper bound
```
6 · 4^(−α(4j+2)) · W^(1−β)
  · ((1+(7/10)(L+1))/(1−r) + (7/10)r/(1−r)²).
```
For all j≥6 together, the Dirichlet series of τ gives ζ(β)^2<2, the first 4^(-α(4j+2)) is <2^−51, and their successive ratio is <1/128. With exact upward rounding the entire omitted tail is at most 30,238,641,538 units of 10^−18. The replay uses exact integer roots for the fractional powers of two.

**Archive crossings.** The [inverse divisor-symmetry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/0094ff1ef3f193b9f565ee9098ecd18ef185ec11/concepts/divisor-symmetry-unit-quotient/reverse-pell-collision-branches.md) supplies the named parameter and its collision classes. The [tournament flip ledger](https://github.com/eliottcassidy2000/math/blob/19e340ec76dd35faba2fd1b85918712e1425ed04/05-knowledge/results/exact_tiling_s90df.out) is an example of why one retains literal pair incidences before quotienting. The [Petersen probe](https://github.com/eliottcassidy2000/math/blob/c91e4278f24a1d1f0fe2f041749c638b78613778/research/petersen_switch_exact_anonymous_probe_distance.md) distinguishes what is seen at pair order from effects hidden by higher-order gluing; here a forest extracts useful pair data without falsely assuming independence. The [lonely-runner pair witness](https://github.com/eliottcassidy2000/math/blob/6e30594478655195c2484f4354a77b19af293fec/07-reflections/leveraging-the-toolkit-an-exact-rational-covering-min-and-a-sharpened-wall-a-boxeph-S224.md) likewise motivates exact integer rounding at a threshold rather than relying on a floating estimate.

## Replay (JavaScript)

```js
function certify(){

const Q=10n**18n, W=[1024,32,4,1,1], rows=[];
for(let j=1;j<=W.length;j++)for(let w=1;w<=W[j-1];w++){
 let s=1,z=1;for(let i=0;i<j;i++){s+=16*w*z;z+=s;}
 const D=16*w*s*z-1, res=[];
 if(!Number.isSafeInteger(D))throw Error(D);
 for(let g=1;g<=w;g++)if(w%g===0)res.push(D-4*g*s*s);
 rows.push({j,w,D,res});
}
const max=Math.floor(Math.sqrt(Math.max(...rows.map(x=>x.D))));
const com=new Uint8Array(max+1),pr=[];
for(let p=2;p<=max;p++)if(!com[p]){pr.push(p);if(p*p<=max) for(let n=p*p;n<=max;n+=p)com[n]=1;}
function phi(n){let r=n,z=n;for(const p of pr){if(p*p>z)break;if(z%p===0){r-=r/p;while(z%p===0)z/=p;}}if(z>1)r-=r/z;return r;}
function gcd(a,b){while(b){const r=a%b;a=b;b=r;}return a;}
const div=(a,b)=>(a+b-1n)/b;
const E=[];let pairMax=0n,pairArgs=null;let L=0n,U=0n,over=0n,hit=0,ct=0;const local=[];
for(const x of rows){x.F=BigInt(phi(x.D)); const z=Q*BigInt(x.res.length); L+=z/x.F; U+=div(z,x.F);ct+=x.res.length;}
for(let i=0;i<rows.length;i++)for(let j=0;j<i;j++){
 const a=rows[i],b=rows[j],d=gcd(a.D,b.D);
 let n=0;for(const x of a.res)for(const y of b.res)if((x-y)%d===0)n++;
 if(n){const q=Q*BigInt(phi(d))/(a.F*b.F);const weight=Q*BigInt(n)*BigInt(phi(d))/(a.F*b.F);if(weight)E.push([Number(weight),i,j]);if(q>pairMax){pairMax=q;let good;for(const x of a.res)for(const y of b.res)if((x-y)%d===0)good=[x,y];pairArgs=[a.j,a.w,a.D,b.j,b.w,b.D,d,good];}hit+=n;over+=div(Q*BigInt(n)*BigInt(phi(d)),a.F*b.F);}
}
function highPow2(e){
 let lo=0n,hi=Q;
 const den=2n**BigInt(-e), K=Q**64n;
 while(hi-lo>1n){const mid=(hi+lo)/2n;if(mid**64n*den>=K)hi=mid;else lo=mid;}
 return hi;
}
let tail=0n;const tailRows=[];
for(let j=1;j<=W.length;j++){
 const L=Math.log2(W[j-1]), e=-126*(4*j+2)+(64-63*(2*j+1))*L;
 if(!Number.isInteger(e)||e>=0)throw Error("dyadic*");
 const denom=j===1?3n:8n, h=denom-1n;
 const top=6n*((10n+7n*BigInt(L+1))*denom*h+7n*denom);
 const part=div(highPow2(e)*top,10n*h*h);
 tail+=part;tailRows.push(part.toString());
}
tail+=div(6n*Q*128n,127n*(2n**51n));
const parent=rows.map((_,i)=>i);function find(i){while(parent[i]!==i){parent[i]=parent[parent[i]];i=parent[i];}return i;} E.sort((a,b)=>b[0]-a[0]);let tree=0n,nTree=0;for(const [w,i,j] of E){const a=find(i),b=find(j);if(a!==b){parent[a]=b;tree+=BigInt(w);nTree++;}}return {tree:String(tree),nTree,nEdges:E.length,forestUpper:String(U+tail-tree),pairMax:String(pairMax),pairArgs,ct,max,rows:rows.length,hit,L:String(L),U:String(U),over:String(over),tail:String(tail),tailRows,lower:String(L-over),upper:String(U+tail)};

}

if(22n**64n<23n**63n)throw Error("prime cutoff");
const P0=[3n,5n,7n,11n,13n,17n,19n];
if(4896n*P0.reduce((z,p)=>z*p,1n)>=3n*4895n*P0.reduce((z,p)=>z*(p-1n),1n))throw Error("totient factor");
const out=certify();
if(out.ct!==7391||out.rows!==1062||out.nTree!==1061||out.lower!=="401734285594546"||out.forestUpper!=="401767739958087")throw Error(JSON.stringify(out));

```
