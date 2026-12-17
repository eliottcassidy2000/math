# Effective Ridout #1148: exact Witt carry counts and a sharp all-prime dimension gate

The [#1148 reading snapshot](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/defdcca4accb2f9b3a6b4ef621253ca5b757e388/Guides/EffectiveRidout.md) remains available by hash; this pass's main endpoint reported [#1124](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/54edabc31e96d4ed6d71259e9faca41a4c075704). No inference is drawn about the branch history from these two observations. The declarations below were read in the pinned coded source; [MIT's independent checks](https://math.mit.edu/~drew/alpoge-anon-claude/index.html) are distinct from this mathematical audit and standalone integer replay.

## Original interface

[M64716 lines 10–14](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M64716.lean#L10-L14) defines w855480 (exact total weight, A) and w727083 (strict first-slot weight less than ν, R). [M35427 lines 10–88](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M35427.lean#L10-L88) scales the two sets of n coordinate weights to 1,p,…,L where L=p^(n−1). Its chart omits the weight-one coordinate of the second slot in those integer units. [w255329 and w725184](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M35427.lean#L145-L243) complete it by subtraction and project without changing the first-slot weight. The two maps are inverses on the relevant finite sets, although the helper needs only two inequality directions.

The source's [lattice-volume gate](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M35427.lean#L245-L328) gives d|R|<|A| using the cutoff enlargements 4 and 2. [M87136, w929316 and w158426](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M87136.lean#L89-L161) consume **just that exact inequality**, the latter uniformly over primes. Exact counting is an alternate entrance to the same dimension step. The primitive-form and Witt-substitution hypotheses remain in force.

## Carry bank with no loop up to the weight or its denominator

Split each exponent at level i as q·(L/p^i)+r, with 0≤r<L/p^i. In one slot the q parts give L times a sum of n free nonnegative integers. The r parts give a quotient C and a residue modulo L. In the second slot write its quotient C'. The two residues must sum to κL with κ∈{0,1}. Let W(C,C',κ) count the pairs of remainder lists realizing this.

For digit j=0,…,n−2 there are j+1 independent base-p digits per slot. The multiplicity of digit sum U is the coefficient of z^U in (1+z+…+z^(p−1))^(j+1). Carry two internal sums x,y and a cross-carry z∈{0,1}, initially zero. Write x+U=p x'+a and y+V=p y'+b with 0≤a,b<p. Keep precisely the choices with a+b+z divisible by p and pass (x',y',(a+b+z)/p). The terminal register is (C,C',κ), since all lower digits of the sum of the residues were forced to zero. Internal carries are O(n); there are O(n²) states and, for each U, only one modulo-p class of V to examine. The resulting loose bound is O(p n⁵) arithmetic operations for the bank, avoiding enumeration of L=p^(n−1) addresses. This is not a bit-complexity bound polynomial in log p.

Put J=e−κ. For one carry group and first-slot coarse weight u, the contribution is
```
W(C,C',κ) * binom(u−C+n−1,n−1) * binom(J−u−C'+n−1,n−1).
```
For A sum from C to J−C'; Vandermonde gives W·binom(J−C−C'+2n−1,2n−1). For R additionally require u≤ν−1, independently of the residue in [0,L−1]. On its feasible interval the product is polynomial of degree ≤2n−2. An interval of length B starting at u₀ sums to Σ_j Δ^j f(u₀) binom(B,j+1) by Newton differences. The first min(B,2n−1) values suffice; there is no loop through e or ν. The replay compares to direct coefficient expansion on 3,328 fixtures and also computes at n=30 and e=10^40.

## Sharp all-prime gate at depth two

For n=2 and 1≤ν≤e the exact counts are
```
α = binom(e+2,3),    β = binom(e+2,2),
δ = ν(ν+1)/2,        γ = δ(e − 2(ν−1)/3),
|A| = pα + β,        |R| = pγ + δ.
```
A slot of scaled weight t has floor(t/p)+1 exponents. Write t=qp+r. For r=0 the product of the two slot counts is (q+1)(e−q+1). For each r>0 it is (q+1)(e−q). For A sum both ranges in full by Vandermonde; for R use exactly q=0,…,ν−1. Since α/β=e/3<γ/δ, the ratio |A|/|R| decreases to α/γ and is strictly above it at every finite p. Primes are unbounded. Thus the largest integer d satisfying the strict gate **at every prime** is exactly floor(α/γ), even when the limit is an integer. In particular for ν=1 it is floor((e+1)(e+2)/6).

For (n,e,ν,d)=(2,4,1,5), the counts are 20p+15 and 4p+1, so the gate passes uniformly although the original sufficient analytic bracket is 810/64>1. At arbitrary n, slot interchange gives A=2R+M when e=2ν. The midpoint count M is positive (the lowest-weight coordinate in either slot can realize the midpoint weight), so d=2 passes uniformly there too, while the analytic bracket is (1+4/e)^(2n−1)>1. These are new checks on the dimension step and not claims about the final effective Ridout parameters, missing specialization, or geometric absolute-shtuka descent.

## Depth three: a finite all-prime decision, but the limiting prime can be misleading

At n=3, a single slot of cleared weight t=q p²+r has exact count (q+1)(q p/2+floor(r/p)+1), by summing the number of (1,p)-weighted pairs over the exponent of p². For r=0 the second-slot quotient is e−q. For r>0 it is e−q−1. Split r into jp for 1≤j≤p−1, and jp+k for 0≤j≤p−1, 1≤k≤p−1. In the first class the two remainder floors are j and p−j; in the second class they are j and p−1−j. The strict restriction q<ν is unchanged. For fixed e,ν each group sums a degree-two polynomial in p,j, and the nonzero-k class has the extra factor p−1. Thus A and R are rational polynomials of degree at most four in p, for every integer p≥2. Five evaluations by the integer counter determine them exactly. To check any proposed uniform d, form P(p)=A(p)−dR(p). If it is identically zero or has negative leading coefficient, the strict all-prime test fails. Otherwise a Cauchy bound for its roots gives a finite search over primes, including any endpoint at the bound. This provides a terminating uniform check at depth three without supposing monotonicity or scanning unbounded primes.

Here is a substantive failure of replacing the worst prime by the large-p limit. At (e,ν)=(7,1) the exact polynomials are
```
A = 266p^4 + 168p^3 + 196p^2 + 126p + 36,
6R = 70p^4 + 84p^3 + 35p^2 + 21p + 6.
```
Their limiting ratio is 114/5. But at p=2 it is 6672/330<21. Conversely at z=p−2≥0,
```
3(A−20R) = 98z^4 + 448z^3 + 574z^2 + 224z + 216 > 0.
```
So the sharp all-prime gate is d=20, not 22. The large-prime obstruction and the exact low-prime witness are genuinely different at depth three; the clean limiting rule in the depth-two calculation does not transfer.

## Independent integer replay

```js
function choose(x,k){let a=1n;if(x<BigInt(k)||k<0)return 0n;for(let i=1;i<=k;i++)a=a*(x-BigInt(i)+1n)/BigInt(i);return a;}
function carryBank(p,n){
 let states=new Map([["0,0,0",1n]]), a=[1n];
 for(let j=0;j<n-1;j++){
  const b=Array(a.length+p-1).fill(0n);let s=0n;
  for(let k=0;k<b.length;k++){s+=(a[k]??0n)-(a[k-p]??0n);b[k]=s;}a=b;
  const next=new Map();
  for(const [key,m] of states){
   const [x,y,z]=key.split(",").map(Number);
   for(let u=0;u<a.length;u++){
    const v0=(p-((x+u+y+z)%p))%p;
    for(let v=v0;v<a.length;v+=p){
     const i=(x+u)%p,k=(y+v)%p, dest=[Math.floor((x+u)/p),Math.floor((y+v)/p),(i+k+z)/p].join(",");
     next.set(dest,(next.get(dest)??0n)+m*a[u]*a[v]);
    }
   }
  }
  states=next;
 }
 return states;
}
function count(p,n,E,V,states=carryBank(p,n)){
 const e=BigInt(E),nu=BigInt(V),d=n-1;let A=0n,R=0n;
 for(const [key,weight] of states){
  const [x,y,z]=key.split(",").map(BigInt),w=e-z;
  A+=weight*choose(w-x-y+BigInt(2*n-1),2*n-1);
  const top=(nu-1n<w-y)?nu-1n:w-y,len=top-x+1n;
  if(len<=0n)continue;
  const values=[];
  for(let q=0;q<=2*d&&BigInt(q)<len;q++){
   const j=x+BigInt(q);
   values.push(choose(j-x+BigInt(d),d)*choose(w-j-y+BigInt(d),d));
  }
  for(let j=0;values.length;j++){
   R+=weight*values[0]*choose(len,j+1);
   for(let k=0;k+1<values.length;k++)values[k]=values[k+1]-values[k];
   values.pop();
  }
 }
 return [A,R];
}
function direct(p,n,e,v){
 const L=p**(n-1),N=e*L, f=Array(N+1).fill(0n);f[0]=1n;
 for(let i=0,a=1;i<n;i++,a*=p)for(let j=a;j<=N;j++)f[j]+=f[j-a];
 let A=0n,R=0n;for(let t=0;t<=N;t++){const b=f[t]*f[N-t];A+=b;if(t<v*L)R+=b;}return [A,R];
}
let tests=0;
for(const p of [2,3,5,7])for(let n=1;n<=4;n++){
 const K=carryBank(p,n);
 for(let e=0;e<=22;e++)for(let v=0;v<=Math.min(e+1,10);v++){
  if(String(count(p,n,e,v,K))!==String(direct(p,n,e,v)))throw Error([p,n,e,v]);tests++;
 }
}
const examples=[];
for(const p of [2,3,5])for(const n of [2,3,4]){
 const K=carryBank(p,n);
 for(const D of [2,3,5,10]){
 let sample=null;
 for(let e=1;e<=100&&!sample;e++)for(let v=1;2*v<=e&&!sample;v++){
  const [A,R]=count(p,n,e,v,K);
  const old=(D*Array.from({length:n},(_,k)=>Number(choose(BigInt(2*n-1),n+k))*(v+2)**(n+k)*(e+2-v)**(n-1-k)).reduce((a,b)=>a+b,0))/e**(2*n-1);
  if(BigInt(D)*R<A&&old>=1)sample={p,n,e,v,D,A:String(A),R:String(R),old};
 }
 if(sample)examples.push(sample);
 }}
 console.log(tests,examples.filter(x=>x.p===2&&x.n===2));
 console.log("large digits",count(2,30,10n**40n,10n**39n).map(x=>String(x).length));
```

[Source ledger mirror](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3122bdeaac69a30b5a88fbeadbe751a075e978d2/sources/effective-ridout-witt-carry-exact-dimension-gate.md).
