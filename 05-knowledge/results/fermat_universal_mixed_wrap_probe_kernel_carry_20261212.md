# One universal probe reads the entire visible quotient of a p-power box

2026-12-12. [Euclid's digit-packing law](https://github.com/eliottcassidy2000/math/commit/13170824087f8605a4e6029d72bc4a48ed1f9d38) determines the least number of target parameters needed to retain one marked monomial. The same number of parameters can preserve *all* individually visible monomials at once, with no cancellation between them. The universal kernel has a small carry automaton and an exact codimension-one budget count.

## The universal kernel

Fix a field K of characteristic p and a source A=K[t_0,…,t_(d−1)]/(t_i^(p^e_i)), with every e_i≥1. An m-parameter probe is a K-algebra map into a box K[u_1,…,u_m]/(u_j^B_j), allowing arbitrary polynomials and cutoffs. Set H=max e_i, D=p^H and choose one common cutoff B=D^(d+1). For any m≥1 use the single map

    t_i ↦ sum_(j=1,…,m) u_j^(B/p^e_i + D^i).                 (1)

The map respects the source powers by Frobenius. Its kernel is **exactly the intersection of the kernels of every m-parameter probe**. More explicitly it kills the span of the monomials that fail Euclid's m-bin test, and is injective on the span of every remaining basis monomial. The output dimension B^m here is only a constructive upper bound, not a minimum.

Recall the test: the base-p digit a_(i,k) of a_i in t^a yields a_(i,k) pieces of size p^k/p^e_i, and the pieces must fit in m bins with strictly less than unit load each. For necessity each term of a nilpotent image f_i has an output coordinate witnessing its prescribed p-power nilpotence, since taking p^e_i-th powers does not cancel distinct monomials. A contributing term in the full product chooses one monomial of f_i per digit piece. Its witness consumes at least that piece's bin fraction, proving necessity for any map.

For sufficiency and the stronger simultaneous claim, take any feasible digit allocation, with integer total c_(ij) from source i in bin j. Its target exponent is

    B Σ_i c_(ij)/p^e_i + Σ_i c_(ij) D^i.

The first part is a multiple of B/D=D^d and its strict slack is at least D^d. The second is nonnegative and strictly below D^d because c_(ij)≤a_i<D. Thus no selected term reaches the cutoff. The base-D digits of the remainder of each target exponent modulo D^d recover every c_(ij). In particular they recover the original exponent a_i=Σ_j c_(ij).

Within one source monomial, choices giving the same c_(ij) have the multinomial coefficient; the allocated digit pieces have no base-p carries, so this coefficient is nonzero modulo p (expand in Frobenius digit blocks; each digit factorial is less than p). Across different source monomials the output supports are disjoint by the recovery of a_i. Hence no linear combination of visible source monomials can disappear. The necessary half of the bin test then identifies the universal kernel, including for arbitrary polynomials rather than single monomials. For m=0 the augmentation to K gives the same statement separately.

## A finite carry scan counts the quotient

At scale h=1,…,H let c_h be the number of pieces of weight p^(-h). The divisible-item capacity test is

    v_h = Σ_(j≤h) p^(h−j) c_j ≤ m(p^h−1) for every h.

Indeed, in units p^(-h) each bin can hold p^h−1 of the larger pieces; conversely fill largest pieces first, when all previously placed sizes are multiples of the current unit and that inequality counts the total available slots. With slack b_0=0, it is equivalent to the carry recursion

    b_h = p b_(h−1) + m(p−1) − c_h ≥0.                    (2)

The words of acceptable carry histories count the dimension of the universal visible quotient in (1). For m<d, states 0,…,d−m suffice: once b≥d−m, all subsequent b stay ≥d−m because c_h≤d(p−1). This top state is absorbing for acceptance. For anisotropic e_i, step h has digit-sum multiplicity the coefficient of x^c in (1+x+…+x^(p−1))^(#{i:e_i≥h}). This gives literal integer transition matrices; no enumeration of output boxes is needed.

When all e_i=E and m=d−1, there are only two nonrejected states, 0 and safe. Put P=p^d, A_0=binomial(p+d−2,d−1), and C=binomial(p+d−2,d). At zero, A_0 digit choices tie at zero, C reject, and P−A_0−C become safe: reflect all digits to count the exact threshold as digit sum p−1 and overflow as digit sum ≤p−2. Thus the exact visible quotient dimension is

    P^E − C (P^E−A_0^E)/(P−A_0).

For three ninth-nilpotent parameters in characteristic 3, two output parameters therefore retain exactly **597 of 729** independent basis directions, all at once. For three fourth-nilpotent binary parameters the corresponding count is **53 of 64**. A target cutoff can be chosen much smaller for selected individual marks; (1) is deliberately universal.

The replay checks 1,144 packing instances against a literal item search, 2,578 repeated-multiplication tests with disjoint output support, and 42 independent count transfer cases including the closed form. These are finite marked coefficient tests. A faithful read of the visible quotient is not an analytic descent or an absolute shtuka.

```js

function levels(p,e,a){
 const H=Math.max(0,...e),c=Array(H+1).fill(0);
 a.forEach((x,i)=>{let j=0;while(x){c[e[i]-j]+=x%p;x=Math.floor(x/p);j++;}});
 return {H,c};
}
function cost(p,e,a){
 const {H,c}=levels(p,e,a);let v=0,m=0;
 for(let h=1;h<=H;h++){v=p*v+c[h];m=Math.max(m,Math.ceil(v/(p**h-1)));}
 return m;
}
function canPack(items,B,m){
 if(!items.length)return true;if(m<=0)return false;
 const z=items.slice().sort((a,b)=>b-a),u=Array(m).fill(0);
 function dfs(i){
  if(i===z.length)return true;const seen=new Set();
  for(let j=0;j<m;j++)if(u[j]+z[i]<=B&&!seen.has(u[j])){
   seen.add(u[j]);u[j]+=z[i];if(dfs(i+1))return true;u[j]-=z[i];
  }
  return false;
 }return dfs(0);
}
function tagged(p,e,a,m){
 const H=Math.max(1,...e),K=p**H,M=K**e.length,B=M*K,tag=e.map((h,i)=>B/p**h+K**i);
 let terms=new Map([[Array(m).fill(0).join(","),1]]);
 for(let i=0;i<e.length;i++)for(let j=0;j<a[i];j++){
  const out=new Map();
  for(const [key,n] of terms){
   const u=key.split(",").map(Number);
   for(let h=0;h<m;h++)if(u[h]+tag[i]<B){
    const v=u.slice();v[h]+=tag[i];const f=v.join(","),z=((out.get(f)||0)+n)%p;
    if(z)out.set(f,z);else out.delete(f);
   }
  }
  terms=out;
 }
 return terms;
}
const vectors=function*(sizes,i=0,seq=[]){if(i===sizes.length){yield seq.slice();return;}for(let v=0;v<sizes[i];v++){seq[i]=v;yield* vectors(sizes,i+1,seq);}};
let literal=0,packing=0,disjoint=0;
for(const [p,e,mmax] of [[2,[2,2,2],3],[2,[1,2,3],3],[3,[2,2],3],[3,[1,1,2],3],[5,[1,1,1],2],[3,[2,2,2],2]]){
 const H=Math.max(...e),K=p**H;
 const seen=Array.from({length:mmax+1},()=>new Set());
 for(const a of vectors(e.map(h=>p**h))){
  const {c}=levels(p,e,a),items=[];
  for(let h=1;h<=H;h++)for(let j=0;j<c[h];j++)items.push(p**(H-h));
  const b=cost(p,e,a);
  if(!canPack(items,K-1,b)||canPack(items,K-1,b-1)&&b>0)throw Error("packing");
  packing++;
  for(let m=1;m<=mmax;m++){
   const t=tagged(p,e,a,m);if(Boolean(t.size)!==(m>=b))throw Error("cancellation");
   for(const k of t.keys()){if(seen[m].has(k))throw Error("support overlap");seen[m].add(k);disjoint++;}
   literal++;
  }
 }
}
console.log({packing,literal,disjoint,example:{p:3,e:[2,2,2],a:[5,5,5],cost:cost(3,[2,2,2],[5,5,5])}});

function choose(n,k){let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n+1-i)/BigInt(i);return z;}
function countTransfer(p,e,m){
 const d=e.length,H=Math.max(...e),cap=Math.max(0,d-m);
 let M=Array(cap+1).fill(0n);M[0]=1n;
 for(let h=1;h<=H;h++){
  let A=[1n];for(const depth of e)if(depth>=h){
   const B=Array(A.length+p-1).fill(0n);
   for(let j=0;j<A.length;j++)for(let v=0;v<p;v++)B[j+v]+=A[j];A=B;
  }
  const N=Array(cap+1).fill(0n);
  for(let b=0;b<=cap;b++)for(let i=0;i<A.length;i++){
   const t=p*b+m*(p-1)-i;if(t>=0)N[Math.min(t,cap)]+=A[i]*M[b];
  }
  M=N;
 }
 return M.reduce((a,b)=>a+b,0n);
}
let countChecks=0,closed=[];
for(const p of [2,3,5])for(const e of [[1,1,1],[1,2,1],[2,2,2],[1,2,3],[3,3,3]].filter(e=>p**e.reduce((a,b)=>a+b,0)<=40000)){
 for(let m=1;m<=e.length;m++){
  let b=0n;for(const a of vectors(e.map(h=>p**h)))b+=BigInt(cost(p,e,a)<=m);
  if(countTransfer(p,e,m)!==b)throw Error("transfer");
  if(e.every(h=>h===e[0])&&m===e.length-1){
   const d=e.length,n=BigInt(e[0]),P=BigInt(p)**BigInt(d),A=choose(p+d-2,d-1),C=choose(p+d-2,d);
   const z=P**n-C*(P**n-A**n)/(P-A);
   if(z!==b)throw Error("closed form");
   if(d===3)closed.push([p,Number(n),Number(z)]);
  }
  countChecks++;
 }
}
console.log({countChecks,closed});

```
