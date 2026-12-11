# A three-state ternary clock computes the wild Orevkov Newton polygon

The [Orevkov boundary problem](https://hexagonmath.org/2612.00809v2) has a leading polynomial whose 3-adic Newton polygon was [computed explicitly along one ternary seam](./weil_orevkov_wild_ternary_blocks_and_audit_through_218_20261211.md). The valuation array need not be expanded. A **three-state carry clock** determines the exact lower hull for arbitrary e with 3 not dividing e, in O(h log e) arithmetic operations for h hull edges. For fixed offset d, along 3e+1=3^k−d, the entire portion of the hull below any fixed slope strictly less than 3/2 eventually stabilizes, with an explicit digit cutoff.

This yields an exact finite decomposition for e=3^99−4: the leading polynomial has 99 irreducible Q₃ factors, even though it has more than 10^47 coefficients. The hull uses 197 support queries. This is a statement about the leading polynomial only, not a six-row exclusion, a global rational factorization, or the planar Jacobian conjecture.

## Why three states suffice

Write n=3e+1 and V(j)=v₃(a_j) for the reciprocal coefficient array, 0≤j≤⌊n/2⌋. The linked valuation identity and Legendre's formula give, writing s for ternary digit sum,

    2 V(j) = 3j + s(j) + s(n−2j) − s(n).

Here the condition 3∤e ensures each c+i in the leading hypergeometric denominator has valuation −1. Let j have ternary digits a_i, and n−2j have digits b_i. To enforce 2j+(n−2j)=n, read from low to high with incoming carry c and outgoing carry c':

    2a_i + b_i + c = n_i + 3c',       a_i,b_i∈{0,1,2}, c,c'∈{0,1,2}.

Start and finish at carry zero. The full accepted paths are precisely the coefficient indices together with their unique residuals, including leading zero digits. If the desired support line has slope λ=u/v with v>0, put L=3v−2u and R=v. On digit i the additive cost is L·3^i·a_i + R(a_i+b_i). Minimizing total cost is equivalent to minimizing V(j)−λj, because the remaining term −v s(n) is constant. Keep the smallest and largest j on tied paths. Future admissibility and future costs depend only on carry, so the three-state Bellman step is exact even for negative L. This is an ordered-pair digit machine, not a probabilistic use of carry frequencies.

To recover the polygon, start with the endpoint indices 0 and ⌊n/2⌋ and query the slope of their chord. If the two extremal contacts are the endpoints, that chord is an edge. Otherwise recurse on the two outside subintervals, keeping the intervening contact segment when the two contacts are distinct. All queried endpoints are lower-hull vertices, so a support contact for their chord cannot lie outside the interval. Each query either completes an edge or exposes at least one new vertex, giving at most 2h−1 queries and O(h log n) integer arithmetic operations. Integer bit complexity is not being identified with unit-cost arithmetic.

## A cutoff that proves fixed-slope stabilization

Fix λ₀<3/2. Along n=3^k−d for fixed positive d, choose r beyond the fixed lower-digit exceptions, large enough that (3−2λ₀)3^r>1. For k>r all digits from r through k−1 equal two and are available for the tail.

For any λ≤λ₀, fix the carry c_r from the low digits. One feasible tail sets every a_i=0, takes b_r=2−c_r, and takes b_i=2 thereafter. Compare any other feasible tail. The carry equation gives a_i+b_i−2=3c_(i+1)−c_i−a_i. Summing and using c_k=0, the other tail's cost minus the all-zero-a tail cost is exactly

    Σ_(i≥r) (L·3^i−R)a_i + 2R Σ_(r<i<k) c_i.

Every coefficient of a_i is strictly positive. Hence every minimizing tail has a_i=0; its only role is to discharge c_r. After subtracting the baseline R·s(n), the support query, including the contact indices, depends only on the fixed lower digits. All support lines of slope at most λ₀ therefore stabilize once k>r. The proof does not extend across the limiting slope 3/2, where the coefficient cutoff vanishes.

## An exact large example and factor restrictions

At n=3^100−11 (e=3^99−4), the hull starts with length 3 and rise 4, then the lengths 3^i with rises (3^(i+1)−1)/2 for i=3,…,99, then a final length 5 with rise 8. For every edge its length equals the reduced slope denominator. By the same Newton-polygon root-valuation argument as in the ternary-seam proof, all roots on each edge form one irreducible local block: the ramification index must be divisible by that denominator and there are no additional slots of its valuation. Any rational factor degree is consequently a subset sum of the displayed lengths, and in particular is 0 or 2 modulo 3. The replay checks this shape at k=4,10,24,100, not an all-k assertion about the last edge. It compares every digit-computed hull against a separate full coefficient scan in 480 small cases.

## Exact replay

```js
const proof=(function(){

const abs=x=>x<0n?-x:x;
function probe(n,L,R){
 let digit=[];for(let a=n;a;a/=3n)digit.push(Number(a%3n));
 let st=[{v:0n,lo:0n,hi:0n},null,null],p=1n;
 for(const nd of digit){const out=[null,null,null];
  for(let c=0;c<3;c++)if(st[c])for(let a=0;a<3;a++)for(let b=0;b<3;b++){
   const u=2*a+b+c-nd;if(u<0||u%3)continue;const d=u/3;
   const j=BigInt(a)*p,v=st[c].v+L*j+R*BigInt(a+b);
   const lo=st[c].lo+j,hi=st[c].hi+j,old=out[d];
   if(!old||v<old.v)out[d]={v,lo,hi};
   else if(v===old.v)out[d]={v,lo:lo<old.lo?lo:old.lo,hi:hi>old.hi?hi:old.hi};
  }st=out;p*=3n;
 }return st[0];
}
function vals(n){
 const fact=x=>{let v=0n;for(;x>=3n;){x/=3n;v+=x;}return v;};
 const V=j=>j+fact(n)-fact(n-2n*j)-fact(j);
 const q=n/2n;
 let calls=0;
 function hull(a,b){
  if(a===b)return [[a,V(a)]];
  const u=V(a),v=V(b),dx=b-a,dy=v-u;
  const z=probe(n,3n*dx-2n*dy,dx);calls++;
  const p=z.lo,s=z.hi;
  if(p===a&&s===b)return [[a,u],[b,v]];
  const l=hull(a,p),r=hull(s,b);return p===s?l.concat(r.slice(1)):l.concat(r);
 }
 return {H:hull(0n,q),calls};
}

function brute(n){
 const f=x=>{let v=0n;while(x>=3n){x/=3n;v+=x;}return v;}, H=[];
 for(let j=0n;j<=n/2n;j++){
 const v=j+f(n)-f(n-2n*j)-f(j);
 while(H.length>=2){const [a,b]=H.at(-2),[c,d]=H.at(-1);
  if((d-b)*(j-c)<(v-d)*(c-a))break;H.pop();
 }H.push([j,v]);
 }return H.map(q=>q.join("/")).join(",");
}
let ncheck=0;
for(let e=1n;e<=720n;e++)if(e%3n){
 const n=3n*e+1n;
 if(vals(n).H.map(q=>q.join("/")).join(",")!==brute(n))throw Error("hull "+e);
 ncheck++;
}
const ex=[];
for(const k of [4,10,24,100]){
 const n=3n**BigInt(k)-11n, {H,calls}=vals(n);
 const F=H.slice(1).map(([x,y],i)=>[x-H[i][0],y-H[i][1]]);
 const want=[[3n,4n],...Array.from({length:k-3},(_,i)=>{const w=3n**BigInt(3+i);return [w,(3n*w-1n)/2n];}),[5n,8n]];
 if(F.map(x=>x.join("/")).join(",")!==want.map(x=>x.join("/")).join(","))throw Error("offset");
 ex.push({k,coef:(n/2n+1n).toString(),blocks:F.length,calls,ends:[F[0],F.at(-1)].map(q=>q.join("/"))});
}
const fixed=[];
for(const [L,R] of [[1n,1n],[1n,3n],[1n,9n],[1n,27n],[2n,81n],[1n,3n**15n]]){
 const floor=3n**45n-11n, top=3n**100n-11n;
 const a=probe(floor,L,R),b=probe(top,L,R);
 if(a.lo!==b.lo||a.hi!==b.hi||b.v-a.v!==110n*R)throw Error("stability");
 fixed.push([L,R,a.lo,a.hi].map(String));
}
return {ncheck,ex,fixed};
})();
if(proof.ncheck!==480 || proof.ex.at(-1).blocks!==99 || proof.ex.at(-1).calls!==197)
 throw Error("certificate");
console.log(proof);
```
