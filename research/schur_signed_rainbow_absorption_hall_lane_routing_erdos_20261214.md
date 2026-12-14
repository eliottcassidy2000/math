# Many prescribed Schur donor colors fit in one signed upper layer

Uses [the donor-colored Cayley graph](https://github.com/eliottcassidy2000/math/commit/36e92dd62a56a47c3b1f55eec064c247b7cbe7ab) and [Marshall Hall's prescribed-differences theorem](https://doi.org/10.1090/S0002-9939-1952-0050579-7). Unlike the single-color matching capacity, the requests here may have arbitrarily mixed colors and may include repeated truncated colors.

## Guarantee

In a pure odd-order index-two tower, take one upper level of phase precision ell=min(k,s) and fix one lower gap 1≤r<ell. Put N=p^(ell−1). For **any** list of at most (N−N/p)/2 lower donor classes at that gap, simultaneously assign them disjoint upper pairs. Every donor is taken at most once; identical truncated colors are permitted. When r=ell−1 there is only one color and this bound is exact. For shorter gaps the result is a lower bound for the worst-case capacity, not a claim of sharpness. Requests from different gaps are not treated.

The graph splits into p^(r−1) components. Divide phases in each component by p^(r−1) after subtracting the shared residue representative. This gives phases modulo M=p^(ell−r)=pP with P=p^(ell−r−1). A color v prescribes differences in (1+pv)μ_(p−1) mod M. Each ordered pair of distinct residue lanes L,R mod p therefore offers exactly one displacement δ_v(L,R), because the Teichmüller roots reduce bijectively to nonzero residues. Write lanes as L+pu and R+pw, with u,w in Z/P. The donor wants w−u=d_v=(δ_v+L−R)/p mod P.

## Pair lane banks, then use a shared reserve lane

For any P requested shifts between fixed lanes, a fill exists iff their sum is zero in Z/P. Necessity sums both endpoint lists; sufficiency is Hall's theorem on prescribed differences in a finite abelian group. Thus P−1 arbitrary shifts fit: append the negative of their sum, realize all P, then delete the auxiliary pair. Translating both lane coordinate lists by the same amount places the unused endpoint of the left lane wherever desired.

If P=1, a component is a p-clique of a single color and accepts (p−1)/2 requests. Otherwise P≥p. Split lanes 1,...,p−1 into (p−1)/2 disjoint lane pairs. Give each pair P−1 requests by the previous paragraph and one extra request using the left lane's unused endpoint and reserve lane 0. First prescribe distinct endpoints in lane 0 for these extra requests; for each one its left endpoint is now uniquely determined by its requested shift. Translate its Hall bank so the free left endpoint is exactly that point. The right lane's unused endpoint need not be coordinated. We thus accept (p−1)P/2 requests per component, and multiplying by p^(r−1) gives the claim. Shorter lists can be padded with dummy requests and the corresponding pairs discarded.

The resulting bound is a fraction (p−1)/p of the trivial upper capacity N/2. The bank fill criterion also singles out a genuine obstruction: a full *pair of fixed lanes* may fail solely from a nonzero sum of requested shifts. The reserve lane avoids that obstruction without confusing it with a failure in the unrestricted graph.

## Literal finite replay of the routing

Checks 600 synthetic phase configurations, including repeated colors. The small search implements only Hall's finite bank fill, not a search over the entire colored graph. No synthetic delay is asserted for the replay primes.
```js
const mod=(x,n)=>(x%n+n)%n;
function pow(b,e,m){let a=1;for(;e;e=Math.floor(e/2),b=b*b%m)if(e%2)a=a*b%m;return a;}
function hall(d,P){
 const usedA=new Set, usedB=new Set, xs=[];
 function f(i){
  if(i===P)return true;
  for(let x=0;x<P;x++){const y=mod(x+d[i],P);if(usedA.has(x)||usedB.has(y))continue;
   usedA.add(x);usedB.add(y);xs.push(x);
   if(f(i+1))return true;
   xs.pop();usedA.delete(x);usedB.delete(y);
  }return false;
 }
 if(!f(0))throw Error("Hall");
 return xs;
}
function bank(p,P,colors){
 const M=p*P,q=(p-1)/2,seen=new Set;
 const delta=(c,L,R)=>mod((1+p*c)*pow(mod(R-L,p),P,M),M);
 let at=0;
 function check(x,y,c){
  const d=mod(y-x,M);
  if(delta(c,x%p,y%p)!==d||seen.has(x)||seen.has(y))throw Error("invalid pair");
  seen.add(x);seen.add(y);
 }
 for(let j=0;j<q;j++){
  const L=2*j+1,R=2*j+2;
  const cs=colors.slice(at,at+P-1);at+=P-1;
  const ds=cs.map(c=>(delta(c,L,R)+L-R)/p);
  ds.push(mod(-ds.reduce((a,b)=>a+b,0),P));
  const vec=hall(ds,P);
  const c=colors[at++],d=delta(c,L,0);
  const x0=mod(p*j-d,M),u0=(x0-L)/p,trans=mod(u0-vec[P-1],P);
  for(let i=0;i<P-1;i++){
   const u=mod(vec[i]+trans,P);check(L+p*u,R+p*mod(u+ds[i],P),cs[i]);
  }
  check(x0,p*j,c);
 }
 if(at!==colors.length||seen.size!==2*at)throw Error("wrong count");
}
let seed=71;
for(const p of [3,5,7])for(let trial=0;trial<200;trial++){
 const P=p,q=(p-1)/2;
 const c=Array.from({length:q*P},()=>((seed=(48271*seed)%2147483647)%P));
 bank(p,P,c);
}
console.log("600 synthetic phase configurations");
```
