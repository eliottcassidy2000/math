# Largest-clock tooth chart for arbitrary joint contact masks

2026-12-25. Extends [the exact pair-gain compiler](https://github.com/eliottcassidy2000/each-problem/commit/c16b4eeaed772ca4e5d475b3cf0748e0004bffe5) and [deep gcd sheet residual](https://github.com/eliottcassidy2000/each-problem/commit/55aa9d2e242974ad81304b2604791f13da854304). The question is literal joint contact at radius 1/14, not an independent-product estimate or an unrestricted lonely runner proof.

Let the distinct positive integer speeds be A>b_1>...>b_r and first divide by their collective gcd g. Work in t'=gt modulo the common period 1; hence A means the largest reduced speed. Let D_b={t:||bt||<1/14}. For every anchor tooth j=0,...,A-1 there is **at most one tooth of each other speed that can intersect it**, even if their individual gcds differ. The only possible index is k_i=nearest integer to b_i j/A. This follows from positive intersection requiring

    |b_i j-A k_i| < (A+b_i)/14 <= A/7,

which is strictly less than half the spacing A in the numerator. Thus a nearest-integer tie cannot be a contact.

For each j retain signed gains delta_i=b_i j-A k_i. Drop a row if any required pair fails its displayed strict inequality. Otherwise the all-contact intersection is exactly

    L=max{(14j-1)/(14A), (14k_i-1)/(14b_i) : 1<=i<=r},
    R=min{(14j+1)/(14A), (14k_i+1)/(14b_i) : 1<=i<=r}.

It is nonempty iff L<R. All intervals are open; when clipping to a closed carrier interval keep the corresponding endpoint inclusion for each original strict wall. Rows have disjoint interiors (distinct anchor teeth). Shift by integer periods at the seam; original time length is divided by g. Thus the joint contact bank has at most A rows per reduced period, enumerated in O(r A) arithmetic operations rather than expanding the lcm grid. Using rational endpoints avoids even allocating that grid. Any clipped local interval is exact by full periods plus two fractional periods. In particular this works for triple contacts and every larger fixed number of runners.

## Pair gains and the third contact

The first pair (A,b) can be further sparsely enumerated by delta=bj-Ak with d=gcd(A,b), |delta|<(A+b)/14, d|delta. Its row is j=j0+(A/d)t for t=0,...,d-1, where j0 solves (b/d)j0=delta/d mod A/d. If a third speed c is included and the collective gcd of A,b,c is one, epsilon=cj-A l satisfies

    epsilon = c j0 mod A/d,
    |epsilon| < (A+c)/14,
    |b epsilon-c delta| < A(b+c)/14.

Conversely each such epsilon gives a unique j mod A, since gcd(c,d)=1 and t is determined by c t=(epsilon-c j0)/(A/d) mod d. Then k and l are integers with the indicated exact gains. The signed gain of the non-anchor pair is c k-b l=(b epsilon-c delta)/A. All three strict pair inequalities imply a positive common interval by the interval Helly property: the maximum left endpoint is below the minimum right endpoint. This is an exact sparse third-contact compiler using the two gain coordinates and one lattice congruence, with no expansion of A*b*c or lcm(A,b,c). It preserves both the endpoint owners and the compatibility condition missing from independent pair masses. For more than three speeds the largest anchor chart above works with no extra congruence machinery.

The same chart gives the entire **named contact mask histogram conditional on being inside an anchor tooth**: retain all individual contact intervals clipped to that tooth, sort their 2r endpoints, and sweep while storing the actual live-speed set. There are at most 2r+1 positive-length subintervals per tooth. Point endpoint statuses can be recovered separately by strict tests; they are not inferred from an adjacent open cell. This is an exact O(r A log(r+1)) local mask compiler. To count a global nonempty mask, assign its points to the largest live speed, and use the corresponding anchor sweep with larger-speed intervals also clipped; for larger speeds a tooth can meet more than one, so either process their actual clipped interval events or do ordinary global endpoint sweep. The efficient statement here is for conditional masks anchored at the largest speed overall.

## Exact replay

All 9,880 triples with largest speed at most 40 and 1,000 deterministic 4--6 speed tests were replayed against an independent sweep of all true endpoints. Total 10,880 cases, 27,872 nonempty split rows. The grid Q=14 lcm(reduced speeds) below is only an exact denominator; the compiler never allocates Q cells. The direct control sorts endpoints and tests the midpoint of each resulting cell.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function bank(s){
 let g=s.reduce(gcd),v=s.map(x=>x/g).sort((a,b)=>b-a),A=v[0],
 Q=14*v.reduce((a,b)=>a/gcd(a,b)*b,1),I=[];
 for(let j=0;j<A;j++){
   let l=(14*j-1)*(Q/(14*A)),r=(14*j+1)*(Q/(14*A));
   for(const b of v.slice(1)){
     let k=Math.floor((2*b*j+A)/(2*A)),delta=b*j-A*k;
     if(14*Math.abs(delta)>=A+b){l=r;break}
     l=Math.max(l,(14*k-1)*(Q/(14*b)));
     r=Math.min(r,(14*k+1)*(Q/(14*b)));
   }
   if(l<r)for(let sh of [-Q,0,Q]){
     let L=Math.max(0,l+sh),R=Math.min(Q,r+sh);if(L<R)I.push([L,R])
   }
 }
 I.sort((a,b)=>a[0]-b[0]);return {Q,I,v}
}
function direct(s,Q){
 let e=new Set([0,Q]);
 for(let b of s)for(let j=0;j<b;j++)for(let sign of [-1,1]){
   let x=(14*j+sign)*(Q/(14*b));e.add((x+Q)%Q)
 }
 let a=[...e].sort((a,b)=>a-b),I=[];
 for(let i=1;i<a.length;i++){
   let l=a[i-1],r=a[i],m=l+r,
   ok=s.every(b=>{let z=(b*m)%(2*Q);return 7*Math.min(z,2*Q-z)<Q});
   if(ok){if(I.length&&I.at(-1)[1]===l)I.at(-1)[1]=r;else I.push([l,r])}
 }
 return I
}
let count=0,rows=0;
function check(s){
 let z=bank(s),d=direct(z.v,z.Q);
 if(JSON.stringify(d)!==JSON.stringify(z.I))throw Error("mismatch");
 count++;rows+=z.I.length;
}
for(let a=3;a<=40;a++)for(let b=2;b<a;b++)for(let c=1;c<b;c++)check([a,b,c]);
let seed=17,rnd=n=>(seed=(seed*48271)%2147483647)%n;
for(let t=0;t<1000;t++){
 let k=4+rnd(3),s=new Set();while(s.size<k)s.add(1+rnd(24));check([...s])
}
if(count!==10880||rows!==27872)throw Error("census mismatch");
console.log(count,rows);
```

Archive links: [THM-1178 endpoint-owner quantum and connected nerve](https://github.com/eliottcassidy2000/math/commit/5267f9a8281e5bedcc49c42ce3940bbb75b8169d), [March two-prime Vandermonde](https://github.com/eliottcassidy2000/math/commit/25155afa4b2099c7e80367009c7b0e8de3f83a95), [clipped CRT and middle-site distinction](https://github.com/eliottcassidy2000/math/commit/d572ccd886230dccd9914ae7da4d472fe085ce90). The common move is keeping the literal residue gain and endpoint clip, then charging a joint obligation. A faster exact finite read does not prove every carrier has a survivor.