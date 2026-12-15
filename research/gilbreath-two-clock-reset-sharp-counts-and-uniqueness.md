# The two-clock reset is shortest and unique

The [finite census](https://github.com/eliottcassidy2000/each-problem/commit/6539e4f4e04c3ec5414a7e0e9745dd9debd7ac7f) conjectured a unique shortest reset for two coprime centers. The [Euclidean compression](https://github.com/eliottcassidy2000/math/blob/d0215e991ba2733cf079caf86046052bef9ae983/research/weil-gilbreath-two-clock-euclidean-compression.md) proves that the sorted word of ticks below the first common tick is a reset. Here are the two missing lower bounds and the uniqueness argument. For coprime 1≤a<b, **every reset uses at least b−1 folds at a and a−1 folds at b.** The clock word uses exactly these counts and is the unique word of length a+b−2. Normalize by gcd and reverse the word if using chronological register updates rather than address-map application.

## Two circle coverings force the individual counts

A reset maps the integer interval [0,b] to two adjacent integers. The same continuous fold composition maps the real interval onto the real interval I between them: intervals stay intervals under an absolute-value fold, and their two endpoints after each fold can be computed from the previous integer endpoints. The full integer image has the same endpoints.

For a starting real x write the final value as |x−S(x)|. Start S=0 and, at a fold of size c, change S by +c if S<x and by −c if S>x. At equality either sign works for that update. This gives the required formula by induction. If the word uses n_a copies of a and n_b copies of b, write S=ia+jb. Then
```
i ∈ {−n_a, −n_a+2, …, n_a},
j ∈ {−n_b, −n_b+2, …, n_b}.
```
On the circle modulo 2b, jb is the fixed class n_b b. Thus every starting x in [0,b] lies in one of the at most n_a+1 translates of ±I by ia+n_b b. This union on the circle is invariant under negation: the i-set and ±I are symmetric, and n_b b is its own negative. It therefore covers the *whole* circle. Each translate has measure at most two, because I has length one. Thus 2b≤2(n_a+1). On the circle modulo 2a the same argument uses the initial subinterval [0,a]⊂[0,b], giving 2a≤2(n_b+1). The reductions use a fixed mark and count coverage, not the number of possible sign histories for any one x.

## One marked half-integer forces the order

A shortest reset cannot contain a redundant final fold. Its last fold strictly shrinks the interval, so its center lies in the interior and the resulting interval is [0,1]. At the sharp counts n_a=b−1, n_b=a−1, the signed centers ia+jb are unique for their pair of counts: if two representations agree, coprimality forces the differences of i and j to be multiples of b and a respectively. They are even differences and b,a cannot both be even, so the multiple is even. A nonzero multiple would give |Δi|≥2b and |Δj|≥2a, which is outside the two ranges.

Take x=b−a+1/2 in the original interval. Since all possible S have parity a+b, the only center within distance one of this x is S=b−a. It has the feasible representation
```
b−a = (b−1)a − (a−1)b.
```
Hence **every** a must move the signed center positively and **every** b must move it negatively. Starting at S=0 this forces a whenever S<x, and b whenever S>x; a half-integer x excludes ties. There is only one possible word with the sharp counts. The already proved merged-clock construction realizes those counts and so is that word. The argument fixes a marked address trajectory, not just the final width.

For example, at (a,b)=(5,13) this fixes the 16 folds without a shortest-path search. The replay checks the forced signed itinerary against the sorted clock word and its final interval on all 12,231 coprime pairs through cap 200.

## Archive routes

[Aligned GCD block steering](https://github.com/eliottcassidy2000/abstract-structures/blob/7c363c30e57c0888767e769fd2870f3c95577b88/translations/gilbreath/restricted-reflection-gcd-block-steering-and-cost.md) separates where a block ends from how long getting there takes. [The signed-square label shell](https://github.com/eliottcassidy2000/abstract-structures/blob/a4579bc7cf1250c5903eda7a047f734da2005dd2/translations/gilbreath/centered-gap-signed-square-label-shell.md) bounds coverage by counting actual output labels rather than histories. [The marked sign-run ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/96a8fca6f336c8ea40c4d69a4303e2cc299b7310/translations/absolute-shtuka/rational-spectrum-probe-sign-run-ledger.md) provides another case where an extremal equality forces the entire sign pattern. None of these establishes that the consecutive-prime driver supplies the uniquely shortest word.

```js
(function(){
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checked=0;
for(let b=2;b<=200;b++)for(let a=1;a<b;a++)if(gcd(a,b)===1){
 const x2=2*(b-a)+1,W=[];let S=0,na=0,nb=0;
 for(let i=0;i<a+b-2;i++){
  if(2*S<x2){S+=a;na++;W.push(a);}else{S-=b;nb++;W.push(b);}
 }
 if(S!==b-a||na!==b-1||nb!==a-1)throw Error("signed itinerary");
 const order=[];for(let t=a;t<a*b;t+=a)order.push([t,a]);for(let t=b;t<a*b;t+=b)order.push([t,b]);order.sort((x,y)=>x[0]-y[0]);
 if(String(W)!==String(order.map(x=>x[1])))throw Error("clock mismatch");
 let l=0,h=b;
 for(const c of W){const u=Math.max(Math.abs(l-c),Math.abs(h-c));l=l<=c&&c<=h?0:Math.min(Math.abs(l-c),Math.abs(h-c));h=u;}
 if(l!==0||h!==1)throw Error("image");
 checked++;
}
return checked;

})();
```
