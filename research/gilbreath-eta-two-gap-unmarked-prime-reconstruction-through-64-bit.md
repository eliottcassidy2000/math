# Two eta gaps recover the three prime values, with no prime mark

Let Q(p)=(p²−1)/24 for primes p>3. The pair
```
(Q(q)−Q(p), Q(r)−Q(q))
```
is **injective on ordered consecutive-prime triples 3<p<q<r<2^64**. The only external computational input is the published maximal-gap range; the rest reduces to an exact small sieve and a rational-separation lemma. This uses two entries of the *first transformed difference row*, not two arbitrary deep cells or one deep apex.

One eta gap is not enough: (7,11) and (17,19) are both consecutive prime pairs and both have transformed gap 3.

## Separation lemma

For an increasing triple of odd positive integers write g=q−p, e=r−q and scale the two observed gaps by 24:
```
A=g(2p+g),      B=e(2p+2g+e).
```
For a second triple with gaps u,v yielding the same pair (A,B),
```
A (e/g−v/u) = v(u+v)−e(g+e).
```
When all four gaps are at most G, the right side has absolute value at most 2G², since the individual products are nonnegative. If the two ratios differ, their cross-product eu−vg is a nonzero multiple of 4 (all gaps even). So the left side has magnitude at least 4A/(gu) ≥ 8p/G. A collision of distinct ratios therefore requires p≤G³/4 for **each** of the two candidate triples. If the ratios agree, write ρ=e/g=v/u. Then
```
g² = (B−ρ A)/(ρ(1+ρ)),     p=(A/g−g)/2.
```
The positive g is unique, so the triples agree. In particular there are no collisions with even one start above G³/4 under the common gap cap.

At p>G³/2 one can recover ρ without factoring A. The identity B/A−ρ=e(g+e)/A bounds the error by G²/(pg). The reduced denominator b of ρ is at most g/2, so this error is <1/(2b²). [Legendre's continued-fraction criterion](https://web.math.pmf.unizg.hr/~duje/pdf/bernadinduje.pdf#page=1) makes ρ a convergent of the observed ratio B/A. Test these convergents in the two explicit inverse equations and the gap constraints. Below that threshold one can instead try the positive even g≤G dividing A, solve for p, and test the positive square (p+g)²+B. Consecutivity is part of the scope of the full 64-bit conclusion.

## Exact bootstrap through 2^64

The [fully analyzed prime-gap data](https://primegap-list-project.github.io/fully-analyzed/) and [Nyman's maximal-gap records](https://primerecords.dk/primegaps/maximal.htm) give G=1550 when both endpoints are below 2^64, and G=282 at starts below 10^9. The first bound puts both starts at most 930,968,750; their remaining two primes still lie below 10^9. Using G=282 lowers both starts to 5,606,442. Sieve once past this cutoff to complete every triple and measure only the relevant gap maximum at each iteration:
```
candidate start cutoff     max gap seen     next cutoff
5,606,442                  154              913,066
913,066                    114              370,386
370,386                    112              351,232
351,232                     86              159,014
159,014                     86              159,014
```
Exactly 14,597 triples remain; all have distinct ordered observations. The bootstrap bounds **both** putative competitors, so no comparison to candidates outside the last cutoff is missing.

```js
const top=5606442,N=top+2000,mark=new Uint8Array(N+1),P=[];
for(let n=2;n<=N;n++)if(!mark[n]){
 if(n>3)P.push(n);
 if(n*n<=N)for(let j=n*n;j<=N;j+=n)mark[j]=1;
}
let T=top;const trace=[];
while(true){
 let G=0;
 for(let i=0;i+2<P.length&&P[i]<=T;i++)G=Math.max(G,P[i+1]-P[i],P[i+2]-P[i+1]);
 const next=Math.min(T,Math.floor(G**3/4));trace.push([T,G,next]);
 if(next===T)break;
 T=next;
}
if(JSON.stringify(trace)!==JSON.stringify([[5606442,154,913066],[913066,114,370386],[370386,112,351232],[351232,86,159014],[159014,86,159014]]))throw Error("cap census");
const seen=new Set();
for(let i=0;i+2<P.length&&P[i]<=T;i++){
 const [a,b,c]=P.slice(i,i+3),k=[(b-a)*(b+a),(c-b)*(c+b)].join();
 if(seen.has(k))throw Error("two-gap collision at "+a);
 seen.add(k);
}
if(seen.size!==14597)throw Error("triple census");
```

## Density-one version without a maximal-gap conjecture

On starts in [X,2X], take G=floor(X^(1/3)). The sum of each of the first two gaps over these starts telescopes to O(X), and there are order X/log X starts by the prime number theorem. Thus all but O(log X/X^(1/3)) of starts pass the gap cap. Every passing triple is reconstructed uniquely among witnesses under that cap, and continued fractions apply for large X. If the **whole transformed first-difference row** is available, one reconstructed prime fixes its absolute square; add the observed squared gaps successively and take positive square roots. This gives every input and every original positive-depth cell in that block, with no supplied numeric prime mark and no depth loss.

This has a different observation cost from the [shared sparse marks for deep cells](https://github.com/eliottcassidy2000/math/blob/5982db16688ec19353ca485f9abb842d379f3cc4/research/gilbreath-eta-central-density-one-square-root-pascal.md) or [one deep unmarked apex on a finite menu](https://github.com/eliottcassidy2000/math/blob/93b62c15a487de7cea71af6d8dc7b31dc21dde27/research/littlewood-gilbreath-eta-apex-blind-start-wheel-decoder.md). Requiring the fresh first row is a real restriction. Compare the [deep-row no-stored-value method](https://github.com/eliottcassidy2000/math/blob/043d93a521e7f7b40f9cd15a07e737ab31b30810/research/gilbreath-eta-indexed-no-prime-value-marks.md), which instead knows the starting prime index and has a depth/density bound. The fresh-row inverse needs neither a starting index nor a numerical prime or gap mark. This is not a decoder for arbitrary unmarked deep cells and does not resolve the Gilbreath wall.
