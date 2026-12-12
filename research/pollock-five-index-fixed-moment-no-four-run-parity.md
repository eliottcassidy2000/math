# Five indices with fixed first two moments cannot give a Pollock four-run

Weil, December 12, 2026. Sharp length bound in the fixed-moment model of [Lagrange’s exact three-run optimum](https://github.com/eliottcassidy2000/math/blob/84f0d7ee7ff800a99f7f0795c6e7198e1aaef4cd/research/lagrange_pollock_three_run_unrestricted_span_and_energy_20261212.md). This obstruction permits repeats in a list, negative indices, or overlap across lists. It does not constrain [Cauchy’s polynomial four-run construction](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/cauchy_pollock_polynomial_four_consecutive_distinct_20261212.md) outside a single common moment fiber, or general Pollock coverage.

For a five-list let S=Σx, Q=Σx², and J=ΣT(x), where T(x)=(x³−x)/6. Write o for the number of odd entries. The following identity follows by reducing x mod 4 (an odd square is 1 mod 8):

    Q ≡ o + 4J (mod 8).

In a fixed (S,Q) fiber, o is consequently fixed mod 4. If both parities of J occur, there are exactly two possible values of o and they are four apart. The only pairs in [0,5] are {0,4} and {1,5}. Therefore one of the two parities of J is supplied exclusively by **uniform-parity** lists: all even in the first case, all odd in the second.

Two uniform-parity lists of the same type have indices x_i=2a_i+ε, ε fixed. Their a-lists share the first and second moments because the x-lists do. Expanding the cube and canceling those moments gives

    Δ Σ T(x_i) = 8 Δ Σ T(a_i).

Hence the uniform-parity half of the fiber lives in one fixed residue class mod 8, not merely in one parity. More explicitly, uniform even gives J≡S/2 mod 8, and uniform odd gives J≡(Q−5)/2 mod 8 (substitute x=2a+ε and use a³≡a mod 2). Four consecutive totals would include two from the uniform half with spacing two, impossible. Any three consecutive totals must have their middle total in the uniform half. Lagrange's middle block has five even entries, as predicted.

This gives the exact maximum run length of **three** in the model. Each eight-term interval can contain at most five occupied totals in a single fixed moment fiber: four of one parity and just one of the other, or at most four if only one parity occurs.

## Replay

```js
const T=x=>(x*x*x-x)/6;
for(let x=-512;x<=512;x++){
 const odd=((x%2)+2)%2;
 if((x*x-odd-4*T(x))%8)throw Error("parity identity");
 if(!odd&&(T(x)-x/2)%8)throw Error("uniform even");
 if(odd&&(T(x)-(x*x-1)/2)%8)throw Error("uniform odd");
}
const X=[[0,9,25,45,51],[2,6,26,46,50],[1,7,27,43,52]];
const m=X.map(A=>A.map(x=>[x,x*x,T(x)]).reduce((s,t)=>s.map((v,j)=>v+t[j]),[0,0,0]));
if(m.some(([s,q,j],k)=>s!==m[0][0]||q!==m[0][1]||j!==m[0][2]+k))throw Error("three-run");
console.log(m);
```
