# Seven bits recover the prime-edit parity of a minimum fence tree

This extends [Euler's high-edit inventory](https://github.com/eliottcassidy2000/math/blob/6568c50c61d9da46db22d4d8c01a2d6b4b9590c4/research/euler-gilbreath-minimum-fence-high-edit-inventory-law.md) and the [named Kirchhoff factorization](https://github.com/eliottcassidy2000/math/blob/fefad9ee11bf2bc8f1390f56d278574f3f95af43/research/gilbreath-minimum-fence-spanning-tree-count-and-seam-law.md). Keep the parity of *how many* tree edges edit each prime, not the indicator of ever moving. All results concern CRT fences for the span-200 template, not actual prime blocks.

Let L={37,41,47,53,61,67,71}. For a uniform minimum tree let B be the parity vector from its weight-two edges alone. Every edge contributes two entries of L, so B has even sum. Omit 71 and read the other six bits in order 37,41,47,53,61,67. The exact law is
```
Pr(B=b) = (1 + (-1)^b37 / 2 - (-1)^b47 / 73758720) / 64.
```
Specifically, 61 of 63 nonconstant Fourier characters vanish. Prime 37 has odd probability 1/4. The 47-bit has only the indicated tiny bias, but is not independent of the 37-bit: the product character has mean zero, unlike the product of their means. The other four reduced coordinates are jointly uniform and independent of those two. The within-sheet total variation from uniform is exactly 1/4.

Let H be the high-edge parity when taking the first listed alternative in each of Euler's two variable rows. The support of H is {7,11,13,17,19,43,61,71}. Let d3={61,71} and d10={17,23,31,41,43,67}, written as binary masks. The total parity is exactly H+B+I3 d3+I10 d10, with independent Bernoulli(2/3) choices I3,I10 independent of B. Because both shifts leave 37 and 47 untouched, the seven-coordinate read consisting of the six low coordinates **after subtracting H** plus the 17-bit **after subtracting H** has the displayed six-bit law independently of the weight-ten flag. It recovers the entire parity: outside L read H+I10 d10, and inside L recover 71 from evenness of the corrected low contribution. In contrast I3 is independent of the *entire* total parity and cannot be detected even with all prime labels. All 128 output masks occur, so no six-bit arbitrary/adaptive exact read can recover the total mask. This is the distinction between a current parity, a named edit inventory, and the particular tree.

## Proof and replay

Use the Kruskal product. For each marked subset S of primes, give edge e the signed weight (-1)^|S∩mask(e)|. The weighted matrix-tree theorem computes the numerator of the Fourier character expectation for each independent component, including cancellation; their denominators are the unsigned cofactors. On the full 24-bank, the cofactor vanishes for intersections of size one or two up to complement (prime relabeling). All remaining characters except the three named below have a zero factor in the five-bank product. The decisive remaining cofactors are the 10-bank's 64,32,8,0 for the empty, 37,47,37+47 reads and the 18-bank's 35846737920,35846737920,-3888,-3888 respectively. **The code below tests all characters**, so no assumed independence or marginal-only argument is needed.

Replay after the [61-fence census](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md), with its A,P,D:
```js
function det(a){let b=1n,s=1n;for(let k=0;k<a.length-1;k++){let j=a.findIndex((r,i)=>i>=k&&r[k]!==0n);if(j<0)return 0n;if(j!==k){[a[k],a[j]]=[a[j],a[k]];s=-s}let v=a[k][k];for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++)a[i][j]=(a[i][j]*v-a[i][k]*a[k][j])/b;b=v;}return s*(a.at(-1)?.at(-1)??1n)}
function odd(x){let t=0;for(;x;x&=x-1)t^=1;return t}
function cof(g,m){const n=g.V.length,L=Array.from({length:n},()=>Array(n).fill(0n));for(let [i,j,y] of g.E){const b=odd(m&y)?-1n:1n;L[i][i]+=b;L[j][j]+=b;L[i][j]-=b;L[j][i]-=b}return det(L.slice(1).map(r=>r.slice(1)))}
const bit=p=>1<<P.indexOf(p);
const E=[];
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)
 if(D[i][j]===2)E.push([i,j,P.reduce((m,p,k)=>m|((A[i][k]!==A[j][k])<<k),0)]);
const G=components(2).filter(V=>V.length>1).map(V=>({V,E:E.filter(([a,b])=>V.includes(a)&&V.includes(b)).map(([a,b,m])=>[V.indexOf(a),V.indexOf(b),m])}));
const six=[37,41,47,53,61,67];
const read=i=>six.reduce((m,p,k)=>m|((i>>k&1)*bit(p)),0);
const F=Array.from({length:64},(_,i)=>G.reduce((a,g)=>a*cof(g,read(i)),1n));
if(F[0]!==209225404778491938192721182720n||F[1]*2n!==F[0]||F[4]*73758720n!==-F[0]
 ||F.some((a,i)=>!(i===0||i===1||i===4)&&a!==0n))throw Error("Fourier spectrum");
```

Related operators: the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps marked seam maps, the [Catalan seam cube](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/fermat_64_seam_tilings_27_frobenius_catalan_20261212.md) needs a specified coordinate map (here the six actual prime bits), and the [centered Paley path law](https://github.com/eliottcassidy2000/math/blob/89ee4477ead10900a63fb638737e2ad430a30870/research/gauss-paley-centered-hamilton-mod-four-exact.md) similarly pairs binary contributions without claiming equality of full counts. These are operators and comparisons, not numerical identifications.
