# The all-prime width-18 plateau is sharp through fourteen gap moments

The [all-order Pascal barrier](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) predicts width 18 for orders 7 through 14, with 2,3 and the endpoint pinned. [Hadamard's order-seven witness](https://github.com/eliottcassidy2000/math/blob/566d45611e7316ff8fb38148da162954e959dc96/research/gilbreath-seventh-moment-sharp-width-eighteen-all-prime.md) starts the plateau. The exact pairs below complete it: each consists of two strictly increasing all-prime rows with the same gap moments through the indexed order, the same full comparison and parity sheet, and apices 1 and 3. The tails skip primes.

| Last matched order | Consecutive initial primes pinned | Common terminal prime |
|---:|---:|---:|
| 8 | 8 | 156,493 |
| 9 | 7 | 630,941 |
| 10 | 6 | 695,243 |
| 11 | 5 | 2,427,547 |
| 12 | 2 | 23,168,986,242,497 |
| 13 | 3 | 2,660,743 |
| 14 | 2 | 23,036,377,687 |

The integer threshold implies these are sharp widths, not smallest possible terminal primes. The difference on the top row is a 2-scaled order-m finite-difference packet, ending one position before the terminal. Taking forward differences adds one factor of 1−z to that packet, which annihilates gap moments of orders 0,…,m. Each corresponding top change is even. The verifier below checks every prime by trial division and reconstructs both whole triangles; it uses only exact integer calculations at these sizes.

```js

const data=[{"m":8,"A":[2,3,5,7,11,13,17,19,51059,62207,71843,73529,78839,79691,84731,88337,113327,156493],"B":[2,3,5,7,11,13,17,19,51061,62191,71899,73417,78979,79579,84787,88321,113329,156493]},{"m":9,"A":[2,3,5,7,11,13,17,182639,185069,219547,256301,349927,434261,505111,519301,567013,592219,630941],"B":[2,3,5,7,11,13,17,182641,185051,219619,256133,350179,434009,505279,519229,567031,592217,630941]},{"m":10,"A":[2,3,5,7,11,13,13217,43933,48779,63839,298759,354643,378241,430739,436127,480541,539111,695243],"B":[2,3,5,7,11,13,13219,43913,48869,63599,299179,354139,378661,430499,436217,480521,539113,695243]},{"m":11,"A":[2,3,5,7,11,170351,309899,388541,1052279,1122529,1322693,1454689,1712519,1767001,1854211,1876309,2371309,2427547],"B":[2,3,5,7,11,170353,309877,388651,1051949,1123189,1321769,1455613,1711859,1767331,1854101,1876331,2371307,2427547]},{"m":12,"A":[2,3,232239963091,696718990171,1363133970659,2283444971033,3392680962887,4620410977099,6037065029753,7563516020387,9291969032141,11115995985337,12940024031041,14872516995943,16817900973361,18883073962373,20975354979749,23168986242497],"B":[2,3,232239963091,696718990171,1363133970661,2283444971009,3392680963019,4620410976659,6037065030743,7563516018803,9291969033989,11115995983753,12940024032031,14872516995503,16817900973493,18883073962349,20975354979751,23168986242497]},{"m":13,"A":[2,3,5,41141,169633,386173,481639,557789,1127557,1208689,1498213,1549049,2204107,2237507,2277883,2335217,2488399,2660743],"B":[2,3,5,41143,169607,386329,481067,559219,1124983,1212121,1494781,1551623,2202677,2238079,2277727,2335243,2488397,2660743]},{"m":14,"A":[2,3,282007601,866031239,1731026741,2900021239,4345006417,6127019203,8123034721,9934010423,11347009757,13141018441,14621025637,16309014511,17998036841,19670976971,21364969511,23036377687],"B":[2,3,282007603,866031211,1731026923,2900020511,4345008419,6127015199,8123040727,9934003559,11347015763,13141014437,14621027639,16309013783,17998037023,19670976943,21364969513,23036377687]}];
const M=Math.floor(Math.sqrt(Math.max(...data.flatMap(z=>z.A.concat(z.B)))));
const bad=new Uint8Array(M+1), primes=[];
for(let i=2;i<=M;i++)if(!bad[i]){primes.push(i);for(let j=i*i;j<=M;j+=i)bad[j]=1;}
const isPrime=n=>n>=2&&primes.every(p=>p*p>n||n%p!==0);
function C(n,k){let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return x;}
for(const {m,A,B} of data){
 if(A.length!==18||B.length!==18||A[0]!==2||A[1]!==3||!A.concat(B).every(isPrime))throw Error("input");
 for(let i=0;i<18;i++){if(i&&!(A[i]>A[i-1]&&B[i]>B[i-1]))throw Error("order");const j=i-(16-m);if(B[i]-A[i]!== (j>=0&&j<=m?2*(-1)**j*C(m,j):0))throw Error("packet");}
 let a=A,b=B;
 while(a.length>1){
  const d=a.slice(1).map((x,i)=>x-a[i]),e=b.slice(1).map((x,i)=>x-b[i]);
  if(d.some((x,i)=>Math.sign(x)!==Math.sign(e[i])||(x-e[i])%2))throw Error("sheet");
  a=d.map(Math.abs);b=e.map(Math.abs);
 }
 if(Math.min(a[0],b[0])!==1||Math.max(a[0],b[0])!==3)throw Error("apex");
}

```

## Construction: choose the signed chamber before selecting primes

For orders 8–11 and 13, mark the two apex values and solve backward along the two right edges on matching sign choices; retain a coinciding prime terminal after filling the paired prime positions. For 12 and 14 the useful order is reversed. Search signed difference sheets on the **packet alone** until its signed apex coefficient is +2. Invert the proposed signs from an apex-zero **direction** to a top-row slope vector, at each free row choosing a positive first value large enough to dominate its cumulative signed increments. This yields the direction of a real chamber with zero apex change under scaling. Sample pairs of primes with the prescribed separations near the scaled direction, solve for the last entry with the exact signed apex linear form, then check every comparison. The large two entries in the table are computational witnesses, not lower bounds. The original primes 2,3 remain fixed while building the direction. This separates geometric feasibility of a chamber from primality screening.

## An all-order consequence stronger than just a search target

At the top of a plateau put m=2^k−2 and n=2^k+2, with k≥2. Fixing 2,3 and the endpoint leaves exactly m+1 free coordinates. The integer moment kernel is then rank one, generated by the contiguous packet z²(1−z)^m. On a common sign sheet, an apex difference exactly two forces its top multiplier to be ±2: top parities make it an even integer, and it must divide the apex difference. The last free positions therefore form a twin-prime pair. The larger prime in that pair must exceed the largest displacement inside its rows, namely at least 2 binom(m,floor(m/2)), since both rows are increasing and all their corresponding entries before that last free position are below that pair's upper member. This tends to infinity. **Thus all-prime sharp-width apex-1/3 aliases at infinitely many of these plateau endpoints would imply infinitely many twin primes.** The finite plateaus established here give no such infinitude.

The transfer uses [named moment packets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), [comparison signs on the same seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and [persistent versus finite arithmetic reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). None of these examples is a counterexample on the actual consecutive-prime wall.
