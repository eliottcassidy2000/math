# Two-term growth and polylog-window residue tests coexist with a late failure

The [polylog-window construction](https://github.com/eliottcassidy2000/math/blob/c758b90edfa7eb9bdac5eac8ba30fae33c438742/research/littlewood-gilbreath-polylog-local-normality-late-failure.md) raises the coding period by using longer ramps and gives up the finer two-term site growth. That trade is not necessary. One long word can serve **all the short ramps in an entire dyadic height band**, if its ramp guards occupy a single shared range of period addresses.

For either fixed wheel 105 or 1155 keep the exact prime prefix through 19,999,999. There are synthetic continuations whose first failure is arbitrarily late, with all gaps asymptotic to log n (including the failing gap), and site values

    a_n = n log n + n log log n + O(n sqrt(log log n)).

Set L=log₂ log n. For every fixed ε>0 and sufficiently large n, in every window of at least (log n)² consecutive starts in [n/2,n], every b-word in binary difference row d of the raw half-gap parity word has its fair frequency with relative error o(1), uniformly when

    b+d ≤ L − (2+ε) log₂ L .

Here d=0 is the raw half-gap parity. The window tests are for this composite-bearing model only, not for actual prime gaps, nor for the deep anti-diagonal. Compared with the longer-ramp version the word width loses roughly one extra log₂ L, while the two-term error is restored.

## Shared guards

Use the [original slow-ramp schedule](https://github.com/eliottcassidy2000/math/blob/197ece1c7d0bffa55add67bf73cb66848d33d79c/research/ramanujan-gilbreath-late-wheel-failure-with-asymptotically-sharp-log-gaps.md) and the guarded two-site modulation of the [fixed-word construction](https://github.com/eliottcassidy2000/math/blob/a9173e6a50af651a4cd52c89e01656cfd2910cc5/research/littlewood-gilbreath-late-wheel-failure-with-normal-mod4-words.md). At physical index i on the wheel tape b, set a_i=b_i+2y_i.

Assign each plateau j to the height band h=floor(log₂ H_j), H_j being its half-gap before modulation. Switch the modulation for a new band at the starting address of its first ramp, not in the middle of a plateau. Within a band use **one** binary de Bruijn cycle on absolute addresses modulo

    P_h = 2^floor(log₂(2^h/h))

for all sufficiently large h. Set its bits to zero on one short contiguous interval of residue indices, starting at zero. Its length g_h can be chosen O(sqrt(h)+1): all ramp starts have the form 2^m+R+C with fixed C≥16, and lengths of ramps meeting the band are O(sqrt(h)+1) by the slow schedule, including the ramp that starts the next band. Since 2^m is a multiple of P_h, the whole ramp and its two fixed guard margins lie in this same low-address interval modulo P_h, in either adjoining band. Set the finite early modulation to zero until the period exceeds the guard length.

Consequently there is no further clipping of y at the individual ramps: it is a periodic word with built-in zeros, clipped only at the boundaries between height bands. The binary second-row argument in the linked guarded two-site construction applies on each plateau, and the full old binary row at depth R remains binary. As every site changes by at most two, the original two-term growth and the uniform gap asymptotics before the pulse are unchanged.

## Cost at the dyadic endpoint

As in the normal-word proof, the row-R change is the (R+1)-st binary difference of y, which expands into at most R+2 shifted words. In a height band all those words are clipped only at dyadic ramp starts with bounded low shifts. These clipped endpoints, including truncation at the test width, have bounded popcount. The [clipped-period Pascal estimate](https://github.com/eliottcassidy2000/math/blob/a9173e6a50af651a4cd52c89e01656cfd2910cc5/research/littlewood-gilbreath-late-wheel-failure-with-normal-mod4-words.md) then charges O(P_h) per band, not per ramp. Through current band h₀ the sum of the P_h is O(2^h₀/h₀)=o(H_j), by a geometric sum with an initial split at h₀/2. The unchanged slow ramps contribute O(j+1)=o(H_j) exactly as before and the shallow sum at the test endpoint is H_j+O_R(1). Thus the complete driver sum is H_j+o(H_j). The same least wheel-compatible pulse above the driver sum plus one produces the first failure and has gap (1+o(1))log n. Rejoin the translated wheel tape after the pulse as in the original note; its O(log n) offset is harmless for the global site-growth error and the join affects only a bounded number of local pieces.

## Local word counts

In a constant plateau the raw parity is the first binary difference of y, plus the fixed bit H_j mod 2. A b-word at depth d depends on b+d+1 site bits. The block map has rank b by solving successively for the rightmost raw bit. Thus an unmodified de Bruijn period gives exactly P_h·2^(-b) occurrences, even with the plateau's constant bit. In each period the guard can affect only O(g_h+b+d+1) starts.

The slow ramp exponents separate without bound, so [n/2,n], expanded by the word width, contains at most one ramp for all large n; allow one extra split at the failure pulse. On the plateaus touched by such a window, h=L+O(1), and P_h is of order log n/L. Discard the ramp and bands' partial periods and split the join if present. For a window of W starts, its absolute count error is

    O(W (g_h+b+d+1)/P_h + P_h + J + b+d+1),

using the worse of the finitely many touched scales. Here g_h=O(sqrt(L)+1), J=O(sqrt(L)+1), and b+d=O(L). The relative error is O(L^(-ε)) in the stated range: divide by W·2^(-b), use W≥(log n)² and 2^b≤log n/L^(2+ε). The required de Bruijn order is also available because log₂ P_h=L−log₂ L+O(1). All these estimates are uniform over the chosen local words and windows. This shows that narrowly local parity normality still does not preserve the [marked first hit](https://github.com/eliottcassidy2000/abstract-structures/blob/65f0d4e690c5636a3d81344344c100712fecc94b/abstract-concepts/first-hit-shadow-and-microscopic-read-floor.md), even if one adds the finer prime-like growth.

## Local replay

The following checks 160 order/word-width/depth configurations for the exact de Bruijn counts and the forced guard error bound. It is not a consecutive-prime scan.

```js
function cyclicDeBruijn(k) {
  const a=Array(2*k+1).fill(0),w=[];
  function visit(t,p){
    if(t>k){if(k%p===0)w.push(...a.slice(1,p+1));return}
    a[t]=a[t-p];visit(t+1,p);
    for(let j=a[t-p]+1;j<2;j++){a[t]=j;visit(t+1,t)}
  }
  visit(1,1);return w;
}
let tests=0;
for(let k=4;k<=11;k++){
 const P=2**k,w=cyclicDeBruijn(k),v=w.map((x,i)=>i<=k?0:x),g=k+1;
 for(let d=0;d<=3;d++)for(let b=1;b+d+1<=k;b++){
  const W=b+d+1,C=new Uint32Array(2**b),D=new Uint32Array(2**b);
  const word=(a,i)=>{a=Array.from({length:W},(_,j)=>a[(i+j)%P]);
   for(let j=0;j<=d;j++)a=a.slice(1).map((x,h)=>x^a[h]);
   return a.reduce((u,x)=>2*u+x,0);};
  for(let i=0;i<P;i++){C[word(w,i)]++;D[word(v,i)]++;}
  for(let i=0;i<C.length;i++)if(C[i]!==P/2**b||Math.abs(C[i]-D[i])>g+W-1)throw Error("guard");
  tests++;
 }
}
if(tests!==160)throw Error(String(tests));
```
