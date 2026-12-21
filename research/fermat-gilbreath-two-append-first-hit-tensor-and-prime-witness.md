# Gilbreath's shared-index tensor: an exact first-hit test for two terminal gaps

This combines the [arithmetic-tensor archive](https://github.com/eliottcassidy2000/math/commit/9e80479a63eb1125f6281ed376091a21845a35f1) (contract the same named middle register) with the [paired-fold height envelope](https://github.com/eliottcassidy2000/math/commit/e1cc0c6047d5cb21ff7ce85e63829295b55a8d8d). The latter proves a cap on the apex with the penultimate gap unread. The new results are the exact first-hit budget, an exact start of the saturated high ray, a sharpened suffix condition, and a same-parity pair of all-prime appended endpoints that separates the bound from adjacency.

Start with a finite row of positive integer half-gaps and its right diagonal B of odd length 2m−1, in order from the top. Append half-gaps u then v. The first new diagonal satisfies c₀=u and c_(i+1)=|c_i−B_i|. The final apex is obtained by folding v against c₀,…,c_(2m−1). Group the folds into pairs. Write a_j=c_(2j), e_j=B_(2j), x₀=v and
```
x_(j+1) = ||x_j−a_j| − |a_j−e_j||,     0 ≤ j < m.
```
Let S_j=sum_(k≥j)e_k, W=S₀, O=sum of B_i at odd i (i≤2m−3), and S_m=0. Use the hypothesis **S_j≥2e_j−1 for every j**.

## The missing middle contraction, with its exact sign-free cost

For x,a,e≥0 set
```
D(x,a,e) = max(0, min(a−min(x,e), max(x,e)−a)).
```
Then
```
||x−a|−|a−e|| = |x−e| − 2D(x,a,e).
```
Outside the segment [min(x,e),max(x,e)] the difference is an equality in the reverse triangle inequality. Inside it the two distances add to |x−e|, so their difference costs twice the smaller one. Thus the local tensor can record the deterministic input/output relation on the pair (a,x), with an extra power z^D. The next a is | |a−e|−B_(2j+1)|. Contract over the **same next pair**. Minimizing D or picking a convenient branch independently in different slices is not licensed by the product: it loses the shared intermediate half-gap. This is exactly the distinction in the braided/registered archive.

The region **x_j≤S_j+1 is absorbing** in the moving frame. Fix the parity of x_j. Let b be the largest integer of that parity at most S_j+1; thus b≥S_j. On that lattice interval the maximum of |x−e_j| is at an endpoint, and is b−e_j because b+(b mod 2)≥2e_j. The last inequality follows from S_j≥2e_j−1, including the odd-boundary case that the earlier stronger sufficient test need not accept. Thus x_(j+1)≤S_(j+1)+1; at the end x_m≤1.

While outside the region, x_j≥S_j+2>e_j, so the exact excess x_j−S_j falls by 2D at that step. There is **no recovery** once the barrier is crossed. In particular:

* If v≤W+1, every nonnegative integer u gives apex 0 or 1, determined by parity.
* If v≥W+2, the apex exceeds 1 exactly when the paired path does not hit the barrier. Along a successful path the excess is v−W−2 times the accumulated defect. Equivalently, veto the path as soon as the accumulated defect exceeds floor((v−W−2)/2).
* For v=W+2 or W+3 this is a zero-cost path test: a genuine interior visit a_j between e_j and x_j is already fatal to a hot apex. Thus a collapsed scalar envelope is not a certificate of realizability by the same u.

## Sharp start of the large-penultimate-gap ray

For v≥W+2 the envelope v−W is achieved for **every** u≥v+O. Throughout that ray the first diagonal is on its descending affine branch, a_j=u−sum_(i<2j)B_i, and a_j≥x_j whenever previous pairs have D=0 (because the odd charges accumulated so far are ≤O). Therefore all pairs have zero defect. This ray cannot start one earlier. At u=v+O−1, either an earlier pair spends a digit already, or the final pair sees a_j=x_j−1 strictly between e_j and x_j. The affine expression for each relevant a_j is valid for both u=v+O−1 and v+O−2, because v≥W+2. In particular for v=W+3 the two penultimate values **u=v+O and u=v+O−2** have identical parity yet give apex **3 and 1**. If no earlier pair spent anything, the last intermediate value x_j−2=e_j+1 is still interior. This gives a residue-preserving separator anchored at any old right diagonal satisfying the suffix test.

## Actual consecutive-prime ancestry, then a controlled adjacency failure

Use half-gaps of the odd primes starting at 3. This yields a half-gap apex next to the leading odd wall; an apex of at most 1 is the local neighbor test, not an unconditional infinite proof of the wall. For each of the first **4,096 odd-length prefixes** (length 1 through 8,191), the suffix test holds and the actual second next half-gap is at most W+1. These two-append apices therefore reach 0 or 1 **regardless of the value substituted for the first append**, holding the second half-gap fixed. The last actual append in this check is prime **84,059**. At prefixes ending 11, 17, 23 the sharper condition accepts a pair with e=2 and S=3, which a condition requiring S≥2e for nonbinary charges would reject.

There is also a direct prime-labeled separation. The consecutive odd-prime prefix ending **14,639** has B length 1,713, W=450, O=468. Choose v=453. Then:

| penultimate half-gap | appended prime endpoints | half-gap apex |
|--:|--|--:|
| 919 | 16,477 and 17,383 | 1 |
| 921 | 16,481 and 17,387 | 3 |

The appended gaps agree modulo 2 in half-gap units, hence modulo 4 in prime-gap units. All four endpoints really are prime, but the paths skip respectively 193,88 and 194,88 primes on their two intervals. The genuine next primes are 14,653 and 14,657 (half-gaps 7,2). The upper path is **not** a counterexample to Gilbreath. It is an exact, unscaled, fully prime-endpoint obstruction to replacing adjacency by a parity tape plus primality of the sampled endpoints. Unlike a construction using almost-primes or a common odd dilation, this uses literal primes with a shared genuine ancestry.

### Replay (JavaScript)

```js
const L=100000, C=new Uint8Array(L+1), P=[];
for(let p=2;p<=L;p++) if(!C[p]){
  P.push(p); for(let j=p*p;j<=L;j+=p) C[j]=1;
}
const h=P.slice(2).map((q,i)=>(q-P[i+1])/2), B=[];
let certified=0, sharpened=[];
for(let n=0;n<8191;n++){
  let x=h[n];for(let j=0;j<B.length;j++) [x,B[j]]=[Math.abs(x-B[j]),x];
  B.push(x);if(n%2)continue;
  let W=0,O=0,strict=false;
  for(let j=n;j>=0;j--){
    if(j%2){O+=B[j];continue;}
    W+=B[j];if(W<2*B[j]-1)throw Error("suffix");
    if(B[j]>1&&W===2*B[j]-1)strict=true;
  }
  if(h[n+2]>W+1)throw Error("actual append");
  certified++;if(strict)sharpened.push(P[n+2]);
  if(P[n+2]===14639 && (W!==450||O!==468))throw Error("witness");
}
if(certified!==4096||P[8194]!==84059||
   sharpened.join()!=="11,17,23")throw Error("totals");
const k=P.indexOf(14639);
for(const [q,r,w,x,y] of [[16477,17383,1,193,88],[16481,17387,3,194,88]]){
  const a=P.indexOf(q), b=P.indexOf(r);
  if(a-k-1!==x||b-a-1!==y)throw Error("adjacency");
  let z=h.slice(0,k-1).concat((q-14639)/2,(r-q)/2);
  while(z.length>1)z=z.slice(1).map((v,i)=>Math.abs(v-z[i]));
  if(z[0]!==w)throw Error("direct replay");
}
```
