# Opposite endpoint heights save adaptive parity reads on a marked Gilbreath path

The [equal-endpoint marked-edge bound](https://github.com/eliottcassidy2000/math/blob/646de6cffa1efb3b6191d9b80cc608b85eb7618b/research/gilbreath-dyadic-edge-ascent-parity-read-lower-bound.md) needs every free bit at a dyadic path length. The endpoint promise is decisive: with **opposite** known endpoints, a fixed bank still needs every free bit, but feedback always saves at least one. Write D=2^k≥4 for the number of steps, and let L be the largest permitted transition count, odd with 1≤L≤D−3. The exact fixed-bank cost is D−1; the adaptive cost obeys
```
D−1−v_2(L+1) ≤ adaptive cost ≤ D−2.
```
In particular the cost is exactly D−2 whenever L≡1 mod 4. At D=8 all nonconstant adaptive costs, for L=1,3,5 respectively, are 6,5,6. These tests concern arbitrary binary boundary data and a single declared path, not the min over competing paths or an actual-prime law.

## Renaming the entire path

The marked path may turn. Lay out its dependency intervals in the initial row: in forward path order, each interval adds one new extreme site. Every current cell has coefficient one on either extreme of its dependency interval by Pascal's rule. In order of nested intervals, the trace values are therefore a unit triangular transform of the D+1 raw boundary bits. This extends the invertibility used on the straight edge. If s,e are the fixed endpoint bits and t_i the XOR of adjacent trace values, the promise is parity of the D bits t_i fixed to s XOR e. Exactly (wt(t)+e−s)/2 transitions are upward. For a zero-to-one path, an ascent budget A corresponds to L=2A−1; for one-to-zero, to L=2A+1.

With opposite endpoints, eliminate the last transition bit. On the remaining n=D−1 named bits, the test is exactly wt(x)≤L: the odd-parity completion adds either zero or one, and an odd threshold is not crossed by completing a weight at most L. Permitted parity queries transform invertibly as well.

## Fixed reads and the adaptive Fourier lower bound

A nonzero vector v in the kernel of a fixed parity bank cannot be an invariance of the Hamming ball. Choose x with support disjoint to v and weight min(L,n−wt(v)); then x is inside and x+v outside. Hence the fixed map needs rank n, sufficient by direct reading.

For feedback, each nonempty leaf of a depth-h parity tree is an affine subspace of codimension at most h. Its normalized Fourier coefficient at any character is either zero or ±2 to the negative codimension. Therefore the indicator of the accepted inputs has each Fourier coefficient an integer multiple of 2^(−h). At the first-coordinate character, the unnormalized Fourier coefficient of the ball is binom(n−1,L): pair x_1=0 and x_1=1 and keep exactly the other strings at weight L. Since n=2^k−1,
```
binom(n−1,L) = ((L+1)/n) binom(n,L+1).
```
The last binomial is odd by Lucas, as is n. Thus the coefficient has exact denominator 2^(n−v_2(L+1)), giving the lower bound. In the equal-endpoint case the threshold is even and this proof gives n again, agreeing with the odd-acceptance argument of the source.

## Pairing upper bound and the length-eight middle case

Group the D transition bits into disjoint pairs. Read their XORs except the last, which is determined because total parity is odd. At least one pair is odd, and every odd pair has weight exactly one. For each even pair, read just one member, which determines that pair's weight. The worst total is D/2−1 plus at most D/2−1 = D−2.

At D=8,L=3 the Fourier bound is 5. First read the parity of one four-bit group, identifying the odd and even groups. Split the even group into two pairs and read the XOR of the first pair. If odd, both pairs are odd and the even-group weight is two; the odd-group weight-one test uses at most two more reads by the pairing algorithm. If even, both pairs repeat their representative bits a,b. Query a XOR b. When zero, the group weighs zero or four, and a decides acceptance. When one, it weighs two and the same two-read test on the odd group decides. Thus five suffice on every branch. This does not assert that the Fourier bound is always tight when v_2(L+1)>1.

The bridge uses the [curried Pascal boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) to keep the nested physical addresses, [adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) for the leaf-rank lower bound, and [the directional seam mark](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/absolute-difference-seam-direction-versus-binary-erasure.md) to distinguish an odd number of transitions from their upward count.

## Replay

Exact small decision-tree search on affine remainders. The proof of the length-eight upper bound does not depend on the search.
```js
function depth(n,h){
 const N=2**n,K=(1n<<BigInt(N))-1n;
 const pc=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
 let Y=0n;const B=[];
 for(let x=0;x<N;x++)if(pc(x)<=h)Y|=1n<<BigInt(x);
 for(let j=1;j<N;j++){let s=0n;for(let x=0;x<N;x++)if(pc(j&x)%2)s|=1n<<BigInt(x);B.push(s);}
 const M=new Map();
 function ok(S,k){
  if(!(S&Y)||!(S&(K^Y)))return true;if(!k)return false;
  const key=(S<<4n)+BigInt(k);if(M.has(key))return M.get(key);
  for(const b of B){const T=S&b;if(T&&T!==S&&ok(T,k-1)&&ok(S^T,k-1)){M.set(key,true);return true;}}
  M.set(key,false);return false;
 }
 for(let k=0;k<=n;k++)if(ok(K,k))return [k,M.size];throw Error("not found");
}
const hit=[depth(3,1)[0], ...[1,3,5].map(h=>depth(7,h)[0])];
if(String(hit)!=="2,6,5,6")throw Error(String(hit));
```
