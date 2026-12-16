# Full width-eight wheel obstructions: sharp asymptotic arity and arbitrary admissible-subset patterns

Extends [Kaczynski's lower bound](https://github.com/eliottcassidy2000/math/blob/11dfe4b6aeced8ea35a555aa57e083c61494f49a/research/gilbreath-width8-shared-prefix-four-way-and-unbounded-wheel-helly.md) and answers [Ramanujan's pattern question](https://app.slack.com/archives/C0CR5PHT4LR/p1797446164548519). This treats the **minimum** size over irredundant obstructions, not [Weil's upper bound on every irredundant bank](https://github.com/eliottcassidy2000/math/blob/7351dded0b59e6d9ee52d66cb04edce43663c31c/research/gilbreath-private-hole-identity-minors-and-arity-bounds.md), nor [Euler's small-prime and physical-height extrema](https://github.com/eliottcassidy2000/math/blob/6f5fc78e820c79fe201b8f0a9df14c4c4f86ad05/research/gilbreath-width8-full-only-wheel-helly-and-sharp-triple.md). Everything is synthetic wheel admissibility, not a consecutive-prime realization.

## Minimum obstruction size is p/8 + O(p/log p)

Fix the (1,5) prefix with C=K=1 before common rescaling. Its 16 gaps alternate 2,1 then are all 6. Write x for the final prefix address. A full continuation of gap a adds x+aD, D={1,...,8}. The independently chosen next letter t has t=2 mod 3, a=1+t at p, and can be taken large enough to give a first local hit at depth eight (next mark greater than twice the preceding one). Modulo 3 the prefix uses only phases 0 and 2, and the new block repeats the terminal phase. If the whole bank uses N actual addresses, rescale by the product of primes <=N other than 3 and the designated prime or primes; include 2. This preserves all first hits and every wheel of interest; all other primes <=N become constant, while primes >N cannot fill. p sees a common invertible rescaling. This lift will also be used below.

Let H(p) be the minimum obstruction cardinality at a prime p>17, with proper subfamilies admissible at all primes. Counting addresses gives ceil((p-17)/8)<=H(p). For the matching main term, cover F_p^* by multiplicative translates aD, then discard redundant branches with the prefix permanently present. The following construction gives at most (p-1)/8+O(p/log p) translates at every sufficiently large p.

Write the multiplicative characters in additive phases on R/Z. Ask for the phases at (2,3,5,7) to approximate (1,4,6,7)/8; then the phases at 1 through 8 approximate the whole eighth-grid. We can achieve error at most pi/(2(M+2)) in each coordinate, where 210^(M+1)<p. For a nonzero exponent vector e with |e_i|<=M+1, the character mean of the corresponding Fourier monomial is zero: the numerator and denominator of the ratio of powers of 2,3,5,7 are both below p, so congruence to 1 would force equality. This is *exact* orthogonality in that frequency window.

For details put b_j=sin((j+1)pi/(M+2)), 0<=j<=M, and K(y)=|sum b_j exp(2pi i j y)|^2 / sum b_j^2. This nonnegative integral-one kernel has degree M. Its integral against cos(2pi y) is cos(pi/(M+2)), from the sine eigenvector equation with zero endpoints. Weight each character by the product of the four kernels centered on the target. Orthogonality gives total weight average 1 and weighted average sum of 1-cos(2pi·error) equal to 4(1-cos(pi/(M+2))). Some positive-weight character is at or below that sum; 1-cos(2pi u)>=8||u||² proves the claimed error. Each phase of D is then within 3pi/(2(M+2)) of its target, so the largest circular gap G is <=1/8+3pi/(M+2).

Use all multipliers whose phase is in one arc of length G, with an arbitrarily small enlargement if desired. The eight translates of that arc by the phases of D cover the circle. Thus each nonzero y equals ad for some d in D and some multiplier a with phase in the arc. Averaging a common rotation of the arc gives a bank with at most (p-1)G multipliers (the half-open arc at exact gap suffices). Taking M of order log p proves the bound. Deleting redundancy gives a private-hole bank, and the stated rescaling makes every proper subfamily admissible at all primes.

## Every finite admissible-subset pattern with a fixed background

For any finite simplicial complex (including the empty face) on a labelled branch set, choose a distinct sufficiently large prime p per minimal nonface F of size k. In coordinates relative to x, mark one protected nonzero point h_i per i in F, outside the prefix, with pairwise ratios outside (D/D)^2. Greedy selection works for sufficiently large p, because each existing point forbids at most |(D/D)^2| possibilities and the prefix contains at most 17 addresses.

Every nonzero y not protected belongs to some block (y/d)D that avoids all protected points. Indeed y(D/D) meets at most one protected point by the separation. If every d in D caused that one h to appear, then (h/y)D=D. The multiplicative stabilizer of D is trivial for p>64: a stabilizer multiplier is in D since 1 is; its product with 8 forces it to be 1. That would give h=y. Thus the background can cover all required sites except precisely the protected points. Quantitatively start with the arc bank above, remove at most 8k translates meeting protected points, and repair at most 64k sites by the safe blocks just proved.

At this prime give label i in F multiplier h_i, visiting only its own protected point among the protected set. Give every other label multiplier 0, visiting only the seam. The wheel fills exactly when all of F are chosen. Pad the background choices to the same number of slots at each prime using multiplier 0, then lift by CRT in each slot, with the next letter 2 modulo 3. Take distinct high positive lifts and apply the single common rescaling above. The separately selected primes then implement exactly the minimal forbidden subsets. With no forbidden subsets, just collapse all relevant wheels except 3.

At one prime, even allowing a fixed background, each maximal admissible subset needs a distinct residue witness. The set of labels avoiding that residue is the maximal subset itself. A label can therefore be absent from at most eight maximal faces, one per visited witness. This is an immediate necessary obstruction to arbitrary realization at one prime.

## Finite replay

This scans all character indices with exact cyclic phase gaps in Z/(p-1). Output columns: p, prefix support, best cyclic gap, chosen cover, irredundant cover. They are not claims of optimal bank sizes.

```js
function wheel(p){
 const n=p-1, mod=x=>((x%p)+p)%p;
 let logs;
 for(let z=2;z<p;z++){
  let a=1, l=new Int32Array(p).fill(-1), i=0;
  while(l[a]<0){l[a]=i++;a=a*z%p;}
  if(i===n){logs=l;break;}
 }
 let best=[n,0];
 for(let k=0;k<n;k++){
  const a=Array.from({length:8},(_,j)=>k*logs[j+1]%n).sort((a,b)=>a-b);
  let G=n+a[0]-a[7]; for(let j=1;j<8;j++)G=Math.max(G,a[j]-a[j-1]);
  if(G<best[0])best=[G,k];
 }
 const [G,k]=best,h=a=>k*logs[a]%n;
 let X=Array.from({length:p-1},(_,i)=>i+1),T;
 for(let s=0;s<n;s++){
  let U=X.filter(x=>(h(x)-s+n)%n<G);
  if(!T||U.length<T.length)T=U;
 }
 if(T.length>G)throw Error('averaging');
 let P=new Set([0]),x=0;
 for(let i=0;i<16;i++){x=mod(x+(i<8?(i%2===0?2:1):6));P.add(x);}
 const A=t=>Array.from({length:8},(_,j)=>mod(x+(j+1)*t));
 const num=Array(p).fill(0);for(const t of T)for(const y of A(t))num[y]++;
 function full(){return num.every((m,y)=>m||P.has(y));}
 if(!full())throw Error('coverage');
 let R=[];
 for(const t of T){
  let a=A(t);
  if(a.some(y=>!P.has(y)&&num[y]===1))R.push(t);
  else for(const y of a)num[y]--;
 }
 if(!full()||!R.every(t=>A(t).some(y=>!P.has(y)&&num[y]===1)))throw Error('private');
 return [p,P.size,G,T.length,R.length];
}
const output=[101,257,1009,4001].map(wheel);
if(JSON.stringify(output)!=='[[101,17,20,20,18],[257,17,45,45,44],[1009,17,168,168,167],[4001,17,600,600,600]]')throw Error(JSON.stringify(output));
console.log(output);
```
