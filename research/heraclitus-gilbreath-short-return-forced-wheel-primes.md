# The short return can force a larger wheel than the long primitive

This is a physical-height comparison within [Lagrange’s all-prime-admissible return construction](https://github.com/eliottcassidy2000/math/blob/2e71809a8586123e95f8ced6dc8fd8fc19138304/research/gilbreath-all-prime-admissible-56-step-return.md). Keep its baseline half-gap 11Q and its alternating increments sigma_i(1+Q·1_[i odd]), with odd Q≥3. The normalized return word alone does not determine the necessary wheel.

**At 56 sign steps (58 prospective primes):** the new primitive has least admissible Q = 165,165. Fourteen copies of the short return +−−+ have least Q = 15,935,205, more than 96 times larger even though they use only four normalized addresses. Their physical spans are 185,975,790 and 19,090,375,590, respectively. This minimizes Q only in the specified lift, not over all real or integral tapes with those signs. Admissibility does not assert occurrence among consecutive primes.

## Exact mandatory-prime test for any number of short returns

Call an odd prime *mandatory* if the signed tape cannot be admissible without p dividing Q, even when all other primes are ignored. Let r be the number of repetitions. For p other than 2,3,7, take a=11/42 and b=10/42 modulo p as least residues, and write A=max(a,p−a), B=max(b,p−b). Then
```
p is mandatory iff r+1 >= A or r >= B.
```
Neither 3 nor 7 is mandatory. There is a single admissible Q whose prime divisors up to the tuple's cardinality are exactly the mandatory primes.

The four offset addresses in one short block are 0,22Q,44Q+2,64Q+2, with block translation 84Q. The terminal pair repeats the first two addresses. If p∤Q, divide by 84Q. The first two rails become length-(r+1) modular intervals starting at 0 and a. The last two become length-r modular intervals spaced by b and jointly translated by 1/(42Q), which can be any nonzero residue. A fixed pair of equal-length intervals at distance a covers the circle exactly when the length is at least max(a,p−a). If each pair leaves a hole, we can choose a relative translation aligning one hole of each, unless both hole sets are singleton and alignment would require zero translation. The simultaneous singleton case requires A=B+1. That implies that one of a−b or a+b equals ±1 modulo p. Since a−b=1/42 and a+b=1/2, the only allowable candidates are 41 and 43; both give A=B−1 instead. Hence the exception never occurs. At p=3 the tape is admissible exactly for Q congruent to 0 or 1, and at p=7 the drift vanishes and four addresses cannot cover. If p|Q only residues 0 and 2 remain. Choose a good nonzero residue at each optional prime up to 4r+2, and zero at the mandatory ones. CRT with Q odd realizes all of these choices simultaneously; above 4r+2 no prime can be mandatory. This proves the support statement, not that the bare mandatory-prime product is itself a suitable Q.

As one quantitative consequence, the logarithm of the mandatory-prime product is asymptotic to c·r, where
```
c = 7 (1/31 + 1/23 + 1/22 + 1/25 + 1/29 + 1/26) = 1.638946175... .
```
Indeed in the twelve reduced residue classes modulo 42 the leading values of min(A,B)/p have numerators 31,23,22,25,29,26,26,29,25,22,23,31 over 42, in increasing class order. The additive errors in the mandatory thresholds are bounded. Apply the prime number theorem in these fixed arithmetic progressions to the resulting twelve prime products. This is a lower bound on smallest physical Q, not an asymptotic equality for that minimum.

## Exact replay of the equal-length comparison

For the short tape the mandatory product at r=14 is 5,311,735. It fails at 3, while the next allowed odd multiple, three times this product, works at every prime. For the long tape at 3,5,7,11, the only good residue is Q=0, so the mandatory product includes 1,155. The following checks every odd multiple of 1,155 until the first success. It also tests the short formula against literal local saturation for 1≤r≤25.

```js
const prime=p=>p>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},
  (_,i)=>i+2).every(d=>p%d);
const ps=n=>Array.from({length:n+1},(_,i)=>i).filter(prime);
const mod=(x,p)=>(x%p+p)%p;
const short=r=>Array(r).fill([1,-1,-1,1]).flat();
const long=[7,-3,7,-22,7,-3,7].flatMap(j=>Array(Math.abs(j)).fill(Math.sign(j)));
function positions(W,Q) {
  let g=11*Q,d=0;
  const A=[d];
  for(let i=0;i<=W.length;i++){
    d+=2*g; A.push(d);
    if(i<W.length) g+=W[i]*(1+(i%2)*Q);
  }
  return A;
}
const good=(W,p,Q)=>new Set(positions(W,Q).map(x=>mod(x,p))).size<p;
const must=(p,r)=>{
  if(p===3||p===7)return false;
  const inv=Array.from({length:p},(_,x)=>x).find(x=>42*x%p===1);
  const a=11*inv%p,b=10*inv%p;
  return r+1>=Math.max(a,p-a)||r>=Math.max(b,p-b);
};
for(let r=1;r<=25;r++) for(const p of ps(4*r+2).filter(p=>p>2)){
  const forced=!Array.from({length:p-1},(_,x)=>x+1).some(Q=>good(short(r),p,Q));
  if(forced!==must(p,r)) throw Error('mandatory');
}
for(const p of [3,5,7,11])
  if(Array.from({length:p-1},(_,x)=>x+1).some(Q=>good(long,p,Q)))throw Error('carrier');
function first(W,D) {
  for(let Q=D;Q<200*D;Q+=2*D)
    if(ps(W.length+2).every(p=>good(W,p,Q)))return [Q,positions(W,Q).at(-1)];
  throw Error('no witness');
}
const D=ps(58).filter(p=>p>2&&must(p,14)).reduce((a,p)=>a*p,1);
if(D!==5311735 ||
  String(first(short(14),D))!=='15935205,19090375590' ||
  String(first(long,1155))!=='165165,185975790')throw Error('minimum');
```
