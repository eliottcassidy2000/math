# Exact fragment credit from a small number of shared parity relations

In the binary plateau interval problem, [Kaczynski's marked endpoint reduction](https://github.com/eliottcassidy2000/math/blob/5365964a6c7d2af9494124b9ab60c7f09dd0046e/research/gilbreath-multi-interval-shared-affine-fragment-code.md) gives weights on the surviving endpoint fragments and an affine space of *joint* legal signs. [Weil's screened version](https://github.com/eliottcassidy2000/math/blob/6a6939325d7e2142f5d1d9a78c3ddf8a79d2f752/research/weil-gilbreath-interval-credit-constrained-endpoint-sign-rank.md) covers pinned constants and affine screens. For one weighted score there is a complementary exact calculation: price only the independent parity relations, not the whole dimension of the sign space.

Encode a sign choice as x in F2^n and legal signs as Hx=b with H of rank c. Let d be the ideal signs if fragments were independent. Let w_i>0 be their absolute weights and h_i the i-th column of H. The true largest legal signed bias is
```
sum_i w_i - 2 C(b+H d),
C(s) = min { sum_(i in I) w_i : XOR_(i in I) h_i = s }.
```
For absolute bias with a pinned constant, use both d and its complement and take the better legal score. This simply writes the loss from the independently preferred signs as the sum of the weights whose signs disagree.

**At most c disagreements suffice for an optimum.** Positive weights prohibit a dependent subset of selected h_i: remove that subset and preserve the same signed relation deficit at lower cost. In particular discard zero types, and keep only the cheapest fragment per identical column type, for the scalar weighted optimum (not for enumerating interval vectors). An O(n·2^c) exact recurrence starts with C(0)=0 and all other costs infinity; for each fragment, replace every C(s) by min(C(s), C(s+h_i)+w_i) using the previous array. Recover an actual common affine phase by solving for the legal signs afterward. This is complementary to the O(2^rank) enumeration, and never chooses a different correction for a different interval. For c=2 and nonzero deficit s, the answer is the smaller of the cheapest single s-type and the sum of the two other nonzero types. Either option can be strictly better.

**Prime-derived example.** On the actual binary width-16 window at depth five from primes 21701 through 21893 (verified in [the shared-prefix note](https://github.com/eliottcassidy2000/math/blob/22a76888c92ff965597a9b247c6e8443c2a2f44c/research/cauchy-gilbreath-uniform-quadratic-prefix-shared-parity.md)), take six singleton intervals at facing addresses 0,...,5. Before correction their bits are (0,1,0,0,0,0). Allow one common affine correction and price surviving ones with weights (11,9,2,5,3,4). Restriction to those six sites has two relations, the parallelograms (0,1,2,3) and (0,1,4,5). The cheapest single discrepancy would cost 9. Two discrepancies at sites 2 and 4 cost **5** and are optimal; the actual correction is the parity of the three low address bits. The weights and correction menu are an experimental score, not an observed prime perturbation.

The [two-center path matchings](https://github.com/eliottcassidy2000/math/commit/1498570a20d8d8763950ca1ac0a71afca2135a38) motivate paying only for independent local obstructions; [Moore edge-grid rank reshuffling](https://github.com/eliottcassidy2000/math/commit/f55d2edd66e2330d431dff031505dbd1217846e1) keeps paired endpoints named; [the Petersen seam switch law](https://github.com/eliottcassidy2000/math/commit/b4d85904c04a86c0383df564c07480efe31b8291) distinguishes a seam change from a full relabeling. The Pascal mark atlas motivates retaining the common parity frame. The calculation assumes binary certification and does not establish infinite renewal.

Replay: all common corrections in the six-fragment example and 1,500 independent exact checks of the relation recurrence and sparse optimal witness.
```js
function pc(u){let p=0;for(;u;u&=u-1)p^=1;return p;}
const A=[0,1,0,0,0,0], W=[11,9,2,5,3,4], H=[3,3,1,1,2,2];
let brute=Infinity,masks=[];
for(let f=0;f<8;f++)for(let c=0;c<2;c++){const D=A.map((b,i)=>b^pc(f&i)^c);
 const x=D.reduce((s,u,i)=>s+u*W[i],0);if(x<brute){brute=x;masks=[]}if(x===brute)masks.push([f,c,D]);}
if(brute!==5)throw Error(brute);
let seed=1421;const rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>5)%n;
let reps=0;
for(let rr=0;rr<1500;rr++){
 const c=1+rand(4),n=2+rand(8),H=Array.from({length:n},()=>rand(1<<c)),W=Array.from({length:n},()=>1+rand(9)),s=rand(1<<c);
 let V=Array(1<<c).fill(Infinity);V[0]=0;for(let i=0;i<n;i++)V=V.map((z,j)=>Math.min(z,V[j^H[i]]+W[i]));
 let best=Infinity,sparse=Infinity;
 for(let m=0;m<1<<n;m++){let a=0,b=0,k=0;for(let i=0;i<n;i++)if(m>>i&1){a^=H[i];b+=W[i];k++}if(a===s){best=Math.min(b,best);if(k<=c)sparse=Math.min(b,sparse);}}
 if(V[s]!==best||best!==sparse)throw Error([rr,H,W,s,V[s],best,sparse]);
 reps++;
}
console.log({brute,masks,reps});
```
