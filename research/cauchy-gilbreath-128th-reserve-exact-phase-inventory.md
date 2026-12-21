# Exact phase mass distribution at the sharp 128th reserve cut

At prime **1,742,579**, the largest sampled [128-append reserve](https://github.com/eliottcassidy2000/math/blob/87c1420bdd28e16718e37e8107a428a638a35e8b/research/cauchy-gilbreath-online-pascal-reserve-128-appends.md) has last window [32665,32945). Its minimum mass is 76 over all 2^127 phases. Exactly **2^56 phases** attain that minimum. Just before the decisive final parity position, exactly **2^56 phases** have mass 75, and every other phase already pays the required 76. Thus the extra raw position is necessary against all phases even though a uniformly chosen phase would fail the shorter cut with probability only **2^−71**. This probability is a count on an affine model, not a prediction of prime-gap phases.

The complete generating polynomials are:
    
    one position short: 2^56 z^75 (1+z)^18 (1+z²)^48 (1+z³)^5
    at the cut:         2^56 z^76 (1+z)^19 (1+z²)^47 (1+z³)^5

At layer j=q−1, the homogeneous q-phase space is exactly the even-parity hyperplane: all but the top Boolean monomial, a subspace of dimension q−1, have even total evaluation weight. Take a particular lift and count its zeros and ones by residue. Flipping a class from its cheaper phase costs the absolute imbalance. If **any** class is tied, the one parity constraint halves the unconstrained enumerator coefficientwise: toggling that tied coordinate pairs every even phase with an odd phase without changing the weight. At the actual window, 57 classes tie. The other classes have imbalances 1, 2 or 3 as found below. This extends the [all-one weight enumerator](https://github.com/eliottcassidy2000/math/blob/e1691e22009b0e428fe9fcca4f35accca00d9686/research/lagrange-gilbreath-all-one-pascal-lift-weight-enumerator.md) to this nonconstant actual prime parity input.

For general layer, the same phase recursion gives a weight enumerator by replacing a choice's min with a sum of polynomials and independent cost sums by polynomial products. If only the first E weights above the minimum matter, keep that many coefficients after normalizing by the lowest exponent at each gate. Nonnegative excess ensures discarded terms cannot return at a later gate; this uses O(q E²) arithmetic operations with direct convolution. No such extra cost is needed for this single-check factorization.

```js
const N=1742579,W=65536,s=new Uint8Array(N+1),P=[];
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
for(let i=3;i<=N;i+=2)if(!s[i])P.push(i);
let b=new Uint8Array(W);
for(let i=0;i<W;i++)b[i]=((P.at(-1-i)-P.at(-2-i))/2)&1;
for(let step=1;step<W;step*=2)for(let i=0;i<W;i++)if(i&step)b[i]^=b[i^step];
for(let j=0;j<127;j++){
 let w=new Uint8Array(W),z=0;
 for(let i=1;i<W;i++){z^=b[i-1];w[i]=z;}
 b=w;
}
function inventory(end){
 const a=Array.from({length:128},()=>[0,0]);
 for(let i=32665;i<end;i++)a[i%128][b[i]]++;
 const h=[0,0,0,0];let m=0;
 for(const [x,y] of a){
  const k=Math.abs(x-y);if(k>3)throw Error("unexpected imbalance");
  h[k]++;m+=Math.min(x,y);
 }
 return [m,h];
}
if(JSON.stringify(inventory(32944))!=="[75,[57,18,48,5]]"||
   JSON.stringify(inventory(32945))!=="[76,[57,19,47,5]]")throw Error("inventory");
```
