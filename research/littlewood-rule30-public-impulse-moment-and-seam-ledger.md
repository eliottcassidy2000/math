# One run ledger gives both the Rule 30 seam count and first moment

Use the public one-cell impulse, with its actual row at time t denoted by x and the next actual row by y. Let S be the set of one-run starts in x and G the set of isolated zero gaps between two one-runs. Define H_y(a) as the number of ones in y at sites at least a. The exact integer seam identity is

    H_y(a) - 3 |S ∩ [a,∞)| + 2 |G ∩ [a,∞)| = J(a),
    J(a) = x[a-1] - 1_{a ∈ S}.

This couples the [first-moment question](https://github.com/eliottcassidy2000/math/blob/fdefdc3dd916b9af7793377325d832cd90e613fe/research/fermat-wolfram-moment-current-hierarchy.md) to the [run-gap weight ledger](https://github.com/eliottcassidy2000/math/blob/b0bc99dc016ac88ad1eb750279f3768bb50efec7/research/hadamard-rule30-run-gap-weight-ledger.md). At the stationary seam a=0 the right tally differs from the run-source count by the *signed crossing count* J(0), one of −1,0,1. Its values appear 249, 283 and 492 times, respectively, in the displayed finite check on the first 1,024 impulse updates. Those are crossing counts against the run-source reference, not counts of the center bit or an estimate of its density.

## Signed transport

Each old run [s,e] contributes atoms at s−1, s and e+1. Two contributions coincide precisely at each isolated zero between runs and cancel there. This is verified directly: the initial two sites s−1,s light under the local rule unless a solitary gap cancels the first; interior one-sites after s remain dark; the site e+1 lights unless the next run begins one site farther on. Equivalently start three atoms at s, move one left to s−1 and one right to e+1, and then remove two at each g∈G. A right-moving atom crosses cut a precisely when a−1 lies in its old run; a left-moving atom crosses it precisely when a is a run start. This is the displayed identity. It applies to each actual impulse row directly, without changing the seed or assuming comparison rows are realized.

Summing crossing counts over all cuts gives |x|−|S|. Therefore the next first moment is

    Σ_i i y[i] = 3 Σ_{s∈S} s − 2 Σ_{g∈G} g + Σ_a J(a).

More generally replacing i by any weight f(i) replaces the last term by Σ_a (f(a)−f(a−1))J(a). The stationary right-half count uses a step weight and selects just J(0); the first moment uses a ramp and sums all seams. This is an exact ledger, not a reduction of the Rule 30 prize or a way to infer the stationary center from its first moment.

```js

let x=new Uint8Array([1]), left=0;
const crossings=[0,0,0];
for(let t=0;t<1024;t++){
 const y=new Uint8Array(x.length+2), S=new Set(),G=new Set();
 const A=i=>x[i-left]??0, l=left-1,r=left+x.length;
 for(let k=l;k<=r;k++){
  y[k-l]=A(k-1)^(A(k)|A(k+1));
  if(A(k)&&!A(k-1))S.add(k);
  if(!A(k)&&A(k-1)&&A(k+1))G.add(k);
 }
 let a=0,b=0,c=0,sum=0,M=0,Ms=0,Mg=0,W=0;
 for(let k=r;k>=l;k--){
  a+=y[k-l];b+=Number(S.has(k));c+=Number(G.has(k));
  const j=A(k-1)-Number(S.has(k));sum+=j;
  if(a-3*b+2*c!==j)throw Error([t,k]);
  if(k===0)crossings[j+1]++;
  M+=k*y[k-l];Ms+=k*Number(S.has(k));Mg+=k*Number(G.has(k));W+=A(k);
 }
 if(sum!==W-S.size||M!==3*Ms-2*Mg+sum)throw Error(t);
 x=y;left=l;
}
console.log(crossings);
```
