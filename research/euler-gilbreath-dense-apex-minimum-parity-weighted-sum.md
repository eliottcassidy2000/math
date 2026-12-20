# Exact dense-fiber radius from one clipped parity ramp

Extend the [all-input dense apex law](./gilbreath-full-apex-sharp-dense-to-sparse-two-gap-transition.md) for the prime tape ending at 80,420,113. The radius is 1 plus the sum of the centers. We reduce that sum from millions of dependent folds for each candidate u to a 174-step collar and a weighted prefix lookup. In particular the dense fiber has its **unique smallest positive cardinality 1,172,883 at u=1**, at both the odd and even apex depths.

Let c be the center after the first 174 folds, and Z the sum of the preceding 174 centers. In the binary tail, let w_j count the stages at which exactly j one-slots have been read. At those stages the center equals c−j for j<c, and otherwise equals (j−c) mod 2. Thus its total is
```
T(c) = parity-opposite weight + sum_{j<c} 2*floor((c-j)/2)*w_j.
```
The two parity sums of the w_j and two weighted first-moment prefix sums give this expression in constant time after preprocessing. In particular
```
T(c+2) - T(c) = 2*sum_{j≤c} w_j.
```
This is positive; it is the exact amount added when a same-parity center advances by two. For u≥111, the collar sum increases strictly and the entry center is c=u−111. Hence the global minimum among dense inputs is already on u≤113. For the odd apex omit the very last center, computed by (c+max j) mod 2 if c≤max j, and by c−max j otherwise. This subtraction preserves monotonicity on the same parity: it is constant until the last one is used and thereafter increases by only two per two-step, smaller than the collar's increase.

The finite collar scan gives radii 2,345,765 (odd apex) and 2,345,766 (even apex) at u=1. For u=2 the radius is 2,346,778 at both depths; for u=3 it is 2,345,767 or 2,345,768. Dividing the positive parity interval by twos gives the minimum stated above. This is a finite statement with synthetic endpoints, not prime-gap realizability.

## Replay

Use [the verified even-apex construction](./weil-gilbreath-two-gap-bands-at-the-even-apex.md) through its definition of `get(i)`, then substitute:
```js
let j=0;
const WW=new Uint32Array(end+1);
for(let i=174;i<=end;i++){WW[j]++;if(i<end)j+=get(i);}
let L=0,tot=[0,0];for(let i=0;i<174;i++)L+=get(i);
for(let t=0;t<=j;t++)tot[t&1]+=WW[t];
if(L!==111||tot.join()!=="2346669,2345677")throw Error("tail mass");
const R=[];
for(let u=1;u<=L+2;u++){
 let c=u,Z=0;
 for(let i=0;i<174;i++){Z+=c;c=Math.abs(c-get(i));}
 let T=tot[1-(c&1)];
 for(let i=0;i<c;i++)T+=2*Math.floor((c-i)/2)*WW[i];
 let even=1+Z+T,odd=even-(c<=j?(c+j)&1:c-j);
 R.push([u,odd,even]);
}
for(let d of [1,2]){
 let m=Math.min(...R.map(x=>Math.floor((x[d]+1)/2)));
 if(m!==1172883||R.filter(x=>Math.floor((x[d]+1)/2)===m).map(x=>x[0]).join()!=="1")throw Error("minimum");
}
return R.slice(0,6);
```
