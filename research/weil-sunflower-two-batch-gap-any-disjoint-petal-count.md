# Exactly two batches for disjoint petals with one lie and two erasures

The [three-petal round gap](https://github.com/eliottcassidy2000/math/blob/c6f6a64bb1d33220a6264dd26953067284f6bd99/research/sunflower-two-round-optimality-and-first-erasure-gap.md) extends uniformly. With **m≥3 disjoint petals**, a zero center, one rival per petal, one wrong answer and two located erased reports, the optimal two-batch cost is **2m+4**, and the first batch must read **exactly two flags in every petal** (up to choosing physical labels inside each petal). Each petal must have at least five flags, and their capacities beyond five do not help. By the [full-feedback formula](https://github.com/eliottcassidy2000/math/blob/600765b3a7491185886aa96c5985c798fe52f59f/research/weil-centered-sunflower-false-flags-and-located-erasures.md), unrestricted feedback costs 2m+3; fixed reads cost 5m.

## Second-batch quotas

In the first batch ask x_i flags from petal i. Let e_i of them be erased and o_i read as ones. Set E=sum e_i and O=sum o_i. If the center is possible then O≤1, and a rival at i survives precisely when v_i=O+x_i−e_i−2o_i≤1. In a final fixed batch each surviving petal needs `5−E−O−v_i` additional flags: this is one more than the sum of both remaining lie budgets and the remaining erasures. Petals are disjoint, so the demands add exactly. A conflict in one petal can use all remaining erasures even though a single adversary need not erase flags in every petal at once. Necessary quotas are physically possible because each petal began with at least five.

If all x_i=2 and O=0, only petals with an erasure survive. One erasure costs three second reads; two erasures split across petals cost four, and two in one petal cost three. With O=1 the petal containing the one costs at most three second reads. Another petal survives only if it used both erasures, in which case it and the first petal need one more flag each. Thus four second reads suffice, and the split-erasure branch attains four.

## Why no other opening ties

Put H=sum max(0,x_i−2), and call x_i=0 or 1 a low petal. On a wholly zero, unerased opening, each low petal has to reach a total of five reads. The total cost is at least 2m+H+3 times the number of low petals (meaning 2m+H+3·count_low). Two low petals, or one with H≥2, already exceed the target. With exactly one low petal and H≤1 an ordinary x_i=2 petal exists because m≥3. Answer zero except for one erased report there. The low petal needs 4−x_i further flags and the ordinary one needs three. The first batch plus these demands costs 2m+H+5.

If there are no low petals, any noncanonical opening has H≥1. If two ordinary petals are present, erase one flag in each and require four more reads, costing at least 2m+H+4. If exactly one is present, erase one there and require three more; H≥m−1≥2. If no ordinary petals are present and some x_i=3, erase two there and require two more; H≥m≥3. If all x_i≥4 the first batch alone exceeds the target. This proves uniqueness and does not require equal petal capacities.

Scope: exact two-batch read budgets in a marked abstract observer model. The disjoint-site condition is essential; no transfer to actual consecutive primes is asserted. The proof uses the [physical-slot distinction](https://github.com/eliottcassidy2000/math/commit/39eabe432499df57f5a983f114b95f57f3ec1af5) rather than treating equal truth columns as one reusable query.

```js
function two(m,t,e){
 const D=2*t+1+e;let best=m*D,A=[];
 function cost(x){
  let r=0;
  const a=[],b=[];
  function scan(i,E,O){
   if(i===m){
    let z=0;
    for(let j=0;j<m;j++){let v=O+x[j]-a[j]-2*b[j];if(v<=t)z+=D-E-O-v;}
    r=Math.max(r,z);return;
   }
   for(let k=0;k<=Math.min(x[i],e-E);k++)for(let j=0;j<=Math.min(x[i]-k,t-O);j++){
    a[i]=k;b[i]=j;scan(i+1,E+k,O+j);
   }
  }
  scan(0,0,0);return x.reduce((s,v)=>s+v,0)+r;
 }
 function go(X,j,T){if(T>best)return;if(X.length===m){let c=cost(X);if(c<best){best=c;A=[];}if(c===best)A.push(X);return;}
 for(let k=j;k<=D;k++)go([...X,k],k,T+k);
 }
 go([],0,0);return {m,t,e,best,A};
}
for(let m=3;m<=10;m++){const r=two(m,1,2);if(r.best!==2*m+4||r.A.length!==1||r.A[0].some(x=>x!==2))throw Error(JSON.stringify(r));}

```
