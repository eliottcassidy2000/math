# A finite exact height test for arbitrary weighted Gilbreath masks

The [binary Pascal-pulse result](https://github.com/eliottcassidy2000/math/blob/835a1fe8f0cbf8e13b7bf24437a9b5024cc07f8d/research/riemann-gilbreath-dyadic-block-pascals-and-single-height-pair-test.md) naturally asks about unequal weights. Universal commutation can be decided by a finite height bank for *every* integer mask, even without a classification. The bound depends on the largest mask weight and the depth; no conjecture about which short test passes is needed.

## Exact rational certificate

Let w have length L and nonnegative integer weights. A depth-L output is contained in two consecutive blocks, whose input heights are a and b. By positive homogeneity use a=t, b=1−t with 0≤t≤1. At any cell after j steps the value is a continuous piecewise-linear function of t. On each piece it has the form αa+βb with integer coefficients, and |α|+|β| is at most the sum of the j-th Pascal weights times the corresponding fine-cell mask weights. This follows from weighted triangle inequality when subtracting adjacent cell forms, and the outer absolute value just reverses their two coefficients on each piece. In particular for width L and maximum mask weight H every norm is at most 2^j H.

A *new* breakpoint at step j lies at a zero of one such pre-absolute-value linear form. For a genuine interior root, α and β have opposite signs. Hence t=|β|/(|α|+|β|), with reduced denominator at most 2^j H. Old breakpoints were created earlier, so every breakpoint after L steps lies in the Farey bank of order 2^L H. Also include the target kink t=1/2 (already in the bank for L,H≥1) and the endpoints. It follows that checking every coprime integer input pair (a,b) with a+b≤2^L H, including (0,1),(1,0), is sufficient and necessary: both desired functions are affine between successive bank points, and equality at the endpoints proves equality throughout. This tests arbitrary real nonnegative tapes as well as integer ones. An implementation need not generate the whole Farey bank; it can propagate the actual linear pieces and insert only their roots.

## Short weighted masks

For the bounded families below a much smaller test works: just (0,1),(1,0),(3,1). The survivors are exactly the positive integer multiples of the shifted Pascal masks in the indicated boxes; their full universality follows from the earlier sufficiency proof.
     
    length L     max permitted weight H     tested nonzero masks      survivors
        2                   9                       99                    27
        4                   9                     9999                    90
        8                   3                    65535                   108

At length 2 the two endpoint tests alone suffice for **all** weights: for w=(u,v), u,v>0 and unequal, reverse w if needed so u>v. The first output on the pair (1,0) is ||u−v|−v|=|u−2v|<u. One-site masks and equal weights are the three scalar Pascal types. At larger lengths the table is finite only.

For w=(3,0,0,1), the (3,1) test already passes, but the pair (17,16) fails (and the single-pulse tests already rule it out). So the single binary certificate does not automatically generalize to unbounded mask heights.

## Replay

```js
function test(w,a,b){
 let x=w.map(v=>a*v).concat(w.map(v=>b*v));
 for(let j=0;j<w.length;j++)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 return x.every((v,i)=>v===w[i]*Math.abs(a-b));
}
for(const [L,H,expected] of [[2,9,27],[4,9,90],[8,3,108]]){
 const P=new Set;
 for(let s=0;s<L;s++)for(let r=0;s+r<L;r++)for(let h=1;h<=H;h++){
  const w=Array(L).fill(0);
  for(let j=0;j<=r;j++)if((j&r)===j)w[j+s]=h;
  P.add(w.join());
 }
 let count=0;
 for(let m=1;m<(H+1)**L;m++){
  let k=m;const w=Array.from({length:L},()=>{const d=k%(H+1);k=(k-d)/(H+1);return d;});
  const good=test(w,1,0)&&test(w,0,1)&&test(w,3,1);
  if(good!==P.has(w.join()))throw Error("classification");
  count+=good;
 }
 if(count!==expected)throw Error("count");
}
if(!test([3,0,0,1],3,1)||test([3,0,0,1],17,16))throw Error("counterexample");
```

The point of the Farey certificate is to retain the order of the affine regimes and a bounded common set of rational inputs. It is a tape theorem, not a proof that actual prime gaps enforce Gilbreath's leading wall.
