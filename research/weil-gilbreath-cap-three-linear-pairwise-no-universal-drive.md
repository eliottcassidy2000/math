# Cap three: linear-time pairwise observation, but no universal single run

Use the cap-three difference strip from [Littlewood's pairwise observer](https://github.com/eliottcassidy2000/math/blob/54dd9a1657b7dab277bc4b48db01fec860271de5/research/littlewood-gilbreath-cap-three-two-boundary-observability.md), with heights and probes in {0,1,2,3}. Two records are equivalent when both boundaries of their difference triangle agree. Here are two different outcomes:

* A specified pair of inequivalent width-k records can always be distinguished in **at most 5k−3 new outputs**, a linear bound.
* There is **no single preset drive**, of any length, that distinguishes every boundary record once k≥3. There is **no universal single-run adaptive drive** once k≥4, even with the old terminal value known. At width 6 this impossibility holds even with the full old right edge given before the first probe.

These are synthetic comparisons, not claims about prime gap sequences.

## Use endpoints as permutations during the entire control phase

As in Littlewood's proof, keep the left edge b=(b_1,...,b_k), updating by c_0=x and c_j=|c_(j−1)−b_j|. Read c_k at the wall with delay k−1; before that the old right edge is read unchanged. Over F2 the parity update is v↦Jv+u(x mod 2), where J is the lower triangular all-ones matrix, u is the all-ones column. The system can reach zero in k steps: with L=J−I the controllability columns L^a u have their first nonzero entries at a+1. The last-coordinate zero-input observations separate states in k consecutive times since the final nonzero position of e_k^T L^a is k−a. The triangular binomial basis change makes the same statements for powers of J. These facts also hold on any initial prefix of the cascade.

If the old right edges differ, no intervention is needed. If the left-edge parities differ, linear observability distinguishes with zeros. Otherwise let i be the first differing coordinate, so the pair is equal before i and differs there by 2. Use Littlewood's cleanup for 2i−1 steps: choose the input parity to make the common incoming stage-i value have the same parity as stage i, preserving the difference, while making its outputs even. After the first step the common parity prefix advances by the strictly upper triangular suffix-XOR map when this protection continues, so after i steps the prefix is even. Clear its divided-by-two bits in i−1 more steps using binary controllability and even inputs. The prefix is now all zero; i holds 0 and 2 in some order.

**New step:** choose only the endpoints 0 and 3 for the next k probes. The common prefix stays in {0,3}, so stage i always receives 0 or 3, applying either the identity or the complement v↦3−v. Neither can erase a difference of 2. At the same time the parity input is freely chosen (0 or 1), so the full shared parity vector can be steered to zero in k steps, with no need to clean up between pulses. Both resulting cascades are entirely even and still distinct. Switch to zeros and read the binary cascade formed by halving each height. Some read among the current output and the next k−1 distinguishes them. Total cost including readout delay is (2i−1)+k+(k−1)+(k−1)≤5k−3. For pairs sharing the old right edge, in fact i<k. The replay below checked 3,698 distinct same-parity pairs of cascade states through width 20.

## Every possible first probe destroys a different pair

At width 3 the following pairs have identical old right edges within each row and different left edges. After the indicated first probe their new left edges agree:
```
first    strip A   strip B   common old right   common new left
  0       132       112           211                110
  1       210       010           010                100
  2       310       110           011                110
  3       221       201           111                110
```
One probe unavoidably merges two distinct initial records before they give any different wall output. All later outputs therefore coincide: their undriven output prefix is the same old right edge, and their driven outputs come from the identical new left cascade.

The pairs extend to every width by appending any common suffix. For first probes 1 and 2 the full first difference rows already agree and the right endpoints agree. For first probes 0 and 3 the first difference differs only at the first site, between 0 and 2, with common next height 1. Thus the entire second difference rows agree, including after padding. The original left edges then differ only at the first or second entry, and the new left edges still coincide. For a preset first input this proves failure at every k≥3. If k≥4 the common appended suffix can force any last height for *all four* counterexample pairs, so an adaptive first choice based on the old terminal value cannot avoid failure either. Randomized single-run strategies cannot guarantee exact identification on all strips: any input having positive probability for a given observed endpoint has a pair it merges on that branch.

At k=6 even being told the complete old right edge before starting is insufficient. Set A=132010, B=110010, C=130010, D=310010. All four have old right edge 010111 and distinct left edges. The pairs merged by first input 0,1,2,3 are respectively (A,B), (A,C), (D,B), (A,C). Their identical new left edges within each pair are, respectively, 110001, 021110, 110001, 201110. This assertion is only for width six; unlike the width-three pairs, the four strips need not keep one common complete right edge under arbitrary padding.

These distinguish two quantifier orders: choosing a test for a specified pair is possible and quick; choosing a first move on an unknown single specimen is sometimes fatal. One can instead use several resettable copies (a different experimental model).

## Replay of linear control on cascade states

```js

const F=(a,x)=>a.map(v=>x=Math.abs(x-v));
const par=a=>a.map(v=>v&1);
function control(v) {
 const k=v.length, end=(s,w)=>{for(const x of w){let b=x;s=s.map(y=>b^=y)}return s};
 const zero=Array(k).fill(0),goal=end(v,zero);
 const C=Array.from({length:k},(_,i)=>end(zero,Array.from({length:k},(_,j)=>+(i===j))));
 const A=goal.map((q,i)=>C.reduce((m,col,j)=>m|(col[i]<<j),q<<k));
 for(let j=0;j<k;j++){let i=A.findIndex((a,i)=>i>=j&&a>>j&1);if(i<0)throw Error("singular");[A[i],A[j]]=[A[j],A[i]];for(let i=0;i<k;i++)if(i!==j&&(A[i]>>j&1))A[i]^=A[j];}
 return A.map(v=>v>>k&1)
}
function sep(a,b){
  let k=a.length,i=a.findIndex((x,j)=>b[j]!==x),w=[];
  if(i<0)return null;
  const step=x=>{a=F(a,x);b=F(b,x);w.push(x);};
  if(par(a).join()===par(b).join()){
    for(let t=0;t<=i;t++)step(a.slice(0,i+1).reduce((s,v)=>s^(v&1),0));
    for(const v of control(a.slice(0,i).map(x=>x>>1)))step(2*v);
    if(a.slice(0,i).some(Boolean)||b.slice(0,i).some(Boolean)||a[i]===b[i])throw Error("cleanup");
    for(const v of control(par(a)))step(3*v);
    if(a.some(x=>x&1)||b.some(x=>x&1)||a[i]===b[i])throw Error("protect");
  }
  for(let j=0;j<k;j++){if(a.at(-1)!==b.at(-1))return w;step(0);}
  throw Error("not separated");
}

let count=0,ss=13;
const rng=()=>ss=(Math.imul(ss,1664525)+1013904223)>>>0;
for(let k=2;k<=20;k++)for(let j=0;j<200;j++){
 let a=Array.from({length:k},()=>rng()>>>30),b=a.map(v=>(rng()>>>31)?v^2:v);
 let i=a.findIndex((x,j)=>x!==b[j]);if(i<0)continue;
 let w=sep(a,b);if(!w||w.length>2*i+2*k)throw Error("length");count++;
}
if(count!==3698)throw Error(count);
```

Archive comparisons: [ordered frontier compression](https://github.com/eliottcassidy2000/abstract-structures/blob/eeee16d26d32b1d9bd397f51312afe2ff84eede9/abstract-concepts/ordered-frontier-exact-observer-compression.md) requires nested future reachability, which the incompatible first-move pairs violate; the [Selfridge observer](https://github.com/eliottcassidy2000/abstract-structures/blob/eeee16d26d32b1d9bd397f51312afe2ff84eede9/abstract-concepts/selfridge-observer-adaptive-depth-and-temporal-spectrum.md) separates fixed from adaptive probes with nondestructive access, while here a probe can destroy a distinction; the [unrestricted two-boundary observer](https://github.com/eliottcassidy2000/abstract-structures/blob/4711ecc2e86b7aea72175cb79994c236810ce8a4/abstract-concepts/gilbreath-arbitrary-strip-exact-two-boundary-observability.md) gives an actual universal drive and therefore needs a genuinely different input budget. The [width-five/six mixed-sign caps](https://github.com/eliottcassidy2000/math/blob/734f575ddda63283e64bfc0cab03b2f995f503c0/research/weil-gilbreath-mixed-sign-probe-caps-width-five-six.md) remain about the shorter fixed horizon, not this impossibility at cap three.
