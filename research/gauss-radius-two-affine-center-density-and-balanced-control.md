# Radius two: exact affine center density census and a balanced aperiodic control

At radius one every affine single-seed center is eventually constant or alternating. The [radius-two Zeckendorf example](https://github.com/eliottcassidy2000/math/commit/2f582aa66afadae8f5501f48cfbe292aa6f0ba53) already supplies a sparse aperiodic center. Here is a complete density census for the 32 homogeneous five-position stencils and a control with **both balance and aperiodicity** after adding the affine background.

## Exact finite automata

For L=Σ_(u∈U) z^u with U⊆{−2,−1,0,1,2}, write c_j(t)=[z^j]L^t mod 2 for j∈[−2,2]. A state is a five-bit linear functional of this vector, starting with the center bit only. Reading t from its least significant bit, substitution gives
```
c_j(2n)   = c_(j/2)(n)   if j is even, else 0,
c_j(2n+1) = Σ_(u∈U, j≡u mod 2) c_((j−u)/2)(n).
```
All new indices stay in [−2,2]. At the end evaluate on t=0, whose only live coefficient is at j=0.

Exactly **ten** stencil masks always accept, and for the other **twenty-two** the word `010110` sends every reachable state to zero. As zero is absorbing, among 2^ell times with ell binary places the fraction accepted is at most (63/64)^floor(ell/6) for each of these twenty-two stencils. This gives density zero also along all initial intervals. Thus a homogeneous radius-two stencil has fixed-center density either 0 or 1, even though density zero need not mean eventual extinction.

```js
const all=[];
for(let P=0;P<32;P++){
 const U=Array.from({length:5},(_,i)=>i-2).filter(i=>P>>(i+2)&1);
 function step(s,b){
  let t=0;
  for(let j=-2;j<=2;j++)if(s>>(j+2)&1)
   for(let u of b?U:[0])if((j-u)%2===0)t^=1<<((j-u)/2+2);
  return t;
 }
 const states=new Set([4]);
 for(const s of states)for(const b of [0,1])states.add(step(s,b));
 if([...states].every(s=>s&4))all.push(P);
 else for(let s of states){
  for(const b of "010110")s=step(s,Number(b));
  if(s)throw Error([P,s]);
 }
}
if(all.join()!=[4,5,6,7,12,14,20,21,28,31].join())throw Error("census");
```

## Both properties from a five-position affine rule

Take U={−2,−1,1} (mask 11 in this enumeration), and add constant one to the local rule. Since there are three taps, from zero background the uniform component alternates with t. The homogeneous pulse center has density zero by the certificate. It is nevertheless live at t=3, because the only central terms have displacements −2,+1,+1 in three orders, and Frobenius makes it live also at 3·2^j for every j≥0. Hence that pulse center is not eventually periodic (an eventually periodic density-zero binary sequence would be eventually zero). Adding the alternating background keeps it aperiodic, since adding back a periodic tape preserves eventual periodicity, and makes its limiting frequency exactly one-half.

Thus both fixed-center properties occur together at the smallest possible affine radius beyond the elementary window. The affine control is not a solution or an algorithm for the [Rule 30 prizes](https://rule30prize.org/).
