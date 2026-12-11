# Exact mixed-gain repair spectra without enumerating the determinant-sized residue space

This extends Gauss's one-exception cycle formula to an arbitrary ordered cycle of gains ≥2. The full repair spectrum for each fixed error budget has a finite-state count independent of the determinant size. The order of the gains matters even on a triangle: reversal can change the number of graphically repairable residues while preserving the same Smith group.

## From the integral obstruction to cyclic mixed digits

Write the integral readings on a directed cycle as x_(i+1)−g_i x_i, and allow changes in [−q,q] at each reading. Eliminating around the cycle gives one obstruction class modulo M=product(g_i)−1. In the corresponding reverse cyclic order r_0,…,r_(l−1), put w_0=1, w_(i+1)=r_i w_i and R=w_l, so M=R−1. The repairable obstruction residues are, up to sign and multiplication by a unit, Σ d_i w_i mod M with d_i∈[−q,q]. Shifting every d_i by q translates the set, so its size equals the count for digits 0…Q with Q=2q. Changing the marked root cyclically rotates the radix order and multiplies the residue by a unit; reversing the cycle need not preserve the count.

For a target class, use canonical mixed-radix digits a_i∈[0,r_i−1] of its representative a∈[0,M−1]. Then it is attainable exactly when there is a cyclic sequence of carries c_0,…,c_l=c_0 satisfying
```
    0 ≤ c_i ≤ Q,    0 ≤ a_i + r_i c_(i+1) − c_i ≤ Q.
```
Indeed summing the differences of target and repair digits against w_i gives exactly (R−1)c_0. Conversely for a successful nonnegative digit sum, c_0=(Σd_i w_i−a)/(R−1) is a nonnegative integer; propagating carries forward using the congruence gives nonnegative integers and returns to c_0. To see the intermediate divisibilities, the identity modulo successive products w_(i+1) first fixes the carry at position 0→1 and then each later carry; equivalently take successive Euclidean quotients. The largest cyclic carry cannot exceed Q, since an incoming carry is at most this largest carry and each radix is at least 2. This is an exact test, not an approximation to real rounding.

## Counting residues, not multiple witnesses

Starting from a given c_0, the possible current carries are always an integer interval, or empty. If [L,H] is the interval at a step, its image after reading a digit a in radix r is
```
    [ max(0,ceil((L−a)/r)), min(Q,floor((H+Q−a)/r)) ] .
```
This follows because c+d over an interval of c and digits 0…Q fills [L,H+Q] without holes. Keep the vector of intervals, one row per initial c_0. For a fixed digit word this vector is a deterministic state. Count transitions by digit labels, adding multiplicities when they coalesce; at the end accept a state iff some row contains its own initial carry. This counts distinct digit words, not carry paths. Exclude the all-maximum digits (if accepted) because they represent the noncanonical integer M. At each transition only min(r,2Q+1) digits need testing: a>2Q is already too large to be produced by any incoming carry and nonnegative repair digit. For fixed q both the number of interval states and digit branching are bounded independently of the gains and the cycle length. For an actual accepted class choose a diagonal carry and backtrack the intervals to recover the repair readings and hence an integral vertex assignment. Monotonicity in q lets one binary-search the first full-coverage budget, which is at most ceil((max g_i−1)/2).

When all radices are at least Q+1, ordinary uniqueness gives min(M,(Q+1)^l) classes; when all are at most Q+1, every canonical word already uses allowed digits. The finite transfer takes care of intermediate gains, holes, and wraparound without either simplifying assumption.

## A reversal seam on three sites

Consider the two cyclic digit orders (2,3,B) and (3,2,B), B≥4, at q=1. They are reversals up to rotation and both have Smith order 6B−1. In the first, the two small digit weights 1 and 2 give every integer in [−3,3]; shifts by the remaining weight 6 fill [−9,9]. In the second the weights 1 and 3 fill [−4,4]; shifts by 6 fill [−10,10]. Both fit without modular collisions, so the counts are 19 and 21 respectively. Two-site reversal would merely change the marked root. Thus three marked sites are enough for genuinely different height-repair capacities with identical Smith list.

## Replay

```js
function repairCount(rad,q){
 const Q=2*q, n=Q+1,I=Array.from({length:n},(_,i)=>[i,i]),key=A=>A.map(r=>r?r.join(":"):"_").join(",");
 function next(A,r,a){
  return A.map(I=>{if(!I)return null;const [l,h]=I,L=Math.max(0,Math.ceil((l-a)/r)),H=Math.min(Q,Math.floor((h+Q-a)/r));return L<=H?[L,H]:null;});
 }
 const ok=A=>A.some((I,i)=>I&&I[0]<=i&&i<=I[1]);
 let tab=new Map([[key(I),[I,1n]]]),top=I;
 for(let r of rad){let v=new Map();for(let [A,w]of tab.values())for(let a=0;a<=Math.min(r-1,2*Q);a++){
   const T=next(A,r,a);if(T.every(x=>!x))continue;const k=key(T);
   if(v.has(k))v.get(k)[1]+=w;else v.set(k,[T,w]);
  }tab=v;top=next(top,r,r-1);}
 let z=0n;for(let [A,w]of tab.values())if(ok(A))z+=w;
 return z-BigInt(ok(top));
}
function brute(rad,q){
 let m=rad.reduce((s,x)=>s*x,1)-1,d=new Set([0]),w=1;
 for(let x of rad){let z=new Set();for(let a of d)for(let b=-q;b<=q;b++)z.add(((a+w*b)%m+m)%m);d=z;w*=x;}return BigInt(d.size);
}
let n=0;
function run(rad,g){
 if(rad.length===g){
  for(let q=0;q<=4;q++){if(repairCount(rad,q)!==brute(rad,q))throw Error([rad,q]);n++;}
  return;
 }
 for(let r=2;r<=5;r++)run([...rad,r],g);
}
for(let g=1;g<=5;g++)run([],g);
if(n!==6820||repairCount([2,3,4],1)!==19n||repairCount([3,2,4],1)!==21n)throw Error("census");
```
