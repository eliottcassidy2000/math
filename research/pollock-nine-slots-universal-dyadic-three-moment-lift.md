# Nine slots give the sharp dyadic three-moment lifting bound

Write S=Σx, Q=Σx², J=Σ(x³−x)/6. Nine pairwise distinct positive indices suffice at every dyadic modulus to hit any admissible (S,Q,J), where admissibility is Q≡S mod 2. Eight miss (0,0,2) mod 8. This is local, not a bound on positive integer size.

Set C=S+6J=Σx³. The finite check gives a nine-slot tuple for every admissible bank of residues mod 32, using at least three distinct classes mod 4. In three such slots, the Jacobian columns (1,2x,3x²) of (S,Q,C) have determinant of valuation two: the Vandermonde has one even difference of valuation one. For error divisible by 2^n, n≥5, the inverse Jacobian gives a correction divisible by 2^(n−2), and the quadratic and higher remainder is divisible by 2^(2n−4), hence by 2^(n+1). These corrections preserve the marked mod-four classes and converge to the requested 2-adic moments. Passing to mutually distinct positive representatives mod 2^(k+1) preserves S,Q,J modulo 2^k.

Replay (the low four bits retain which mod-four classes were used):
```js
function check(m,k,marked){
 let A=new Set([0]);
 for(let j=0;j<k;j++){
  const B=new Set;
  for(const e of A)for(let x=0;x<2*m;x++){
   const f=e>>4,s=(Math.floor(f/(m*m))+x)%m,q=(Math.floor(f/m)+x*x)%m,J=(f+(x**3-x)/6)%m;
   B.add(((s*m*m+q*m+J)<<4)+((e&15)|(1<<(x%4))));
  }A=B;
 }
 const fail=[];
 for(let s=0;s<m;s++)for(let q=s%2;q<m;q+=2)for(let J=0;J<m;J++){
  const key=(s*m*m+q*m+J)<<4;
  if(!(marked?[7,11,13,14,15]:Array.from({length:16},(_,i)=>i)).some(b=>A.has(key+b)))fail.push([s,q,J]);
 }
 return fail;
}
if(check(32,9,true).length)throw Error("seed");
const f=check(8,8,false);
if(f.length!==18||!f.some(([s,q,j])=>s===0&&q===0&&j===2))throw Error("lower bound");
```

Compare the [fixed-moment ladders](https://github.com/eliottcassidy2000/math/blob/158a53c0c453d46a1062818ce62121a4e53fd43a/research/pollock-six-slot-fiber-ladders-and-crt-marked-scale.md) and [the fixed fourteen-slot distinct interval theorem](https://github.com/eliottcassidy2000/math/blob/b61d4836abcad65c055fbdd2186bf34d71fdecfb/research/pollock-fixed-fourteen-slot-distinct-cubic-intervals.md). The local theorem hits arbitrary admissible lower-moment residues, while an exact integer interval proof can choose its own moments.
