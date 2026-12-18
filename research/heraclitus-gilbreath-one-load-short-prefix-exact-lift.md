# A cap-three one-load lift is decided on a short prefix, independent of tape length

This extends [Euclid's exact cap-three lift criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5888ce60b29d395411dd53621e08ee30d4d833f8/concepts/local-update-global-read/gilbreath-one-gate-exact-height-three-lift-test.md). Let the T-bit gate word's last nonzero row be the all-one row at depth t<T. Put P equal to the least power of two strictly greater than t (also P=1 at t=0), and put r=(T−t) mod P. Prescribe an admissible initial height parity word p, i.e. Δ^t p=1. For any fixed gate seed and parity seed:

1. The existence of a hot cap-three lift depends on the length only through r.
2. If a hot lift exists, one can choose all nontrivial upper height bits inside the first **r+t+1≤P+t** positions.
3. Even the minimum number of upper height bits needed depends only on r. It is the minimum degree of a nonzero term in a Boolean polynomial built from the short prefix, and is at most t+1.

Thus the first 2^t height-parity seeds suffice, and no integer-height scan around the whole tape is required. This is a theorem about this cap-three gate model, not about prime gaps.

## Proof: translate one short polynomial

Write h_j=p_j+2q_j with q_j∈F₂. The gate and parity rows are both fixed by their first t bits and Δ^t b=Δ^t p=1. These may be continued by the same triangular recurrence on the right. Both have period dividing P: over F₂, Δ^P=1+S^P, and Δ^(P−t) applied to the constant one row gives zero. Let F_i(q_i,…,q_(i+t)) be the indicator that the height at site i of depth t is 3, written in its unique multilinear Boolean polynomial. The finite t-step nonlinear triangle defines F_i, and periodicity gives F_(i+P)=τ^P F_i, where τ shifts all height-bit labels up by one. Each F_i has zero constant term: if all q=0, every original height is 0 or 1 and remains binary.

The prescribed parity makes that depth-t row odd. By the linked criterion, the terminal height is 2 exactly when the XOR of F_i over the submasks i of T−t equals one. Write T−t=Pu+r. The submasks are i=Pj+k, with j a submask of u and k a submask of r. Thus the Boolean read is
`R = ⊕_(j⊂u) τ^(Pj) Q,     Q = ⊕_(k⊂r) F_k.`

If Q=0 all lifts are cold. Otherwise fix any nonzero homogeneous part of Q and select one of its monomials with the **smallest occurring variable index**. The term with j=0 contains this monomial, and no positive translate can contain it, because translating strictly raises the least occurring index in that homogeneous part. Thus that part of R is nonzero. This also proves equality of the least nonzero degrees of R and Q. If S is the support of such a monomial in the least nonzero degree, setting precisely those q indexed by S to one makes R=1: proper submonomials have smaller degree and vanish, and distinct monomials of the same degree do not fit in S. All its indices lie within 0,…,r+t. Conversely any input with fewer ones gives zero. This handles cancellation across overlapping t-step cones without assuming their outputs independent.

## Explicit classifications at t=2 and t=3

Initial gate seeds below are integers whose binary digits are read least significant bit first. The allowable seeds at each r, after allowing any of the 2^t parity seeds, are:

| Last gate row t | r=0 | r=1 | r=2 | r=3 |
|---:|:---|:---|:---|:---|
| 2 | 0 | 0,1 | 0,3 | 0,1,2,3 |
| 3 | 0 | 0,1 | 0,2 | 0,1,2,4 |

For each of these seeds even one upper height bit is enough for a suitable initial parity. These are all lengths T>t, not just the four representative lengths. The family t=1 recovers why the two ends matter for alternating gates. For t=2,3 the table is checked by evaluating each local Boolean function on the 2^(t+1) input masks and taking its binary Möbius transform. Given t, this is at most O(P·4^t·(t+1)^2) elementary operations over all parity seeds for one gate seed, independent of tape length.

```js
function lift(T,t,g){
 const seq=(init,n)=>{let a=Array.from({length:t},(_,i)=>init>>i&1);for(let i=t;i<n;i++){let x=1;for(let j=0;j<t;j++)if((j&t)===j)x^=a[i-t+j];a.push(x);}return a;};
 const b=seq(g,T),by=[];for(let p=0;p<2**t;p++){let a=seq(p,T+1),S=new Set();
 for(let i=0;i<=T-t;i++)if((i&(T-t))===i){let F=[];
  for(let m=0;m<2**(t+1);m++){let H=a.slice(i,i+t+1).map((x,j)=>x+2*(m>>j&1)),B=b.slice(i,i+t);
  while(B.length){H=B.map((x,j)=>Math.abs(H[j]-H[j+1])-2*(x===1&&Math.min(H[j],H[j+1])===0&&Math.max(H[j],H[j+1])>=2));B=B.slice(1).map((x,j)=>x^B[j]);}F.push(+(H[0]===3));}
  for(let j=0;j<=t;j++)for(let m=0;m<F.length;m++)if(m>>j&1)F[m]^=F[m^(1<<j)];
  for(let m=0;m<F.length;m++)if(F[m]){const k=BigInt(m)<<BigInt(i);if(S.has(k))S.delete(k);else S.add(k);}
 }
  let d=5,w=0n;for(let k of S){let l=k.toString(2).replaceAll("0","").length;if(l<d){d=l;w=k;}}
  by.push([d===5?null:d,w.toString()]);
 }
 return {b:b.join(""),by};
}
const expect={2:[[0],[0,1],[0,3],[0,1,2,3]],3:[[0],[0,1],[0,2],[0,1,2,4]]};
for(const t of [2,3])for(let r=0;r<4;r++){
 const T=t+(r||4), actual=[];
 for(let g=0;g<2**t;g++){
  const v=lift(T,t,g).by;
  if(v.some(([d])=>d!==null)){
   if(!v.some(([d])=>d===1))throw Error("not a one-bit witness");
   actual.push(g);
  }
 }
 if(actual.join()!==expect[t][r].join())throw Error("phase table");
}
```

This is an exact finite carry register: the polynomial remembers which named bits interact before the final Pascal read, while the dyadic period removes all dependence on the number of repeated high blocks.
