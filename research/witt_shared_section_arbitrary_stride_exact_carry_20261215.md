# A shared Witt section: exact price for any marked shortcut

This extends the [unit and double-return test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3c1c523b29273b7ebb38d8dbdf9bb4f97553a5fc/notes/marked-witt-unit-return-two-stride-incompatibility.md). The [Lean coordinate trace](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7fcde7b29581741d99c8603bd623b1bf6357843e/sources/hardy_project11_higher_witt_coordinates_and_sharp_unit_return_20261215.md) explains where same-carrier Witt addition occurs. This calculation concerns the integer Witt chart and **marked lifts**, not all additive groups over an extension residue field, or the existence of an arithmetic operation between primes.

Let N=p^n with n≥1. Fix the translation by +1 on Z/(pN) and its power +k for 1≤k<N; reduce addresses modulo N. For a section s from Z/N to Z/(pN), let D_k(x)=(s(x)+k−s(x+k))/N in F_p, and call the address broken when D_k is nonzero. Quotient notation is well-defined because the numerator is in the subgroup N·Z/(pN).

## One unit break forces k shortcut breaks

The telescoping identity D_k(x)=Σ_(0≤j<k) D_1(x+j) holds with the same section and actual marked lift. Also Σ_x D_1(x)=1, so one unit break has value 1. Exactly k starting addresses traverse it. Hence with optimal unit support (one break), the entire vector of shortcut break counts is 1,2,…,N−1. For example choosing the section with ordinary representatives attains these counts simultaneously; choosing the shortcut lift independently could change them.

## One shortcut break gives an inverse-and-carry formula for unit breaks

Now assume k is prime to p. Let h∈{1,…,N−1} be k^−1 mod N and write hk=1+cN. The k stride is a single address cycle. Its defect sum is k in F_p. If it has exactly one break, that break has value k. Since h repetitions of the same k lift differ from the marked unit lift by cN, the unit defect is
```
D_1(x) = sum of the h successive k-defects from x − c .
```
Exactly h starting addresses hit the exceptional edge on this path. Thus the unit district sizes and marks are h with value k−c and N−h with value −c. Its exact break count is h if c=0 mod p, N−h if c=k mod p, and N otherwise. All three possibilities really occur: (p,N,k)=(3,27,4) gives 20; (3,9,4) gives 7; (3,9,5) gives all 9. The inverse alone does not give the answer: the top digit c of the inverse product matters.

A one-break k-section always exists: start at one address, prescribe zero on N−1 edges of the single k cycle, and choose its last defect to be k. Starting from any lift, propagate s from the prescribed defects; the defect sum guarantees closure. So these are exact endpoint profiles on the allowable set of shared sections. This does not claim the whole Pareto frontier when both counts exceed one.

The analogous comparison for any two unit strides a,b reduces to the same formulas after multiplication by the inverse of a in Z/(pN), taking the *actual* lift of b/a, not merely its low address. Adding N to a shortcut shifts the defect at **every** address by one. For an arbitrary normalized lift k+uN, the defect formula is the displayed D_k plus u, and the counts follow by comparing each mark with −u.

## Extending the residue field does not lower these endpoints on the integer subchart

Keep the same marked integer addresses inside W_n(F_q), and let the section take values in W_(n+1)(F_q), for any q=p^f. The defect now lives in the increment p^n W_(n+1)(F_q), naturally an additive copy of F_q. Each cycle total still lies in the prime field and is 1 or k respectively, so a single break has that exact prime-field value. The inverse formula likewise only uses the integer carry c. The endpoint counts are unchanged even though other sections can use extra top-digit directions. This is a contrast to the [principal-unit interpolation degree](https://github.com/eliottcassidy2000/math/blob/35e20228ce81d05e1095a1a500b8cedc7b34d5c5/research/project11_principal_unit_inverse_exact_interpolation_degree_20261215.md): that problem enlarges the whole evaluation ball, whereas here only the lifts of one fixed cyclic subchart were enlarged. No claim is made about a section on all of W_n(F_q).

## Archive test and replay

The [marked Sierpiński staircase](https://github.com/eliottcassidy2000/absolute-shtuka/blob/484217e34b23e25a3a24b841a64e1022e8cd6c29/sources/project11-weighted-filtration-sierpinski-staircase-and-degrees.md) separates the degree of a certificate from what the later norm reads. Here the cyclic step count h and the final hidden carry are similarly distinct: to recover the branch of the answer one must read modulo pN, not just modulo N. The [frozen-shear carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/a9a1195b8ccf52e76f8302744bcaf271024c5997/abstract-concepts/frozen-shear-carry-cost-is-signed-range.md) makes the companion point in a different model, where a return can hide intermediate wraps. The translations repeated-sum gate and numerology literal-frame census are reminders to hold one rule fixed across uses rather than recompute it from separately successful tests. The source-facing question is which released comparison actually fixes a shortcut by composition and reads the retained coordinate.

The finite replay exhausts 124,835 sections up to an overall lift translation, checking both implications at every unit stride:
```js
for (const [p,N] of [[3,9],[5,5],[7,7]]) {
  const strides=[];
  for(let k=1;k<N;k++) if(k%p) {
    let h=1; while((h*k)%N!==1) h++;
    strides.push([k,h,(h*k-1)/N]);
  }
  for(let s=0;s<p**(N-1);s++) {
    let z=s; const A=[0];
    for(let i=1;i<N;i++){ A.push(z%p); z=Math.floor(z/p); }
    const count=k=>A.reduce((j,a,x)=>j+Number(((x+k>=N?1:0)+a-A[(x+k)%N])%p!==0),0);
    const u=count(1);
    for(const [k,h,c] of strides) {
      const b=count(k), want=h*Number((k-c)%p!==0)+(N-h)*Number(c%p!==0);
      if((u===1&&b!==k)||(b===1&&u!==want)) throw Error("endpoint profile");
    }
  }
}
```
