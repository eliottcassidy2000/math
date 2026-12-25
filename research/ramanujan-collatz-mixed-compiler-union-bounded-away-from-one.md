# The separated mixed-root compiler covers at most 0.76 of the 3-adic source bank

2026-12-25. This answers the all-order union question in the [separated mixed-root compiler](https://github.com/eliottcassidy2000/each-problem/commit/449039e8d00e7daf7a40b0cc0f5d58fc5b596728). Its negative high-exponent offsets have a physical interpretation as a *finite inverse prefix from shifted zero*, which retains far fewer possible states than its formal word count suggests. The remaining inverse suffix then pays the [quadratic first-shrink tariff](https://github.com/eliottcassidy2000/math/commit/de8acdd43a01933b1f90e1512cc75b232f243c61). This controls the union across all surplus budgets, even though the separation guard must grow with the budget.

## Result
Under the source compiler's hypotheses, in normalized conditional Haar measure on Z_3, the union of all source residue classes for d≥1 and strict mixed-inverse slope is at most 0.76, even allowing its unique double split. More precisely the exact rational sum constructed below is <0.759053. In particular the limiting union as D increases is bounded away from one: over 24% remains outside *this particular compiler*. It does not follow that these residues lack other smaller-root joins, or that any positive integer fails to converge.

## 1. Convert negative added exponents to an actual zero-side inverse prefix
Use the compiler's shifted source U=n+1, odd surplus d, even surplus s, split flag ε∈{0,1}, and p=s−ε extra even terms. Its exact extra sum is
    A = Σ_(l=1)^p 3^(z_l)/2^(z_l+ε+l),
with z_l nondecreasing, z_l≤d, A∈Z_3, U≡A mod3^d, and strict slope 2^(d+s)/3^d<1. Define L=max(0,−min z_l) if nonempty, and L=0 otherwise. Shift the exponents by L. They are precisely the even-suffix exponents of a binary word of d+L odds and p evens. Let R_W=Σ 3^(z_l+L)/2^(z_l+L+l) be its standard shifted residue. Then
    A=2^(−ε)(2/3)^L R_W,
    m+1=(2^(d+p+L)/3^(d+L)) [(3/2)^L 2^ε U−R_W].
Thus the compiler's congruence is exactly the legal inverse word in Z_3 from the virtual target U_0=(3/2)^L 2^ε U. More explicitly it implies R_W≡U_0 mod3^(d+L). Legal inverse maps in shifted coordinate are E^−1(U)=2U−1 and O^−1(U)=2U/3 when divisible by 3. Endpoint integrality implies legality of every intermediate inverse step: once a negative 3-adic valuation arises, multiplying by a unit and subtracting one preserves it, while dividing by 3 decreases it further.

If L=0, this is an ordinary inverse suffix starting at 2^ε U, with d odds and p evens. Its inverse slope is <2^(−ε).

If L>0, the first reverse letter is E (some shifted exponent z_l+L is zero). Follow the inverse word up to and including its L-th reverse odd, with q evens used by then. Every reverse-odd legality through those L divisions depends only on the residue of the initial target mod3^L, which is zero. Therefore this prefix is exactly legal from shifted zero. Write its resulting value there as −V. In the positive coordinate V this inverse path starts from 0, takes first E to 1, then uses E:V→2V+1 and O:V→2V/3 if V divisible by 3. Its final V is a positive even integer (last move O), and V≤2^q−1 because E at most doubles and adds one while O decreases. Moreover the actual prefix is unique for each attainable V: in the negative ordinary Collatz rail (equivalently positive V), the deterministic forward maps are V→(V−1)/2 on odd V and V→3V/2 on even V. The original inverse prefix has no zero after its first step, so reversing it gives the unique *first-return path from V to zero*. In particular its q and L are determined by V. For a fixed q the number N_q of possible positive V is at most 2^(q−1)−1. In fact N_1=0.

On the virtual initial target the identical inverse prefix gives the literal intermediate site
    U_1=2^(q+ε) U−V.
The remainder of the inverse word has d odds and p−q evens. Its inverse slope is 2^(d+p−q)/3^d <2^(−q−ε), by the compiler's strict bound. Thus the existence of any compiler candidate implies one of:
- an ordinary reverse word from 2^ε U shrinking its linear slope below 2^(−ε) (q=0, ε=0 or 1);
- for a named zero-side prefix state V at q≥1, an ordinary reverse word from 2^(q+ε)U−V shrinking its linear slope below 2^(−q−ε).

All these transformed targets are Haar in Z_3 because their affine coefficient is a unit. We intentionally overcount their union; no independence and no injectivity across different states is required.

## 2. Price the shrink event independent of source shift
Let U_q be the expected count of legal reverse words at the FIRST strict crossing of multiplier S=3^j/2^h>2^q (starting S=1). Each such word of j reverse odds has Haar legality 3^(−j) by its unique ternary residue. Under iid tilted letters with O probability 3/4, E probability 1/4, the word probability multiplied by S^(−2) is exactly 3^(−j). The log drift of this tilted walk is positive, so its first crossing is finite almost surely and
    U_q=E_tilt[S_τ^(−2)] ≤ 4^(−q).
This is the earlier quadratic first-shrink identity (strict crossing is used here, so the q=0 case does not stop trivially at zero length). At any finite horizon H a certified upper bound is
    U_q ≤ Σ_(h≤H,j) c_(q,h,j) 3^(−j) + 4^(−q) P_tilt(τ>H),
where c counts first-hit words at that depth and count. The finite-state walk recurrence computes this exactly.

The union probability is at most
    U_0+U_1+Σ_(q≥2) N_q(U_q+U_(q+1)).                  (1)

An entirely hand-computable coarse bound already makes this less than one. For q=0 the tilted first crosses at O, EOO, EEOOOO, E O E O O O with respectively one, two, four, four odd steps. Their total expected contribution is 1/3+1/9+2/81, and remaining tilted probability is 143/2048. Thus U_0≤1/3+1/9+2/81+143/2048. Use U_1≤1/4 and N_q≤2^(q−1)−1, q≥2. The tail in (1) is ≤(5/4)Σ_(q≥2)(2^(q−1)−1)4^(−q)=5/24. This gives union ≤1/3+1/9+2/81+143/2048+11/24<1 (about .997294). No computational assumption is needed for the strict separation from one.

## 3. Sharper finite exact calculation
We can count the actual zero-side prefix states by q evens without carrying L. Start the state list at q=0 with V=0. To pass from q−1 to q, take E at each old state, replacing V by 2V+1, and append that state and every successive O inverse 2V/3 while divisible by 3. This gives every allowable prefix with q evens, including precisely the even ending states counted in N_q. There are no duplicate paths to a state: the deterministic forward first-return argument proves that. Through q=20 this yields
[{"q":1,"N":0,"total":1},{"q":2,"N":1,"total":2},{"q":3,"N":0,"total":2},{"q":4,"N":1,"total":3},{"q":5,"N":1,"total":4},{"q":6,"N":2,"total":6},{"q":7,"N":2,"total":8},{"q":8,"N":5,"total":13},{"q":9,"N":7,"total":20},{"q":10,"N":10,"total":30},{"q":11,"N":14,"total":44},{"q":12,"N":22,"total":66},{"q":13,"N":36,"total":102},{"q":14,"N":54,"total":156},{"q":15,"N":70,"total":226},{"q":16,"N":105,"total":331},{"q":17,"N":158,"total":489},{"q":18,"N":251,"total":740},{"q":19,"N":376,"total":1116},{"q":20,"N":560,"total":1676}]
Then use the exact first-hit bound to horizon H=120 for q=0,...,21 in (1), and the geometric tail for q>20. The bound is
    U_0^(120)+U_1^(120)+Σ_(q=2)^20 N_q(U_q^(120)+U_(q+1)^(120))
      + (5/4)[2^(−21)−4^(−20)/3] < .759053.

The inequality is certified by integer arithmetic. Reproducible JavaScript:
```js
let prefix=[0n], Ns=[0n], Q=20,H=120;
for(let q=1;q<=Q;q++){
  let next=[], count=0n;
  for(let x of prefix){
    let v=2n*x+1n; next.push(v);
    while(v%3n===0n){v=2n*v/3n;next.push(v);count++}
  }
  if(new Set(next.map(String)).size!==next.length)throw Error("duplicate");
  Ns.push(count);prefix=next;
}
function bound(q){
  let cur=new Map([[0,1n]]), hits=new Map;
  for(let h=1;h<=H;h++){
    let next=new Map;
    for(let [d,c] of cur)for(let o of [0,1]){
      let j=d+o, target=3n**BigInt(j)>2n**BigInt(h+q)?hits:next;
      target.set(j,(target.get(j)||0n)+c)
    }
    cur=next;
  }
  let A=0n,B=0n;
  for(let [j,c] of hits)A+=c*3n**BigInt(H-j);
  for(let [j,c] of cur)B+=c*3n**BigInt(j);
  return A*4n**BigInt(H+Q+1)+B*3n**BigInt(H)*4n**BigInt(Q+1-q);
}
let D=3n**BigInt(H)*4n**BigInt(H+Q+1);
let B=Array.from({length:Q+2},(_,q)=>bound(q));
let N=B[0]+B[1];
for(let q=2;q<=Q;q++)N+=Ns[q]*(B[q]+B[q+1]);
let tailDen=12n*4n**BigInt(Q),tailNum=5n*(3n*2n**BigInt(Q-1)-1n);
let num=N*tailDen+tailNum*D,den=D*tailDen;
if(num*1000000n>=759053n*den)throw Error("bound");
console.log(Number(num)/Number(den));
```

## Scope
The compiler's separation hypothesis depends on the surplus bound D; our estimate is on the all-D union of its **source residue conditions**, not a fixed physical word at D=∞. The source's actual compiler had coverage 9803/19683 at D=9. This upper bound does not identify its exact limiting union; overlap between the shrinking-suffix witnesses could lower it considerably. It does prove that the separated compiler route alone cannot exhaust all sources, even if the finite word search is extended without a budget cap. The pure sparse frontier and the broader changed-context bank remain separate, and ordinary Collatz convergence is unresolved.
