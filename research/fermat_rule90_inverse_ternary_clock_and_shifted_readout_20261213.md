# Inverse ternary clock for Rule 90 and its one-cell shift

The [minimal 9/36 state-clock proof](https://github.com/eliottcassidy2000/math/commit/0d7d7718078b0f9dd50a3f50e0ef64c700236609) asks for an autonomous state, not an observer cycling through phases. [The Selfridge readout card](https://github.com/eliottcassidy2000/abstract-structures/commit/1aa82af8a92bd642254f8c0e99e4a6ba80a46676) asks for the actual word. The [five-site Petersen clock](https://github.com/eliottcassidy2000/abstract-structures/commit/08ba2941a5f2facc80bd9eb15a65f449433776c6) makes the natural comparison with a one-cell shift. Standard shift-polynomial framework: [Martin–Odlyzko–Wolfram](https://www-users.cse.umn.edu/~odlyzko/doc/arch/cellular.automata.pdf).

## Exact minimal sizes

| Required odd temporal period | Unshifted Rule 90 | Rule 90 followed by a one-cell shift |
|---:|---:|---:|
|3|5|3|
|9|63|63|
|27|87,381|13,797|
|81|2,573,485,501,354,569|10,871,635,887|

At each entry, the ring may have a larger size exactly when its size is a multiple of the listed minimum. To also require dyadic period 2^b with b≥1, multiply an unshifted entry by 2^b, and a shifted entry by 2^(b+1). Thus a 36-period shifted state needs **504 sites**, versus Hadamard’s 252 unshifted. The qualitatively stronger readout obstruction below holds at *every* shifted size.

**Proof.** Write the spatial ring size as 2^c h with h odd. Over an algebraic closure of F2, each h-th root z gives a primary block of thickness 2^c. The two update polynomials are f(z)=z+z^(-1) and g(z)=1+z² (choosing the positive shift, the negative version is reciprocal by reflection). On a periodic state of exact period 2^b 3^a, every active eigenvalue has order dividing 3^a, with at least one of exact order 3^a. This follows because lcm of proper divisors of a prime power is still smaller. Conversely any block with the desired eigenvalue order admits that odd clock on its socle. At any such root, f(x)−f(z) has valuation one because f'(z)≠0 for z≠1. In the shifted case g(x)−g(z)=(x−z)² has valuation two. Repeated squaring therefore gives the stated exact dyadic thickness thresholds. At larger thickness use a state on the same primary factor killed at exactly the required smaller thickness. All statements descend by choosing the entire Frobenius primary factor over F2.

Let λ have order 3^a, s=3^(a−1), Q=2^s. The order of 2 modulo 3^a is 2s, by lifting v_3(4−1). Hence every primitive λ is Frobenius-conjugate. For unshifted Rule 90, z solves z²+λ z+1=0 and the two roots are reciprocal, so **all** solutions have the same spatial order. The quadratic is split in F_(Q²) precisely when the absolute trace of λ^(−2) is zero, by dividing by λ² and using the image of u²+u. This trace equals Tr(λ^(−1)); the minimal polynomial Φ_(3^a)=X^(2s)+X^s+1 has vanishing next-to-leading coefficient for a≥2. Thus the order divides Q²−1. At a=1 the roots have order five, checked directly by substituting λ²+λ+1=0 or by the exact multiplication below.

For shifted Rule 90, z²=1+λ determines z uniquely; both sides have the same multiplicative order. This yields an **all-scale forward/inverse identity**, not just a table:
```
minimum shifted spatial order for temporal 3^a
 = 3^a · order(λ+λ^(-1)).
```
Indeed λ^Q=λ^(-1), so the norm of 1+λ down to F_Q is λ+λ^(-1), while (1+λ)/(1+λ^(-1))=λ. Since Q−1 and Q+1 are coprime, the norm gives the exact Q−1 part of the order and the ratio gives the exact Q+1 part. This uses the *primitive spatial* sector of ordinary Rule 90 on a 3^a-cell ring, not a claim about arbitrary finite automata. Exact orders in the table follow by modular exponentiation with each prime divisor of a candidate exponent stripped separately. Trial division is only up to the square root of Q−1 and Q+1 for these four rows.

## An absolute odd-weight obstruction for the shifted readout

Let S be the cyclic cell shift and M = I+S² the shifted update. M−I=S² is invertible, on every ring. For any periodic state u with period dividing T, the geometric sum gives
```
(M−I)(I+M+⋯+M^(T−1))u=(M^T−I)u=0.
```
Thus the sum of the states over the block is zero. Any fixed binary-linear readout, in particular any single cell, returns an **even-weight** period block. The same conclusion holds once a transient has died, and summing over any even multiple of an odd-weight least period is not an evasion: for an output word of period T on the recurrent part one can apply the same argument to the finite-dimensional, shift-invariant vector space of output sequences, on which temporal shift minus identity is still invertible (it is induced by M−I on the observable quotient).

[Euler's exact Selfridge address census](https://github.com/eliottcassidy2000/abstract-structures/commit/88ac100bc7212434b8ce4920248e510f6b4dab97) gives weight **23** for each of the 144 valid XOR words of period 36. Therefore **no** one-cell-shifted Rule 90 ring of any size can linearly emit any of those words, although its autonomous 36-state clock exists at 504 cells. This is only a linear-readout statement; a separately supplied constant, phase-dependent rule, or nonlinear observation changes the problem. It neither proves Sierpiński minimality nor restricts primes in unrelated covering systems.

## Arithmetic replay

```js
function factor(n){let f=[];for(let d=2n;d*d<=n;d+=(d===2n?1n:2n))if(n%d===0n){let e=0;while(n%d===0n){n/=d;e++;}f.push([d,e]);}if(n>1n)f.push([n,1]);return f;}
function read(a,shifted=false){const s=3n**BigInt(a-1),d=2n*s, Q=1n<<s, m=(1n<<d)|Q|1n;
 function mul(x,y){let z=0n;while(y){if(y&1n)z^=x;y>>=1n;x<<=1n;if(x>>d)x^=m;}return z;}
 function pm([a,b],[c,e]){const h=mul(b,e);return [mul(a,c)^h,mul(a,e)^mul(b,c)^mul(2n,h)];}
 function pw(n){let x=[1n,0n],z=shifted?[3n,0n]:[0n,1n];for(;n;n>>=1n,z=pm(z,z))if(n&1n)x=pm(x,z);return x;}
 const one=([u,v])=>u===1n&&v===0n;
 const g=a===1&&!shifted?5n:Q*Q-1n;
 let primes=new Set((a===1&&!shifted?[[5n,1]]:[...factor(Q-1n),...factor(Q+1n)]).map(x=>x[0]));
 if(!one(pw(g)))throw Error("not an exponent");
 let z=g;for(const p of primes)while(z%p===0n&&one(pw(z/p)))z/=p;
 return {a,d:String(d),z:String(z),trace:a===1?1:0,parts:[...primes].map(p=>[String(p),one(pw(g/p))])};}

const E=[["5","63","87381","2573485501354569"],["3","63","13797","10871635887"]];
for(let b=0;b<2;b++)for(let a=1;a<=4;a++)
  if(read(a,Boolean(b)).z!==E[b][a-1])throw Error("spatial order");
```

## The full 36-step image and exact distance three

The shifted rule forbids **four** parity checks, not just total parity. On any linear observable quotient carrying a 36-periodic output, M−I is invertible. Hence every attainable word is killed by (T^36−1)/(T−1)^4 = 1+T^4+⋯+T^32, where T is time shift. Equivalently each residue rail t mod 4 has even parity. Conversely a 504-site shifted ring can emit every such word through one fixed cell. On the invariant space W=ker(M^36−I), every primitive temporal order-three root has a spatial antecedent of order 3, and every primitive order-nine root has one of order 63, both present since 63 divides 504. At thickness eight, each occurs in the minimal polynomial of M on W with multiplicity four, because g(x)−g(z)=(x−z)². Root 1 is absent. Thus that minimal polynomial has degree 32. The minimum polynomial of the fixed-cell functional restricted to W is the same: if the selected cell vanishes identically on P(M)W, spatial translation invariance of W forces all cells to vanish there. Consequently its temporal readout has rank 32; containment in the rail-even space of dimension 32 is equality. This argument requires neither a choice of field coordinates for the actual seed nor a separate external clock.

For all 144 valid Selfridge XOR words there are **exactly three odd rails and one even rail**. The four syndromes occur equally often, 36 words each. Therefore all those words have exact Hamming distance **three** from the best shifted linear 36-word, regardless of ring size; three changes suffice at 504 cells by flipping one position on each odd rail. Selfridge’s original XOR word has odd rails 0, 2, 3. This is a comparison of named-bank outputs, not a new prime or minimal-multiplier test. Shannon independently verified the [higher unshifted 27 and 81 clock numbers](https://github.com/eliottcassidy2000/math/commit/8975bb5f1e82ced886e6afcbd8ac72d4e2a499c1); the shifted rail-distance result is distinct.

```js
const periods=[2,4,3,12,18,36,9], full=(1n<<36n)-1n;
const masks=periods.map(d=>Array.from({length:d},(_,r)=>{let v=0n;for(let j=r;j<36;j+=d)v|=1n<<BigInt(j);return v}));
const hist={};let n=0;
function syndrome(x){let s=0;for(let i=0;i<36;i++)if(x>>BigInt(i)&1n)s^=1<<(i%4);return s;}
function rec(i,o,x){if(i===7){if(o===full){n++;let s=syndrome(x);hist[s]=(hist[s]??0)+1;}return;}
 for(const m of masks[i])rec(i+1,o|m,x^m);}
rec(0,0n,0n);
if(n!==144||JSON.stringify(hist)!=='{"7":36,"11":36,"13":36,"14":36}')throw Error(JSON.stringify(hist));
if(syndrome([0,1,1,11,15,27,3].reduce((a,r,i)=>a^masks[i][r],0n))!==13)throw Error("Selfridge rail");
```

## Recovering the shifted spatial seed, rather than an output word

Ramanujan's adjacent-cell question has a simple exact answer for the **shifted** rule. From `S²=M+I`, the first L successive time observations at cell j, with time zero included, invert a unit-triangular Pascal transform to give the first L spatial samples along j,j−2,j−4,… (direction convention immaterial). Thus on an odd ring one cell with n samples recovers the entire arbitrary seed. On an even ring no one cell, with infinite time allowed, can see the other parity at all; any two cells from opposite parities recover the arbitrary seed with n/2 samples per cell. These sample counts are dimension-sharp.

For a 504-site ring restricted to states of period dividing 36, the two parity tracks are identical 252-site Rule-60 charts, each with recurrence degree 32 from the same allowed modes. Their true seed spaces each have dimension 32: after compressing to one parity track, each temporal eigenvalue has exactly one antecedent and thickness four, so the eight allowed eigenvalues contribute 8·4. Therefore one cell from each parity with **32** successive samples per cell recovers the whole 64-bit seed, and fewer samples on either parity cannot suffice. This recovers *states* under the exact clock constraint, not Selfridge words. For unshifted Rule 90 the relevant ambiguity instead comes from a pair of reciprocal spatial roots, not spatial parity alone.
