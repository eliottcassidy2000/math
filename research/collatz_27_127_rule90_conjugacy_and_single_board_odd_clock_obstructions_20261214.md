# Collatz 27 and 127: overlapping Rule 90 cones and the single-board boundary

This follows the [September Collatz–Gilbreath comparison](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/05-knowledge/results/collatz_oscillation_gilbreath_20260926.md), the [Collatz-27 interacting glides](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/05-knowledge/results/collatz27_interacting_glide_blocks_20261129/README.md), the [paid source-127 exits](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/05-knowledge/results/collatz_paid_exit_127_20261012.md) and [today's common-endpoint/deletion cube](https://github.com/eliottcassidy2000/math/blob/bc4488bca5dcd14490db86ef8b665c02e91dfc65/research/collatz_27_127_common_endpoint_gate_cube_rule90_20261214.md). It uses the [joint Lucas support atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/81686f01faab2418478036b881d4e6d653d927e2/cards/marked-ray-escape/consecutive-lucas-blocks-exact-phase-and-and-closure.md) and the [integrally saturated gate bank](https://github.com/eliottcassidy2000/math/blob/41e3b09cd2e18a6e099e16e5329e9fcd5d33ff88/research/gilbreath_dyadic_coexisting_gate_interactions_erase_integral_defect_20261214.md). Do not confuse depth 127 with the [prime 127 in the Smith conductor of a dyadic top-bit mask](https://github.com/eliottcassidy2000/math/blob/89669cdb91652fbdfb031ba27d17f86cbbc5302b/05-knowledge/results/slack_seminar_dyadic_mask_odd_smith_prime_127_20261211.md), or the seed 27 with a [27-vertex Paley or other ternary carrier](https://github.com/eliottcassidy2000/math/commit/aa8b0582b92b36dcdd64798574f460b33c34a583).

## 1. Exact dynamical bridge at the parity level

For shortcut Collatz T let Q(n) be its parity itinerary, which [Bernstein–Lagarias](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13) identify as a conjugacy between T on the 2-adic integers and the one-sided shift S. Take the Pascal transform (Pq)_d=Σ_{j≤d} binom(d,j)q_j mod 2, the whole left-edge column of forward differences of this itinerary. The binomial identity for the product of two Pascal matrices gives P²=I mod 2; Pascal's identity gives PS=(I+S)P. Hence W=P∘Q is a bijective parity recoding and W(T(n))=(I+S)W(n). The map I+S is the forward-XOR Rule 90 cone after shear. This is a literal 2-adic parity conjugacy, but it says nothing about recovering integer heights from a parity side, or about which 2-adic addresses are positive integers.

At depth d and launch i the cone reads exactly q_(i+j) for j a binary submask of d, with XOR. The seed-27 and seed-127 cones **agree at both unshifted apices** d=27 and d=127: each is 0. The neighboring launch i=1 separates them, yielding 0 for seed 27 and 1 for seed 127 at both depths. Depth 27 uses 16 sites; depth 127 uses all 128. This is exact finite replay, not a generic statement about descent or the actual prime tape. In the Collatz endpoint cubes, switching the second bit on seed 27 (at itinerary site 3) affects launches {0,1,2,3} at depth 27; at seed 127 the second bit (site 8) affects {0,5,6,7,8}. At depth 127 the latter fills {0,…,8}. In all these cases launch zero sees only the XOR of the two switch bits, because both support masks meet there.

## 2. Actual orbits: even-to-odd additions cost a ternary digit

Fix a positive integer orbit and horizon N; write its bit at j as ε_j, its next state as y_j, and its number of odd steps before j as a_j. For any chosen optional set J, all its switches coexist at the orbit's original terminal value iff, at every j∈J,
```
 v_3(4 y_j+1) ≥ a_j+1 + #{i∈J: i<j and ε_i=0}.
```
This is a reference-orbit form of the gate compatibility test, and separates additions from deletions.

Proof: one switch at j changes the candidate input by ±2^j(4y_j+1)/3^(a_j+1). In an inclusion–exclusion mixed difference with latest changed bit j, each earlier changed bit i contributes the factor 3^(2ε_i−1)−1 to that single-switch expression. This is because an earlier inverse acts affinely on the last switch difference; changing that inverse changes only its multiplier in the difference. An earlier deletion contributes 2, an earlier addition contributes −2/3. The full cube has integer inputs iff its anchored Boolean mixed differences are integers, since this transform and its inverse are integral. For each possible latest j the worst denominator uses every earlier addition. An integral input for the inverse word has the advertised parities by the usual terminal congruence argument. It is automatically positive because nonpositive integers cannot map to a positive endpoint.

The archived deletion scan now extends to **all** optional sites, additions included. For 27 there are precisely sites {0,3}; for 127 precisely {0,8}. The corner inputs are respectively (27,82,83,250) and (127,382,383,1150) in the order neither, first, second, both. No even-to-odd addition is possible on these base orbits at any horizon beyond their second optional site. Checked through entry into the 1↔2 cycle: after that, y_j=1 or 2 gives v_3(4y_j+1)≤2 and a_j≥2. This strengthens the earlier deletion-only conclusion without conflating it with arbitrary choices of fixed bits.

## 3. Depth 127: full mod-3 single-board reachability in the frozen bank

Use the archived bank's alternating source gauge: a flat step multiplies a coefficient polynomial by 1+x, while selected toggles independently negate coefficients at that layer. In raw coordinates the final sum is zero; equivalently in the gauge the polynomial vanishes at −1. The available backward layers at depth 127 are 63,95,111,119,123,125,126.

The first five layers admit a concrete sign assignment with every incoming coefficient at layer 125 a unit mod 3. The replay below lists the 127-depth certificate. Now at 125, choose signs so adjacent inputs either have equal signs (nonzero sum mod 3) or opposite signs (zero sum). On a line these choices are independent; choose a first sign and solve successively. Thus the incoming row at 126 can have any requested zero/nonzero support with both extremes nonzero. At 126 choose all remaining signs independently. Thus **every** polynomial (1+x)A with deg A≤126 and end coefficients A_0,A_126∈{±1} is realized modulo 3 by one bank board. Equivalently every raw coefficient row of length 128 with zero sum and endpoint values ±1 is reached. This does not follow from having full span after order-three interactions; it is an exact single-board realization in the *frozen algebraic model*, not a claim that every sign board is realized by actual primes.

## 4. Mod 5 has an interior obstruction even with every signed gate

Let c be a raw apex coefficient row and put U_j=−Σ_{i≤j}c_i, for 0≤j<d. Backpropagating through the final expansion shows that U is the preceding coefficient row with its entries signed independently. When d≥2 that preceding row has zero sum. Therefore the vector U must admit signs with signed sum zero, over the integers or on any residue clock. This is stricter than the endpoint and total-sum tests.

For d∈{27,127}, prescribe U_0=U_2=U_(d−1)=1, and all other U_j equal to 5 if j is a submask of d−1, otherwise 0. Put c_j=U_(j−1)−U_j, padding U at both ends by zero. Then the raw endpoints (−1,+1) match the flat board exactly. Pascal gives c_j≡binom(d,j) mod 2, the integer sum is zero, and |c_j|≤binom(d,j) everywhere. But modulo 5 the preceding row would have exactly three nonzero coordinates, each ±1. No signed sum of three such values is zero modulo 5. Hence this response is **not** from any single signed board, even allowing all layers. At depth 127 the integer difference from the flat row divided by 2, after the source sign gauge, belongs to the saturated response lattice. It still has no single-board realization. The fact that 5 is also the rational shortcut clock 2³−3 of the 100 itinerary in the [old Paley–Collatz note](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_paley_bridge_20261001.md) is a coincidence of clocks here: this obstruction comes from a signed zero-sum condition, not that rational orbit.

## Exact replay

~~~js
const marks=[[0,27,36,54],[1,3,10,11,12,13,41,63,64,66,67,81,84,85,90,92,93,94,95],[1,2,4,10,11,16,17,23,24,26,30,36,50,51,53,57,65,75,81,84,85,86,89,92,99,103,104],[3,5,6,10,18,23,25,28,30,31,39,47,60,61,65,66,68,77,79,80,83,84,86,88,94,97,98,100,101,105,110,117,118],[1,2,7,8,9,12,13,14,19,21,22,23,28,34,35,37,38,40,43,51,56,59,60,67,69,72,75,78,80,88,90,91,93,97,101,105,106,110,115,117,118,119]];
const grow=(a,k,p)=>{for(let t=0;t<k;t++){const b=Array(a.length+1).fill(0);for(let i=0;i<a.length;i++){b[i]=(b[i]+a[i])%p;b[i+1]=(b[i+1]+a[i])%p;}a=b;}return a;};
let a=grow([1],63,3);
for(let i=0;i<marks.length;i++){
 for(const j of marks[i]){if(j>=a.length)throw Error('bad mark');a[j]=(3-a[j])%3;}
 a=grow(a,[32,16,8,4,2][i],3);
}
if(a.length!==126||a.some(x=>!x))throw Error('not the all-unit precursor');
// The last degree-125 and degree-126 toggles give any target with signed ends.
for(let t=0;t<80;t++){const w=Array.from({length:127},(_,j)=>j===0||j===126?1:Number((BigInt(t+1)*BigInt(j+7)**3n+BigInt(j))%3n));const q=[1];
 for(let i=1;i<a.length;i++){const z=q[i-1];q.push(w[i]===0?3-z:z);}
 const z=grow(q,1,3);
 if(z.some((x,i)=>(x===0)!==(w[i]===0)))throw Error('magnitude address');
}
const bitParity=(n)=>{let v=0;for(;n;n&=n-1)v^=1;return v;};
for(const d of [27,127]){
 const U=Array.from({length:d},(_,j)=>j===0||j===2||j===d-1?1:(j&(d-1))===j?5:0);
 const c=Array.from({length:d+1},(_,j)=>(U[j-1]??0)-(U[j]??0));
 const B=[1n];for(let j=1;j<=d;j++)B.push(B.at(-1)*BigInt(d-j+1)/BigInt(j));
 if(c[0]!==-1||c[d]!==1||c.reduce((m,x)=>m+x,0)!==0||c.some((v,j)=>BigInt(Math.abs(v))>B[j]||(BigInt(v)-B[j])%2n))throw Error('flat constraints');
 if(U.filter(x=>x%5).length!==3||U.some(x=>x%5!==0&&x%5!==1))throw Error('wrong obstruction');
}
const T=n=>n&1n?(3n*n+1n)/2n:n/2n;
function orbit(n,N){const a=[];for(let j=0;j<=N;j++){a.push(n);n=T(n);}return a;}
const wall=(a,d,i)=>{let x=0n;for(let j=0;j<=d;j++)if((j&d)===j)x^=a[i+j]&1n;return Number(x);};
function inverse(bits,y){for(let j=bits.length-1;j>=0;j--){if(bits[j]&&((2n*y-1n)%3n))return null;y=bits[j]?(2n*y-1n)/3n:2n*y;}return y;}
const val3=n=>{let i=0;while(n%3n===0n){n/=3n;i++;}return i;};
for(const n of [27n,127n]){
 const a=orbit(n,145),j2=n===27n?3:8;
 for(const h of [27,127]){
  const E=a.slice(0,h).map(x=>Number(x&1n));
  const S=[];let p=0;
  for(let j=0;j<h;j++){if(val3(4n*a[j+1]+1n)>=p+1)S.push(j);p+=E[j];}
  if(String(S)!==String([0,j2]))throw Error('wrong complete optional bank');
  const four=[0,1,2,3].map(z=>{const e=E.slice();if(z&1)e[0]^=1;if(z&2)e[j2]^=1;const x=inverse(e,a[h]);if(x===null||orbit(x,h)[h]!==a[h])throw Error('wrong merged endpoint');return x;});
  if(String(four)!==(n===27n?'27,82,83,250':'127,382,383,1150'))throw Error('seeds');
  if(wall(a,h,0)!==0||wall(a,h,1)!==(n===27n?0:1))throw Error('window split');
 }
 const at=a.findIndex(x=>x===1n);if(at<0||a.slice(0,at).filter(x=>x&1n).length<2)throw Error('future aliases');
}
// Direct verification of the addition cost for all small banks around actual words.
for(let n=1;n<=100;n++)for(let h=1;h<=7;h++){
 const a=orbit(BigInt(n),h),E=a.slice(0,h).map(x=>Number(x&1n));
 const r=E.map((_,j)=>val3(4n*a[j+1]+1n)-1-E.slice(0,j).reduce((x,y)=>x+y,0));
 for(let m=0;m<(1<<h);m++){let p=0,ok=true;for(let j=0;j<h;j++)if(m>>j&1){if(r[j]<p)ok=false;p+=1-E[j];}
  let direct=true;for(let v=m;;v=(v-1)&m){if(inverse(E.map((e,j)=>e^(v>>j&1)),a[h])===null){direct=false;break;}if(!v)break;}
  if(ok!==direct)throw Error('joint criterion');
 }
}

~~~
