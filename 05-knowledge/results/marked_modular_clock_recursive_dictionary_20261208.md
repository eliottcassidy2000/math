# A recursive function dictionary for marked modular clocks

This continues the [all-base digit-power theorem](all_base_digit_powers_modular_mixing_and_basins_20261208.md), the [mod-12 Collatz packets](micro_macro_descent_atlas_20261205/MOD12-PACKETS-48-648-VALUATION-CARRY.md), the [two-layout matrix/Moore atlas](moore_class_paths_and_odd_spectra_20261203/README.md), and the [circular graph encoding](circular_chord_tilings_gauss_metagraph_20261208.md). The basic object is a clock with a state space, named arrows, and a readout. Keep the arrows named until all the registers that need to synchronize have done so.

## 1. Core operations and their exact meaning

Use row-as-source matrices M_d, one for each named move d. For a deterministic move each row has one 1 (or none outside its guard).
* **Then / sew:** M_(uv)=M_u M_v. Ordinary nonnegative product counts routes; Boolean product says whether any route exists. XOR product retains parity, not reachability: two parallel routes cancel.
* **Alternative:** Boolean OR gives the union of allowed arcs, integer sum counts parallel named arcs, and averaging with digit weights gives the Markov clock. These generally differ.
* **Synchronize / CRT:** for the *same* move d use M_d⊗N_d. Then forget the name, with Σ_d(M_d⊗N_d), not (Σ_d M_d)⊗(Σ_d N_d). On common factors of moduli require compatible residues. On coprime ones the synchronized states are exactly CRT. Small hostile: at b=2, one scan move from the all-zero state can independently look like digit 0 mod 2 and digit 1 mod 3, but these require globally digit 4 mod 6. This is not a binary digit. Even prime-by-prime existence of an arrow is not a certificate for one shared word.
* **Forget / quotient:** for a projection P recording membership in fibers, test A P=P B in the semiring you are using. In counting mode this checks that every state in a fiber has the same number of edges into each destination fiber; Boolean mode checks the corresponding supports. Do it for each named letter if later instructions can inspect the names. For deterministic functions this reduces to equal output fibers for any two inputs in the same source fiber. Otherwise the unmarked quotient is a relation, not necessarily a closed deterministic recursion.
* **Compile a scalar affine clock:** the maps x→u x+v form the semidirect product with (u,v) then (a,c) giving (au,av+c). Additive clocks set u=1; multiplicative clocks set v=0, and arbitrary prime strings compile by multiplying their labels. For the power clock x→x^e, consecutive powers compose by multiplying their exponents, and P_e∘M_u=M_(u^e)∘P_e. On a prime power p^k this multiplies v_p(x) by e until the zero state, and acts separately by an exponent map on the unit part. The translation does not in general commute with that move.
* **Encode an arbitrary binary square matrix:** on a common fixed spine 0→1→…→n, use chord (i,j+1) for i<j. One triangular tiling stores A_ij, the other A_ji, and marks on the n spine slots store loops A_ii. Thus n²=2 binom(n,2)+n, transpose swaps the two triangular sheets, and a bit edit knows its port. A single tournament cannot encode unrestricted digons and loops. This is a reversible carrier, not a claim that quotienting by ordinary tournament isomorphism preserves matrix product. Keep the middle port labels when composing matrices.

## 2. The exact digit scanner and its block compiler

Read digits most significant first. For base b and exponent e keep two residues (r,s) mod m. Digit d acts by
   D_d(r,s)=(b r+d, s+d^e).
These are the positional integer and the report so far; starting at (0,0) the result is (n,C_(b,e)(n)) mod m. A whole block has address (t,u,w) meaning (r,s)↦(tr+u,s+w). A followed by B compiles to
   (t_B t_A, t_B u_A+u_B, w_A+w_B).
The empty block is (1,0,0); the digit atoms are (b,d,d^e). The formula is associative and works over the integers or any residue ring. For instance a word and its extension by leading zeroes are distinct port histories, though their zero-start reports agree. A block compilation *retains* t, the otherwise hidden power-of-base clock, in order to compose from an arbitrary starting r.

Locally, at p|b, the incoming positional residue is erased after sufficiently many digits mod p^k, while the additive report keeps accumulating. At p∤b, the incoming positional clock is invertible. A shared difference survives only if b≡1 mod p and d^e≡d for every digit, i.e. p−1|e−1. Under this condition the per-digit differences include p^e−p, which loses p² (for eligible p, digit p really is in the alphabet since p|b−1). So the precise register on modulus m is
   g=gcd(m, G), where G=product of p|b−1 with p−1|e−1.
Hence cubes retain gcd(m,b−1,6), squares and fourth powers can retain only parity, and fifth powers admit 2,3,5, subject to the base gate. This is the new compositional form of the previous theorem, not a claim about multiplicative periods of the cycle lengths.

**Structure of the entire scan graph.** Its components are exactly the g classes of r−s mod g. Within each, enough successive digit moves can go from every state to every other state, because the earlier one-step support theorem gives all compatible block increments for every sufficiently large length, and b^L≡1 mod g. Thus the g blocks are primitive. With uniform digit choices they are doubly stochastic: writing h=gcd(b,m), for every target r' exactly b/h digits satisfy d≡r' mod h, each has h source values of r, and s is then forced by the second coordinate. The incoming named weight is b, just like the outgoing. This proves a unique uniform stationary distribution on each block, not on an arbitrary merger of iteration basins.

**The dual clock is another weighted directed graph.** On the character E_(a,c)(r,s)=exp(2pi i(ar+cs)/m), the average digit operator satisfies
   P E_(a,c) = phi(a,c) E_(ba,c),
   phi(a,c)= (1/b)Σ_{d=0}^{b−1} exp(2pi i(ad+c d^e)/m).
The frequency a moves by multiplication b; c stands still. Along a frequency cycle of length ell, the eigenvalues are the ell-th roots of the product of its successive phi weights. Frequency trees contribute only zero eigenvalues. The only unimodular cycles have all phi=1 because digit 0 forces the common phase to be 1. Digit 1 gives a+c=0, the next position gives (b−1)a=0, and the other digits give c(d^e−d)=0. These are fixed frequencies, precisely the g conserved characters. This is a literal subdivision of the prime-survival theorem into rotating frequencies, collapsed branches, and stationary marks.

## 3. Closing the scanner is not the same as feeding a residue back

Make a graph with vertex n and arrow n→C(n). Its mod-m shadow has edge r→s precisely if r≡s mod g. The Boolean adjacency R of that shadow has R²=R, but it is not in general a deterministic quotient of the integer graph: for decimal cubes, 1 and 28 are equal mod 9, while their reports are 1 and 520, different mod 9. The actual second iteration requires a new scan of *the digits of the integer report*. The scanner has retained enough to compute one projection, not enough to regenerate those digits from their residue.

**Finite path lifting theorem, with a working inverse recipe.** Every prescribed finite residue itinerary r_0,…,r_k lifts to an actual digit-power orbit segment iff all the residues agree mod g. In fact solve backwards. A shortest digit word from (0,0) to (r,s) has at most m²/g−1 edges, so its exact output w is at most (m²/g−1)(b−1)^e. Given any Y above that threshold with residue s, put Y−w high 1s in positions eventually having the same weight mod m. Their count is a multiple of m so they preserve input r; they raise the exact output to Y. Placing one arbitrarily high makes the predecessor arbitrarily large, so each backward step can leave room for the next step. This gives actual integer witnesses, not just a formal Boolean chain. For decimal mod 9, the legal itinerary 1→4→7 is realized by 4447→535→277.

The infinite version is false. At fixed b,e, every integer orbit is eventually periodic because C(n)=O(log n); any non-eventually-periodic compatible infinite residue sequence is therefore not induced by one integer. So finite-window reachability is complete while the possible full histories are not. This is the earlier Vitali-type phenomenon in a very explicit setting. If channels are marked with several moduli, combine their requirements by CRT first and apply the theorem once, not with independent predecessor choices.

## 4. Collatz's interface is a guard, not a report

For signed shortcut T_epsilon use affine numerators (A,B,D) meaning (Ax+B)/D. The even letter is (1,0,2), the odd letter (3,epsilon,2). Composition in word order is
   (A_1,B_1,D_1) then (A_2,B_2,D_2)
     = (A_2 A_1, A_2 B_1+B_2 D_1, D_2 D_1).
For a prescribed word the equality Ax+B≡0 mod D=2^k is its legal starting residue. It is necessary, and sufficient since reducing the final numerator modulo each earlier power of two tests the earlier divisibility (all later multipliers before division are odd). The odd modular tables can evaluate the affine word since D is a unit there, but cannot *choose* it. Thus a compiler can combine the odd clock and dyadic clock only by sending the chosen word to *both*. Three odd plus-steps compile to (27,19,8); x≡7 mod8 is exactly the legal initial class. A Collatz legality certificate and the digit-power report are therefore different kinds of secondary register: the former chooses an affine branch, the latter carries an additive observation. Neither finite quotient claims global Collatz descent.

## Replay: modular compiler, exact inverse, and two-sheet packing
```js
const mod=(x,m)=>(x%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const add=(a,b,m)=>Number(mod(BigInt(a)+BigInt(b),BigInt(m)));
const mul=(a,b,m)=>Number(mod(BigInt(a)*BigInt(b),BigInt(m)));
const dpow=(d,e)=>BigInt(d)**BigInt(e);
function digit(d,b,e,m){return [mod(b,m),mod(d,m),Number(dpow(d,e)%BigInt(m))];}
function thenBlock(A,B,m){ return [mul(A[0],B[0],m),add(mul(B[0],A[1],m),B[1],m),add(A[2],B[2],m)];}
function compile(ds,b,e,m){return ds.reduce((a,d)=>thenBlock(a,digit(d,b,e,m),m),[1%m,0,0]);}
function scan(r,s,d,b,e,m){return [add(mul(b,r,m),d,m),add(s,digit(d,b,e,m)[2],m)];}
function cube(n,b,e=3){let s=0n, B=BigInt(b);for(;n;n/=B)s+=(n%B)**BigInt(e);return s;}
function powerClock(b,m){const seen=new Map();let a=1%m,j=0;while(!seen.has(a)){seen.set(a,j++);a=mul(a,b,m);}return [seen.get(a),j-seen.get(a)];}
function shortestWord(r,s,b,e,m){
 const target=mod(r,m)*m+mod(s,m),seen=new Map([[0,null]]),Q=[0];
 for(const v of Q){if(v===target){let ds=[];for(let cur=v;cur!==0;){let [prev,d]=seen.get(cur);ds.push(d);cur=prev;}return ds.reverse();}
 for(let d=0;d<b;d++){let [x,y]=scan(Math.floor(v/m),v%m,d,b,e,m),w=x*m+y;if(!seen.has(w)){seen.set(w,[v,d]);Q.push(w);}}}
 return null;
}
function inverse(Y,r,b,e,m,minPosition=0){
 const B=BigInt(b),M=BigInt(m),ds=shortestWord(r,Number(Y%M),b,e,m);
 if(ds===null) throw new Error('forbidden residues');
 let n=0n,w=0n;for(let d of ds){n=B*n+BigInt(d);w+=dpow(d,e);}
 if(Y<=w)throw new Error('output too small for this recipe');
 const [J,T]=powerClock(b,m);let j=Math.max(ds.length,J,minPosition);
 for(let k=0n;k<Y-w;k++,j+=T)n+=B**BigInt(j);
 return n;
}
function thenAffine(U,V){return [V[0]*U[0], V[0]*U[1]+V[1]*U[2],V[2]*U[2]];}
function collatzWord(bits,sign=1n){
 return bits.reduce((v,bit)=>thenAffine(v,bit?[3n,sign,2n]:[1n,0n,2n]),[1n,0n,1n]);}
function pack(A){let top=[],bottom=[],spine=[];for(let i=0;i<A.length;i++){spine.push(A[i][i]);for(let j=i+1;j<A.length;j++){top.push(A[i][j]);bottom.push(A[j][i]);}}return {top,bottom,spine};}
function unpack(P){let n=P.spine.length,A=Array.from({length:n},()=>Array(n).fill(0));let k=0;for(let i=0;i<n;i++){A[i][i]=P.spine[i];for(let j=i+1;j<n;j++){A[i][j]=P.top[k];A[j][i]=P.bottom[k++];}}return A;}
function check(x){if(!x)throw Error('clock check failed');}
for(const [b,e,m,g] of [[10,3,9,3],[8,3,3,1],[10,3,12,3],[1105,3,3,3],[3315,3,3,1],[7,3,6,6],[31,5,30,30],[11,4,15,1],[2,3,6,1]]){
 let k=0;for(let r=0;r<m;r++)for(let s=0;s<m;s++){const w=shortestWord(r,s,b,e,m);check((w!==null)===(mod(r-s,g)===0));if(w)k++;}
 check(k===m*m/g);
}
const samples=[[10,3,9,7,1000],[8,3,3,2,37],[31,5,30,1,31],[10,3,12,7,4000]];
for(const [b,e,m,r,Y] of samples){const n=inverse(BigInt(Y),r,b,e,m);check(n%BigInt(m)===BigInt(r));check(cube(n,b,e)===BigInt(Y));}
const A=[[0,1,1],[1,1,0],[0,0,1]];check(JSON.stringify(unpack(pack(A)))===JSON.stringify(A));
check(compile([1,2,8],10,3,9).join()==thenBlock(compile([1],10,3,9),compile([2,8],10,3,9),9).join());
check(collatzWord([1,1,1]).map(String).join()==='27,19,8');
let n=0;while(!(n%9===1&&Number(cube(BigInt(n),10))%9===4&&Number(cube(cube(BigInt(n),10),10))%9===7))n++;
console.log({finiteTrace:[n,Number(cube(BigInt(n),10)),Number(cube(cube(BigInt(n),10),10))],word111:collatzWord([1,1,1]).map(String),pack:pack(A)});
```

Further context: [Allouche–Shallit, linear representations of digit recursions](https://doi.org/10.1016/0304-3975%2892%2990001-v); [Bernstein–Lagarias, the dyadic Collatz parity conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13). The recipes above use elementary finite-state arguments.
