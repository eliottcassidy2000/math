# The hidden ternary row on a cyclic two-shore carrier

[Shannon's finite language](https://github.com/eliottcassidy2000/math/blob/771f1b630a9e30f100b9d0b35d548177e82f97e0/research/shannon-gilbreath-two-shore-exact-binary-depth-three-language.md) counts the literal ternary row two on an interval. On a cycle the allowed transition tape must have even parity. This single global constraint changes both the count and the actual period of a lift.

Let b be the binary raw shore tape and s_i=b_i XOR b_(i+1). Write y_i=s_i+s_(i+1) for the normalized row-two height, and E for cyclic shift. For any displayed period P the cyclic transition map has kernel the two constant tapes and image the even-weight tapes. For fixed y one non-1 symbol forces its incident s bits, after which all bits are forced; only y identically 1 can join two different transition tapes, the two alternating ones. These alternating tapes are both even exactly when 4 divides P, since they have weight P/2. Thus there are **2^(P−1) minus 1[4 divides P]** distinct marked ternary rows. Each has exactly two raw lifts except constant 1, which occurs only when 4 divides P and then has four.

### A minimal period can double, with an exact sign

For a nonconstant ternary row of least period d, the uniquely determined transition tape also has least period d. If the d-block has even parity, the raw lifts have least period d. If it has odd parity, each raw lift changes shore at d and has least period 2d. Indeed b_(i+d) XOR b_i is exactly the sum mod 2 of a period of s, and any putative raw period is also a period of s. For the constants, the minimum raw periods for heights 0, 1, 2 are respectively 1, 4, 2 whenever those heights occur. This distinguishes cyclic closure from merely recovering an interval. It is the [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel) distinction on a single binary shore register.

For d>=3 the number of rotation classes of primitive ternary d-blocks whose raw period doubles is (1/d) times the sum of mu(k) 2^(d/k−1) over the odd divisors k of d. The reason is that rotation preserves the odd-weight primitive transition words, their orbit size is d, and an odd-weight word cannot be an even repetition. Ordinary inversion over odd divisors gives the formula. The alternating exception is a constant ternary row and is absent here.

### How much row two is hidden after a later row?

[Shannon's parallel repair result](https://github.com/eliottcassidy2000/math/blob/37682b096984cb5ac2fac26e4879e779abeb007f/research/shannon-gilbreath-cyclic-ternary-row-two-parent-repair.md) gives the shared cyclic row-two count and an interval decoder. Here we retain both the least-period sign and the exact cyclic cap in the later-row fibres.

For any attainable literal row x at depth D>=3 put m=min(D,2^v2(P)). Then x is compatible with exactly **2^(m−1)** distinct literal row-two patterns, except that the all-zero x has **one fewer** if 4 divides P. In fact x=(1+E)^D b. Multiplication by (1+E)^D in the binary cyclic polynomial ring has kernel dimension m by the multiplicity of E+1 in E^P−1, hence each attainable x has 2^m raw lifts. Pairing complements gives 2^(m−1) distinct transition tapes. The only collision on passing to y is the alternating pair of tapes. When it is legal its literal depth-three row is zero because s_i=s_(i+2), so its collision affects exactly the zero target at every D>=3. This is a real loss of magnitude information about row two, even though the entire later array is literal binary.

The result concerns periodic shore tapes superimposed on an affine background, not periodic consecutive primes. General consecutive-prime realization of the finite stencils remains conditional, and this does not settle the leading wall.

```js
const parity=x=>x.toString(2).replace(/0/g,"").length%2;
const rot=(x,P)=>((x>>1)|((x&1)<<(P-1)));
function period(x,P){let z=rot(x,P),d=1;while(z!==x){z=rot(z,P);d++}return d}
function v(P){return P&-P}
for(let P=1;P<=15;P++){
 const row2=new Map(), mux=Array.from({length:P+1},()=>new Map());
 for(let b=0;b<1<<P;b++){
  const s=b^rot(b,P), k=Array.from({length:P},(_,i)=>(s>>i&1)+(s>>((i+1)%P)&1)).join("");
  if(parity(s))throw Error("odd transition cycle");
  const d=period(s,P), p=period(b,P), sign=parity(s&((1<<d)-1));
  if(p!==d*(1+sign))throw Error("period monodromy");
  row2.set(k,(row2.get(k)||0)+1);
  let out=s;
  for(let depth=2;depth<=P;depth++){
   out^=rot(out,P);
   if(depth<3)continue;
   if(!mux[depth].has(out))mux[depth].set(out,new Set());
   mux[depth].get(out).add(k);
  }
 }
 const extra=Number(P%4===0);
 if(row2.size!==(1<<(P-1))-extra)throw Error("row-two count");
 for(const [k,n] of row2)if(n!==2+2*Number(extra&&k==="1".repeat(P)))throw Error("raw fibre");
 for(let d=3;d<=P;d++){
  const m=Math.min(d,v(P));
  if(mux[d].size!==1<<(P-m))throw Error("image");
  for(const [x,S] of mux[d])if(S.size!==(1<<(m-1))-Number(x===0&&extra))throw Error("conditional row-two fibre");
 }
}
console.log("verified all periods 1 through 15");

```
