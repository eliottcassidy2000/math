# Exact pooled audit for a cross-sheet transposition

Fix either perfect unordered period-37 calibration, masks 70844 or 105457. Assume either no change or one exchange of two vertex names in the *calibration registry*; exchanging equal entries does nothing. The [raw transposition audit](https://github.com/eliottcassidy2000/math/blob/c1ab7ea5f4d2622b94680b8334fbd625a84ca5d3/research/gauss-period37-calibration-transposition-audits.md) showed that **all** cross-sheet swaps spoil location in that frame. This audit uses trusted linear XORs of the registry, not quadrilateral sign measurements. Common sheet reversal is not observable: every approved row has even weight. Subtract the known nominal syndrome before decoding.

| Task | Free linear bits | Commutes with Frobenius² | Commutes with Frobenius | Frobenius² permutes wires | Frobenius permutes wires |
|---|---:|---:|---:|---:|---:|
| Detect a changed calibration (8+10 gauge) | 1 | 6 | 10 | 9 | 15 |
| Detect a changed calibration (11+7 gauge) | 2 | 6 | 10 | 9 | 15 |
| Identify which swap, or no change (either gauge) | 7 | 8 | 12 | 9 | 18 |

**Unconstrained constructions.** A syndrome assigns a vector to each vertex; their total XOR must be zero. A cross swap reports the XOR of its two vertex vectors. Detection by a single bit forces the row to be one sheet class or its complement. This is even in the 8+10 case and odd on both sides in the 11+7 case. In the latter case use two bits: put 00 on one side and give each of 01,10,11 odd multiplicity on the other. For identification the 81 or 78 states require seven bits. Use independent three- and four-dimensional address coordinates. For 8+10 take all eight vectors in the small space and take ten nonzero vectors in the large space, omitting {1,2,4,8,15} from its nonzero vectors. For 7+11 take the seven nonzero vectors in the small space and take the complement of the same five vectors in the entire large space. Each side has total XOR zero, and at least one side excludes zero, so all swap signals are distinct and nonzero.

**Equivariant reductions.** Frobenius on drift differences is the 18-cycle of multiplication by two on the antipodal vertex names. For full Frobenius its module is F₂[x]/(x¹⁸+1), so every invariant kernel gives a remainder modulo a divisor D. Put f₁=x+1, f₂=x²+x+1, f₆=x⁶+x³+1. Each occurs squared in x¹⁸+1; reversals are killed iff the exponent on f₁ is at most one. The replay checks all 18 permitted divisors. Detection requires either f₆² or f₂²f₆, and identification requires f₆². These minima are attained by those exact divisors. For example, even the largest allowed divisor with f₆ exponent ≤1 confuses swaps {8,14} and {10,11} in mask 70844, and {2,12} and {15,16} in mask 105457.

For Frobenius², split the cycle into its even and odd addresses. Each gives F₂[x]/(x⁹+1). The three factors f₁,f₂,f₆ are distinct and simple, and over the field of each factor the input has dimension two. Every kernel is the whole space, the zero space, or a line; a line quotient is b or a+kb, with k ranging over that field. In the f₁ factor only the zero quotient and a+b kill the common reversal (all ones on both cycles). Exhaustion of these independent component choices gives the table, allowing arbitrary linear output action. For detection one may take the degree-six component a+3b; for identification take the degree-two component b and the degree-six component a+7b. Here 3 and 7 are binary polynomials.

**Permuted wires.** Decompose the coordinate permutation into cycles. Because the input action has order 18 (respectively 9), all output wire forms on any such cycle have actual period dividing 18 (respectively 9). A repeated f₆ requires a period-18 orbit, while repeated f₂ alone needs period 6 and simple f₆ needs period 9. Thus full-Frobenius detection costs at least min(18,6+9), and identification costs at least 18. To attain the bounds, put each desired factor component into a permutation cycle of that indicated length, using the corresponding primary submodule of its cyclic permutation module. For Frobenius², both constructions embed into a single nine-wire cycle by using its simple f₂ and f₆ factors. These are budgets for the restricted transposition family, distinct from unrestricted one- or two-vertex sheet slips.

## Reproducible finite searches

```js
const gs=[70844,105457];
const cyc=[1];while(cyc.length<18){let i=2*cyc.at(-1)%37;cyc.push(Math.min(i,37-i));}
function deg(x){return 31-Math.clz32(x)}
function mod(x,p){for(let k=deg(x)-deg(p);k>=0;k=deg(x)-deg(p))x^=p<<k;return x}
function mul(x,y){let z=0;for(;y;y>>=1,x<<=1)if(y&1)z^=x;return z}
const fact=[3,7,73];
function swaps(g){let out=[0];for(let i=0;i<18;i++)for(let j=i+1;j<18;j++)if(((g>>(cyc[i]-1)^g>>(cyc[j]-1))&1)===1)out.push((1<<i)^(1<<j));return out;}
function full(g,det=false){
 const E=swaps(g),answers=[];
 for(let a=0;a<=1;a++)for(let b=0;b<=2;b++)for(let c=0;c<=2;c++){
 let D=1;for(const [j,k] of [[0,a],[1,b],[2,c]])for(let i=0;i<k;i++)D=mul(D,fact[j]);
 let V=E.map(x=>mod(x,D)),d=deg(D);
 if((det?V.slice(1).every(y=>y!==0):new Set(V).size===E.length))answers.push([d,a,b,c,D]);
 }
 return answers.sort((a,b)=>a[0]-b[0])
}
function sq(g,det=false){
 const E=swaps(g);
 const E2=E.map(x=>{let a=0,b=0;for(let i=0;i<9;i++){a|=(x>>(2*i)&1)<<i;b|=(x>>(2*i+1)&1)<<i;}return [a,b]});
 const arr=fact.map((f,j)=>{
 let d=deg(f), options=[["none",0,0],["all",0,2*d],["b",0,d],...Array.from({length:1<<d},(_,k)=>["line",k,d])];
 options=options.filter(([t,k])=>j!==0||t==="none"||(t==="line"&&k===1));
 const cols=E2.map(([a,b])=>[mod(a,f),mod(b,f)]);
 return options.map(([t,k,h])=>[t,k,h,cols.map(([a,b])=> t==="none"?0:t==="all"? a^(b<<d):t==="b"?b:a^mod(mul(k,b),f))]);
 });
 const answers=[];
 for(const a of arr[0])for(const b of arr[1])for(const c of arr[2]){
 const h=a[2]+b[2]+c[2], V=E.map((x,i)=>a[3][i]^(b[3][i]<<a[2])^(c[3][i]<<(a[2]+b[2])));
 if((det?V.slice(1).every(y=>y!==0):new Set(V).size===E.length))answers.push([h,a.slice(0,3),b.slice(0,3),c.slice(0,3)]);
 }
 return answers.sort((a,b)=>a[0]-b[0]);
}
const assert=require('node:assert/strict');
for(const g of gs){
 assert.equal(full(g,true)[0][0],10); assert.equal(full(g)[0][0],12);
 assert.equal(sq(g,true)[0][0],6); assert.equal(sq(g)[0][0],8);
 assert(full(g).every(([d,a,b,c])=>c===2));
 assert(full(g,true).every(([d,a,b,c])=>c===2||(c===1&&b===2)));
}
```

These finite diagnoses assume the audit bits themselves are clean. Frobenius covariance of the linear syndrome does not require that the set of cross-sheet swaps be closed under Frobenius for a fixed nominal calibration. It does not prove anything about the heights of actual prime gaps or about a corresponding global shtuka.
