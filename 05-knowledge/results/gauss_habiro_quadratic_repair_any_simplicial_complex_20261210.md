# Any finite simplicial complex occurs as the quadratic Habiro exponent-3 pattern (2026-12-10)

**Proved in the ordinary arithmetic restriction model.** Fix a number field \(K\) with a real place, and prescribe any downward-closed family of nonempty subsets of \(\{1,\ldots,n\}\). There are positive rational quadratic labels \(a_1,\ldots,a_n\), independent over \(K\), such that adding exactly the quadratic comparisons in a nonempty subset \(S\) gives Habiro unit-fiber exponent three precisely for the prescribed subsets. All other nonempty subsets have exponent two. Thus even every pair can have exponent three while the full triple has exponent two. No absolute-shtuka construction is implied.

## One place per maximal face

The input from [one comparison](https://github.com/eliottcassidy2000/math/commit/8ca711cd4c8798d56b92fa5382e56bff9344cb4d), [two comparisons](https://github.com/eliottcassidy2000/math/commit/0ed8f6448c6db97587996918b8e332f2d2c79d74), and [independent higher families](https://github.com/eliottcassidy2000/math/commit/9232a8fc13f889884cbb7cca0f375a806b1a7cc5) is one uniform test: exponent three occurs exactly when some finite place has every selected character identical, nonzero, and of nonzero square.

For each maximal face \(T\), choose its own positive rational prime \(\ell_T\equiv3\bmod4\) with a degree-one completion in \(K\). Infinitely many such primes exist: in a normal closure of \(K(i)\) formed using a real embedding of \(K\), the conjugacy class of complex conjugation switches \(i\) but fixes a coset for \(K\). Apply Chebotarev to that class, avoiding the finitely many ramified primes. At the resulting degree-one place the completion is \(\mathbb Q_{\ell_T}\). This is the same selection used in the single-factor theorem; the new step is to prescribe several labelled overlaps simultaneously.

Let \(P_i=\prod_{T\ni i}\ell_T\). Choose distinct private rational primes \(q_i\), away from all the designated primes and unramified in \(K\), by Dirichlet and CRT. Require
\[
 q_iP_i\equiv1\pmod8,\qquad q_i(P_i/\ell_T)\equiv1\pmod{\ell_T}\quad(T\ni i).
\]
All prescribed residues for \(q_i\) are units in their respective coprime moduli, so the resulting progression is admissible. Put \(a_i=P_i q_i\). Independence follows by taking the valuation at any place above the private prime \(q_i\): unramifiedness gives valuation one for \(a_i\), and zero for every other label.

At the chosen degree-one place above \(\ell_T\), each \(i\in T\) has local squareclass exactly the uniformizer \(\ell_T\), and its square is nonzero because \(-1\) is a nonsquare unit. Every other class at that place is unramified or split. Over any other completion above \(\ell_T\), these outside classes are still unramified or split: they come from rational units at an odd place. A common nonzero character including one of them can therefore have only zero square. The obstruction at this rational prime occurs for exactly the subsets of \(T\).

There are no accidental extra faces. All labels are square at dyadic places by the mod-8 condition and split at real places by positivity. Away from designated or private primes all labels are unramified at odd places and their self-cups vanish. At each private prime only its own label can be ramified, so no extra face of size at least two occurs. An isolated vertex not belonging to a prescribed face has \(P_i=1\), so \(q_i\equiv1\bmod8\) and \(-1\) is already square at its private prime; it cannot acquire an extra singleton face. All other singleton faces are already prescribed. This proves the realization.

## A literal three-cycle of pair obstructions over \(\mathbb Q\)

Use designated primes 3, 7, 11 for the three edges and labels
\[
 a_1=3\cdot7\cdot13=273,\quad
 a_2=3\cdot11\cdot89=2937,\quad
 a_3=7\cdot11\cdot29=2233.
\]
The private factors are distinct and all labels are \(1\bmod8\). At each designated prime the two corresponding labels have square unit part; the third is unramified. Therefore all three individual and all three pair comparisons have exponent three, but the triple has exponent two. The code checks all nonempty selections at every possibly obstructing rational prime, using the odd-prime local squareclass and Hilbert self-symbol rule.

```js
const a=[273,2937,2233], primes=[2,3,7,11,13,29,89];
function local(a,p){
 if(p===2) return [0,a%8,0]; // all three examples are 1 mod 8
 let v=0;while(a%p===0){v++;a/=p}
 const nonsq=Number(!Array.from({length:p-1},(_,i)=>i+1).some(i=>i*i%p===a%p));
 return [v%2,nonsq,(v%2)*Number(p%4===3)];
}
const obs=new Set();
for(const p of primes){
 const x=a.map(a=>local(a,p));
 for(let mask=1;mask<8;mask++){
  const s=x.filter((_,i)=>mask>>i&1);
  if(s[0][2]&&s.every(t=>t.join()===s[0].join()))obs.add(mask);
 }
}
if(a.some(x=>x%8!==1)||[...obs].sort().join()!=="1,2,3,4,5,6")throw Error("triangle");
console.log({labels:a,exponent3_masks:[...obs].sort(),exponent2_masks:[7]});
```
