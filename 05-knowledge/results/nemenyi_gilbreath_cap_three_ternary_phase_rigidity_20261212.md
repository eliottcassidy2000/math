# A sharp three-phase wheel code for cap-three Gilbreath collisions

**Proved.** For an odd-prime or residue-valid half-gap word of cap three, bracketed by half-gap 2 at both ends, its gap-parity layout and its absolute starting residue modulo five determine every interior odd run except for the immediate \(13\leftrightarrow31\) switches. Consequently they determine the entire first difference row. With unknown absolute translation there are at most **three** patterns of non-immediate choices (and at most two in the binary subfamily). Three are attained by a repeated five-gap motif, and the minimum span of a bank of \(k\) such triple-phase motifs is \(\Theta(k(\log(2k))^{10})\). These are residue and automaton statements, not a solution of Gilbreath.

## Decode guarded odd runs using the mod-three and mod-five multiplication tables

Use ordinary gaps \(2g\) with \(g\in\{1,2,3\}\). Every relevant position is odd and avoids zero mod 3 and 5. A half-gap 2 advances the ordinary residue modulo three by 1; thus each such guard starts at residue 1 and ends at residue 2. There cannot be two consecutive guards. Between them a half-gap 3 has no effect modulo three and a half-gap 1 moves by \(-1\). To go from residue 2 immediately after one guard to residue 1 just before the next, while staying nonzero, the odd run has **exactly one** 1. All other entries are 3. In particular its sum is fixed by its length, so the relative placement of all guards is known from the gap parity layout alone.

Four consecutive 3s would cover the mod-five wheel. Hence the length \(\ell\) of an odd run is at most seven. Here is the complete mod-five table for the bracket \(2,3,\ldots,1,\ldots,3,2\). Index the 1 from zero within the odd run. Holes are residues *of ordinary offsets* before translation; for an actual start \(a\) a permissible choice requires \(-a\bmod5\) to belong to its hole set.

| Odd-run length | Legal index : hole set |
|---|---|
| 1 | \(0:\{2,3\}\) |
| 2 | \(0:\{3\},\ 1:\{3\}\) |
| 3 | \(1:\{1\}\) |
| 4 | \(1:\{1\},\ 2:\{2\}\) |
| 5 | \(1:\{1\},\ 2:\{2\},\ 3:\{3\}\) |
| 6 | \(2:\{2\},\ 3:\{3\}\) |
| 7 | \(3:\{3\}\) |

There is no need for mod 7 in this upper bound. With known absolute start the phase is forced except at length two, where the guarded words have the same first difference row, and the surrounding gap comparisons are unchanged. With unknown translation, any one flexible non-immediate run restricts the common initial residue to at most three possibilities. Each choice fixes the rest of the non-immediate pattern; if all runs are rigid or immediate, the pattern is unique. This recovers the binary synchronization of the [earlier single-swap brackets](./gauss_gilbreath_cap_three_erase_times_carry_free_20261212.md) and gives a ternary version for a whole run.

## The ternary motif and its erasure levels

The length-five run gives three guarded words with ordinary site sets
\[
\begin{split}
 A&=\{0,4,10,12,18,24,30,34\},\\
 B&=\{0,4,10,16,18,24,30,34\},\\
 C&=\{0,4,10,16,22,24,30,34\}.
\end{split}
\]
The pairwise first equality rows are 3 for \(A,B\) and \(B,C\), and **2** for \(A,C\). Each first-row high-bit mask within the odd run is a pair of neighboring marks, at internal positions \((0,1),(1,2),(2,3)\), respectively. Adjacent XOR gives masks \(010,101,010\) at the second row and \(11,11,11\) at the third. The guarded interfaces are numeric 1's at row one; comparing a 1 against either 0 or 2 gives 1 again. Thus all neighborhoods meeting the exterior give identical readings at the required two or three steps, even when the exterior gaps themselves are not capped. Disjoint copies can be compared in parallel. The seven-word existence table in the earlier note already supplies actual consecutive-prime examples for each of these three local words, separately translated.

## Packing many motifs, with sharp span exponent ten

Let \(c_1,\ldots,c_k\) be disjoint motif starts, and require each of \(\{c_i\}+A,\{c_i\}+B,\{c_i\}+C\) to be admissible (possibly with a different choice of missing residue for each global phase). These are three alternative site sets on the same relative layout, not a requirement that all phases be prime under a single common translation.

For the upper construction choose candidate centers in one class modulo 70, so the phase-specific hole sets at 2, 5, and 7 survive simultaneously as separate words. At 7 the three hole sets are \(\{1\},\{1,5\},\{5\}\). For other primes \(p\le10k\), independently choose a missing residue and require each center plus \(A\cup B\cup C\) to avoid it. The union has ten sites; it omits a residue modulo 3 and 11, and for all larger primes this follows from cardinality. The average number of retained candidate centers in an interval of length \(X\) is therefore \(\gg X/(\log(2k))^{10}\), by [Mertens' product estimate](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/). With a large constant multiple of \(k(\log(2k))^{10}\) there are \(k\) centers, automatically disjoint because of the congruence modulo 70. Above \(10k\) the cardinality of the entire union is too small to obstruct any residue. Bridges between motifs have no cap restriction.

The same exponent is necessary **even when the missing residues are chosen separately for the three phases at every prime**. For each \(p>68\), let \(r_A,r_C\) be the omitted residues of the two extreme phases. Then centers avoid both \(r_A-A\) and \(r_C-C\). Any translates of \(A,C\) over the integers intersect in at most six sites (the 69 possible ordinary differences are checked in the replay). The same holds modulo \(p>68\), since those differences cannot coalesce modulo \(p\). Thus the centers omit at least ten classes for every such prime.

Apply [Montgomery's arithmetic large sieve](https://doi.org/10.1112/jlms/s1-43.1.93) with \(Q=\lfloor\sqrt X\rfloor\), discarding all but ten of these forbidden classes. Its denominator is bounded below by \(\sum_{q\le Q,\ q\text{ squarefree},\ p\mid q\Rightarrow p>68}\prod_{p\mid q}(10/p)\), which is \(\gg(\log Q)^{10}\). An elementary way to see the truncation is to use the product over \(68<p\le Q^\eta\): its expansion has total mass \(\asymp(\log Q)^{10}\), and after normalization its random squarefree product has expected logarithm at most \(10\sum_{p\le Q^\eta}(\log p)/p=O(\eta\log Q)\). A fixed small \(\eta\) leaves at least half the mass on products \(\le Q\). Thus \(k\ll X/(\log X)^{10}\), giving the lower bound on the required span. This is an admissibility packing theorem, not a statistical claim about the actual distribution of prime blocks.

## Finite replay


```js
function bracket(l,i){return [2,...Array.from({length:l},(_,j)=>j===i?1:3),2]}
function sites(w){return w.reduce((s,g)=>(s.push(s.at(-1)+2*g),s),[0])}
function holes(s,p){return Array.from({length:p},(_,i)=>i).filter(i=>!s.some(x=>x%p===i))}
const D=w=>w.slice(1).map((x,i)=>Math.abs(x-w[i]));
let cases=0,pairs=0,exteriors=0;
const expected=[[[0,"23"]],[[0,"3"],[1,"3"]],[[1,"1"]],[[1,"1"],[2,"2"]],[[1,"1"],[2,"2"],[3,"3"]],[[2,"2"],[3,"3"]],[[3,"3"]]];
for(let l=1;l<=7;l++){
 let out=[];
 for(let i=0;i<l;i++){
  const s=sites(bracket(l,i)),h=holes(s,5).join("");
  if(h)out.push([i,h]);cases++;
 }
 if(JSON.stringify(out)!==JSON.stringify(expected[l-1]))throw Error('wheel');
 for(let k=0;k<out.length;k++)for(let j=k+1;j<out.length;j++){
  const [i,h]=out[k],[m,g]=out[j];pairs++;
  if(l!==2&&h===g)throw Error('phase injectivity');
  if(l===2&&String(D(bracket(l,i)))!==String(D(bracket(l,m))))throw Error('early equality');
 }
}
let B=[1,2,3].map(i=>bracket(5,i));
for(let l=1;l<=12;l++)for(let r=1;r<=12;r++){
 const v=B.map(w=>[l,l+2,...w,r+1,r]);let ages=[];
 for(let a=0;a<3;a++)for(let b=a+1;b<3;b++){
  let x=v[a],y=v[b],t=0;
  while(String(x)!==String(y)){x=D(x);y=D(y);t++;}
  ages.push(t);exteriors++;
 }
 if(String(ages)!=="3,2,3")throw Error('age spectrum');
}
const unions=[...new Set(B.flatMap(sites))];
if(unions.length!==10||[2,3,11,13].some(p=>!holes(unions,p).length)
 ||String(B.map(w=>holes(sites(w),7).join("")))!=="1,15,5")throw Error('CRT');
const [A,,C]=B.map(sites);
const overlap=Math.max(...Array.from({length:69},(_,j)=>A.filter(x=>C.includes(x-(j-34))).length));
if(overlap!==6)throw Error('shift overlap');
console.log({cases,pairs,exteriors,unionSites:unions.length,overlap});
```
