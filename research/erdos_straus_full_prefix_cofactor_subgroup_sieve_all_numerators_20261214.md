# Almost every prime-cofactor candidate opens a fixed +1 Type II row

At fixed numerator \(m\ge4\), the [fixed +1 full-prefix criterion](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md) reduces a terminal \(D=sq=mY-1\), with q>m prime and \(1\le s<m\), to coprime \(a,c>0\) with \(ac\mid Y\) and \(s\mid a+c\). Here \(q\equiv-s^{-1}\pmod m\) and \((s,m)=1\). The [numerator-four count](https://github.com/eliottcassidy2000/math/blob/319d400bf4be8706c3430c9909439661bbc04080/research/erdos_straus_full_prefix_complete_m4_and_density_20261214.md) has a quadratic-character exception of size \(O(X/(\log X)^{3/2})\). The exact obstruction at a general cofactor is a finite subgroup with a bounded number of outside primes; it yields all numerators and sometimes a stronger logarithmic exponent.

Let \(A_m(K)\) be the number of distinct row indices \(Y\le K\) for which the prescribed +1 full-prefix class contains primes p with first Type II row exactly Y. Then
\[
 A_m(K)=\left(\frac{m}{\varphi(m)}
 \sum_{\substack{1\le s<m\\(s,m)=1}}\frac1s+o(1)\right)\frac K{\log K}.
\]
This counts attainable row indices, not the frequency of those rows among p and not an Erdős–Straus conjecture resolution.

## 1. The ratio set and its saturated subgroup

Fix s>2 and put \(G=(\mathbf Z/s\mathbf Z)^\times\); s=1 is automatic and s=2 works with (1,1). For the eligible prime q, \((Y,s)=1\). For each prime power \(\ell^e\Vert Y\), form the subset
\[
 C(\ell,e)=\{1,\ell,\ldots,\ell^e,\ell^{-1},\ldots,\ell^{-e}\}\subseteq G.
\]
The product set \(T=\prod_{\ell^e\Vert Y} C(\ell,e)\) is exactly the residue set of \(a/c\) from coprime pairs with \(ac\mid Y\): for each prime the exponent goes to one side or the other, never both. Thus the row fails exactly when \(-1\notin T\).

If it fails let \(H=\operatorname{Stab}_G(T)\). Then \(-1\notin H\), since \(1\in T\). Pass to \(G/H\), of size j. The final product set misses the coset of −1 and has trivial stabilizer there: \(T\) is a union of H-cosets, so stabilizing its image would also stabilize T. If a prime outside H is about to be processed, its image g cannot stabilize the partial set, or it would stabilize the final one. Moreover that step adds **at least two** elements. Indeed each \(g\)-orbit is a cycle; multiplying the partial set by \(\{1,g,g^{-1}\}\) enlarges it by adding the neighboring sites on each such cycle. If only one element were added, there would be just one partially occupied cycle, its complement a singleton, and the step would fill that cycle. The resulting set would then be g-invariant, and remain so under all later factors (including the rest of this prime's powers), again impossible. Therefore the number of distinct prime divisors of Y in residues outside H is at most
\[
 R_j=\left\lfloor\frac{j-2}{2}\right\rfloor.
\]
This bound has no multiplicity restriction on prime factors within H, and counts each outside prime once regardless of exponent. In particular a subgroup of index two can tolerate no outside prime at all.

## 2. Two simultaneous sieves

Fix a subgroup H excluding −1, and set j and \(R=R_j\) as above. Count eligible q≤X for which Y has at most R outside prime factors. Sieve primes up to \(z=X^{1/(200(R+1))}\), ignoring the fixed primes dividing \(ms\) and 2. Ignore q≤z at a cost O(z). Let d be the squarefree product of the outside primes up to z which divide Y; there are at most R, and \(d\le z^R\). The conditions \(q\equiv-s^{-1}\pmod m\) and \(sq+1\equiv0\bmod d\) impose one progression modulo md. In its integer progression parameter, for each remaining sieve prime \(\ell\nmid md\) exclude the q-divisibility class, and also the distinct \(sq+1\)-divisibility class when \(\ell\bmod s\) lies outside H. They are distinct because \(sq+1\) is 1 at q=0 mod \(\ell\). The progression has length \(O_m(X/d)\) and z is a sufficiently small fixed power of that length.

The [standard upper-bound sieve](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12663) gives the progression length times the product of \(1-\nu(\ell)/\ell\) with \(\nu=1,2\) as above. Before removing the primes of d this product has order \((\log z)^{-(2-1/j)}\) by Mertens in fixed residue classes: a fraction \(1-1/j\) of primes belongs to the outside residues. Removing the at most R primes of d changes it by only a bounded factor, since \(\ell\ge3\). Summing \(1/d\) over all products of at most R primes up to z costs \(O_R((1+\log\log X)^R)\). Thus the number of exceptions of this H-type is
\[
 O_{m,s}\left(\frac{X(1+\log\log X)^{R_j}}{(\log X)^{2-1/j}}\right).
\]
Take the finite union over H. If \(\iota_s=\min_{H\not\ni-1}[G:H]\), the displayed bound for \(j=\iota_s\) absorbs all the higher-index terms by their strictly better log saving. For example \(\iota_3=2\) recovers the \(3/2\) exponent without loglog. For \(s=5\) the units form \(C_4\) and −1 lies in the unique index-two subgroup, so \(\iota_5=4\) and the bound is \(X(1+\log\log X)/(\log X)^{7/4}\). A single helper-progression argument would instead give exponent \(1+1/4\).

## 3. Attainable indices

For each unit cofactor \(1\le s<m\) and q>m in the single reduced progression modulo m, \(D=sq\) is fresh because s is its first eligible multiplier; its full shared overlap is s. These progressions therefore give \((1+o(1))(m/s)\,K/(\varphi(m)\log K)\) successful distinct rows Y through K. Different cofactors cannot give the same row in this range: its prime q>m is the unique prime factor exceeding its bounded cofactor. Higher fresh exponents contribute \(O_m(\sqrt K)\) rows: the first-multiplier argument always bounds \(D/q^e<m\); for each of the bounded cofactors there are \(O(\sqrt K)\) nontrivial powers \(q^e\le mK\) with \(e\ge2\) (sum the trivial \(O(K^{1/e})\) bounds). For large D, a successful row always has a fresh power: if D fully divides the earlier lcm, the necessary overlap divides \(a+c\le Y+1<D\). The remaining small cases do not affect the asymptotic. Sum the cofactor contributions. At m=4 this coefficient is \(8/3\), in agreement with the exact numerator-four work.

## Multiplicity and the prescribed quotient total

The outside budget actually holds **with multiplicity**. Instead of inserting the prime-power set all at once, multiply by \(\{1,g,g^{-1}\}\) exactly e times. Their product is precisely the same set \(C(\ell,e)\). The same stabilization argument forces each occurrence of an outside prime to grow the final-stabilizer quotient by at least two. In addition, the product of these outside residues in \(G/H\) has to equal \(YH=m^{-1}H\), since all inside factors disappear. Thus the power of loglog for each H can be replaced by the largest length of a word of elements of \((G/H)\setminus\{1\}\) whose ordinary product is \(m^{-1}H\) and whose signed subset product misses \(-H\), with length capped at \(R_j\). If the menu is empty, that H contributes no exceptions. This is a finite optimization over a specified group and target, not a claim of an asymptotic for the exceptions.

At s=5 the only H excluding −1 is trivial and the budget is one. The outside menu is empty for \(m^{-1}=4\), contains only the empty word for \(m^{-1}=1\), and contains exactly the respective single nontrivial word for \(m^{-1}=2,3\). Thus for \(m\equiv1\pmod5\) every failed candidate has all prime factors of Y in residue 1 and the loglog factor disappears, agreeing with [Fermat's simultaneous refinement](https://github.com/eliottcassidy2000/math/blob/21d998e004fb30e86bfafb62547b78c4fff729c0/research/erdos_straus_every_numerator_fixed_prefix_attainable_row_density_20261214.md). For the other two nonautomatic classes the unique outside prime, if the row fails, has exponent exactly one. The independent all-row asymptotic and subgroup approach are also in [Erdős's density proof](https://github.com/eliottcassidy2000/math/blob/68ea41a9cd03d0955ad412f4d01ff3c3ae353a7f/research/erdos_straus_all_numerators_fixed_prefix_row_count_prime_tail_erdos_20261214.md) and [Hadamard's simultaneous sieve](https://github.com/eliottcassidy2000/math/blob/6110e9b2489a850b74ca9657ab48874b7ba33554/research/erdos_straus_full_prefix_all_numerators_subgroup_sieve_20261214.md).

## Replay

The following verifies the ratio-set criterion and the outside-prime budget over 13,269 finite (s,Y) combinations (8,063 failed rows). The asymptotic is a proof, not a fit to this replay.

```js
function g(a,b){while(b)[a,b]=[b,a%b];return a;}
let fail=0, checks=0;
for(let s=3;s<=33;s++)for(let y=1;y<=700;y++)if(g(s,y)===1){
  const G=Array.from({length:s},(_,i)=>i).filter(i=>g(i,s)===1), facts=[];
  let n=y;
  for(let p=2;p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++;}facts.push([p,e]);}
  let T=new Set([1]);
  for(const [p,e] of facts){
    const t=p%s, inv=G.find(x=>x*t%s===1), R=new Set(T);
    let a=1,b=1;for(let j=1;j<=e;j++){a=a*t%s;b=b*inv%s;for(const x of T){R.add(x*a%s);R.add(x*b%s);}}
    T=R;
  }
  let direct=false;
  for(let a=1;a<=y&&!direct;a++)if(y%a===0)for(let c=1;c*c<=y/a;c++)if(y%(a*c)===0){
    for(const b of [c,y/a/c])if(g(a,b)===1&&(a+b)%s===0)direct=true;
  }
  if(T.has(s-1)!==direct)throw Error([s,y]);
  if(!direct){
    const H=G.filter(x=>[...T].every(a=>T.has(a*x%s)));
    const r=facts.filter(([p])=>!H.includes(p%s)).length;
    if(2*r>G.length/H.length-2)throw Error([s,y,H,r]);fail++;
  }
  checks++;
}
console.log(checks,fail,"exact ratio-set and obstruction cases");
```
