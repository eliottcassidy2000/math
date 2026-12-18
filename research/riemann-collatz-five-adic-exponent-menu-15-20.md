# The incoming Collatz square-mark test needs 15 or 20 exponents, not deeper decimals

[Euler's 5-adic shell law](https://github.com/eliottcassidy2000/math/blob/36e85fccfaf016bbac4d36a96d978c9b8a29b739/research/collatz-144-decimal-lifts-five-adic-shell.md) gives \(5/12\) of the parameters for a **fixed** even halving exponent \(a\). For an unspecified exponent in a progression \(a=a_0+s k\), where \(a_0>0\) is even, \(4\mid s\), and \(5\nmid s\), the union of square-admissible parameters over *all* exponents has measure **\(3/5\)**. Every parameter in that union already passes one member of a finite bank. The sharp consecutive bank length is **15** or **20**, depending on the ordering of the mod-5 phases. Allowing a nonconsecutive bank always makes the sharp minimum **15**.

Let \(y=25339+24576t\) and \(L_a(y)=((2^a+3)y-1)/3\) over \(\mathbb Z_5\). The same proof applies to any affine \(y\) of unit slope. Write \(A=2^{a_0}\bmod5\). The three candidate residues are the two where \(L_a\equiv1,4\) and the one where \(L_a\equiv0\bmod5\). The first two pass for every exponent in the progression and the two nonsquare residues never pass. In the root residue \(y\equiv1/(A+3)\), a square must be 0 mod 25. The exponent index splits the root residue into five bins:
\[
 L_{a_0+sk}(y)\equiv0\bmod25\quad\Longleftrightarrow\quad k\equiv k_y\bmod5 .
\]
Indeed \(2^s-1\) has 5-adic valuation 1 and each of the five values of \(k\bmod5\) yields a different root mod25. This equivalence is independent of all higher digits.

Within any one bin, put \(k=k_y+5j\). The expression \(L_a(y)/25\bmod5\) is affine in \(j\) with step
\[
 D=(s/4)\,A/(A+3)\pmod5 .
\]
To see the coefficient, \(16=1+15\), so \((2^{5s}-1)/25\equiv3(s/4)\bmod5\); the factor \(1/3\) cancels, leaving the displayed coefficient. One may choose the first nonnegative representative of the bin after any prescribed starting index. A remaining choice is certain to pass all deeper 5-adic lifts as soon as it places the quotient in \(\{1,4\}\). These are unit squares, with unique lifting once the sign is fixed. (The original \(L_a\) then has valuation exactly 2.)

### Exact cover size

On one bin, the useful quotient residues for successive candidates form translates of \(\{1,4\}\). With step \(D=\pm1\), three consecutive translates cover all five residues. With step \(D=\pm2\), three consecutive translates leave one residue and four cover all five. This proves the \(15\) or \(20\) consecutive upper bound, since every bin receives three or four indices respectively. For a nonconsecutive bank choose three phases in each bin with translates stepping by 1, regardless of \(D\).

For the lower bound, two translates never suffice on any bin; on the \(\pm2\) rail even three consecutive translates do not suffice. It is important to rule out a possible use of quotient residue zero: in a missing residue for the unit-square translates, either no candidate quotient is zero, or at most one is zero when the indices have distinct phases. For that one candidate choose the next digit so that the quotient has valuation exactly 1. If phases repeat, two distinct translates omit at least one phase not equal to either zero location, except possibly a residue that is zero for exactly one phase; in the only lower-bound situation with repeats (two candidates in one bin), identical translates omit at least two residues where neither quotient is zero. Thus the missing phase always contains a subcylinder failing the entire bank. A consecutive interval shorter than the threshold gives some bin with fewer candidate indices than its required three or four. Every bound holds starting anywhere on the exponent progression.

| Progression step s | Exponents 0 mod 4 | Exponents 2 mod 4 |
|---:|---:|---:|
|4|15|20|
|8|20|15|
|12|20|15|

The union over *both* even-exponent types is all \(y\not\equiv0\bmod5\), hence exactly \(4/5\). In particular deeper 5-adic digits cannot refine that existential sieve; they matter only while the actual exponent or a restrictive menu is **kept**. This does not certify a square over the integers or feasibility under a specified dyadic, mod-3, height, or adjacency test. The exact 21/23-step seams in [Hadamard's two-halving Pell calculation](https://github.com/eliottcassidy2000/math/blob/ceea8cb51071c801c848da62153343cd4f29e65a/research/collatz-144-1440-sharp-two-halving-square-mark-pell-seams.md) illustrate the opposite situation: the word constrains the middle phase and its exponent is not free.

This takes the [1440 extra-register distinction](https://github.com/eliottcassidy2000/math/blob/1cd10e1aa496a9b4f8d20d9c804c2226163467fe/research/riemann-collatz-144-1440-terminal-mixing.md) one step further, now for an active square check. The five bins are also an exact instance of the [CRT-column atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/repunit-crt-columns/archive-notes.md): first identify which exponent phase can reach the column, then cover the remaining digits inside it. Unlike the depth-118 [Gilbreath fixed-step query](https://github.com/eliottcassidy2000/math/blob/fde00d101423b16c19c333eb0499af53e6533824/research/hardy-gilbreath-depth118-progression-append-144-1440.md), the covering objects here are exponents, not new prime positions.

### Replay

Check every residue modulo \(5^5\) for all six combinations in the table, with four choices of initial index. Unit-square covering proves the positive cases for every precision; the replay illustrates the necessary obstructions at shorter lengths.

```js
const mod=(x,q)=>(x%q+q)%q;
function pm(a,n,q){let x=1n;for(;n;n>>=1n,a=a*a%q)if(n&1n)x=x*a%q;return x;}
const q=5n**5n, inv3=pm(3n,4n*(q/5n)-1n,q);
const squares=new Set(Array.from({length:Number(q)},(_,i)=>Number(BigInt(i)**2n%q)));
for(const [a,s,w] of [[4,4,15],[2,4,20],[4,12,20],[2,12,15],[4,8,20],[2,8,15]]){
 for(const off of [0,1,2,17]){
 let wanted=0,pass=0,prev=0;
 const coeff=Array.from({length:w},(_,i)=>mod((pm(2n,BigInt(a+s*(i+off)),q)+3n)*inv3,q));
 for(let y=0n;y<q;y++){
  const digit=mod((pm(2n,BigInt(a),5n)+3n)*2n*y-2n,5n);
  const need= digit===0n||digit===1n||digit===4n;
  wanted+=+need;
  const flags=coeff.map(c=>squares.has(Number(mod(c*y-inv3,q))));
  if(flags.some(Boolean))pass++; if(flags.slice(0,-1).some(Boolean))prev++;
 }
 if(wanted!==1875||pass!==wanted||prev>=wanted)throw Error([a,s,off,wanted,pass,prev]);
 console.log([a,s,off,w,wanted,pass,prev]);
 }
}

```
