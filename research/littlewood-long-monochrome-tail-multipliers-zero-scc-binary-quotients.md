# Unbounded monochromatic decimal runs: a finite quotient criterion, not just Benford sparsity

2026-12-22. Strengthens the tape-uniform necessary mantissa quotient condition in the prime-half-gap/6–7 discussion by giving an exact decision test for every fixed positive integer multiplier. This is existence of a compatible tape, not existence for pi; actual prime half-gap parity has arbitrarily long zeros and infinitely many ones but its selection is not arbitrary.

Normalize M by removing factors of 10. A binary integer below means a nonnegative ordinary integer whose *decimal* digits are in {0,1}; this is not its base-two representation.

## Exact long-zero criterion

There exists an irrational x, with eventually only digits 6,7, arbitrarily long 6-runs and infinitely many 7s, such that Mx eventually also uses 6,7, **iff** both:
1. M=1 mod3;
2. some positive binary integer A has MA also a binary integer.

Moreover the language of all such tapes has a finite-state exact Hausdorff dimension given below.

Necessity of the baseline: along longer and longer 6-runs the decimal tail approaches 2/3 from above, so the transformed fractional tail must approach a point in [2/3,7/9]. Among the values of (2M/3) mod1 only 2/3 qualifies. Thus M=1 mod3.

Write the late tape as x=2/3+U with U=.u_1u_2... binary decimal. Then MU modulo1 is a binary decimal V. At any shifted late cutoff this statement persists. Pick an arbitrarily long zero block before a nonzero bit and another arbitrarily long zero block after it, both lengths >= ceil(log10 M)+2, as is possible by the hypotheses. Start the shifted cutoff in the first block (with that many zeros ahead). End the finite binary prefix A just before the second zero block begins. The leading zero buffer ensures MU<1, and the trailing buffer makes the discarded tail contribution to 10^n MU strictly less than 1 where n is the prefix length. Therefore the first n digits of MU, as an integer, are exactly MA, no carry from the discarded infinite tail. The prefix contains a 1, so A>0; these n output digits are binary. This is stronger than a limiting mantissa quotient, because A and MA are *finite integers*.

Sufficiency: choose such a witness A and place its binary decimal digit word at increasingly separated positions, with zero padding large enough that the translated copies of MA are disjoint. The resulting decimal addition involves no carry, and multiplication distributes across the convergent sum. Both tapes are binary; the baseline puts them at 6 or7. Choose unbounded gaps and infinitely many copies (non-eventually periodic), so the tape is irrational. For any finite collection of multipliers satisfying the baseline, the same proof gives a simultaneous criterion with a *single* A for which every M_j A is binary.

## Correct finite carry graph and exact entropy

The finite graph has states c=0,...,floor(M/9). Read multiplying digits from least-significant toward most-significant (i.e. backwards relative to an infinite decimal tape). For each bit b=0,1 put an edge
```
c -> floor((c+M b)/10)   iff   (c+M b) mod10 in {0,1}.
```
This graph is deterministic in b and its transitions encode exactly the ordinary multiplication carries. The existence condition for A is equivalent to there being a nonzero-bit closed walk based at state 0. Leading zero bits can flush the carry; the zero self-loop is always allowed. Hence it is enough to take the SCC containing 0, rather than all admissible mantissa intervals or all recurrent components.

For an actual eventual tape, c_i=floor(M U_i), with U_i the suffix at i, gives c_(i+1)->c_i along the above edges when reading backward. Arbitrarily long zero runs give arbitrarily late visits to c=0; infinite ones give infinitely many nonzero labels. Thus beyond its first such visit the path is entirely inside the zero SCC (with orientation reversed). Conversely any infinite backward-oriented graph path gives a compatible tape, since bounded carry equations telescope and produce the digits V. Reversing orientation does not change spectral radius. A length-n word has at most the number of states possible paths, because from its last carry and its bits each preceding state is determined. Therefore the digit language has entropy log lambda_0, where lambda_0 is the largest eigenvalue of the adjacency matrix on the zero SCC.

When the SCC is nontrivial, the long-run/infinitely-many-ones requirement does not decrease Hausdorff dimension: take the positive recurrent finite-state Perron measure on the reversed SCC. It has full support on admissible edges, and visits the all-zero self-loop in arbitrarily long strings and a nonzero-bit edge infinitely often almost surely (ergodicity of an irreducible finite chain, including the loop). The measure's digit entropy is log lambda_0, since at most a fixed number of state paths project to any fixed digit word, and usual separated decimal cylinders give dimension log(lambda_0)/log(10). Alternatively insert designated increasingly long zero loops at a vanishing fraction of positions in a large path code. Thus exact dimension of the requested tape class is log(lambda_0)/log(10) whenever nonempty; the trivial SCC has no requested tapes.

A second variant: require arbitrarily long runs of BOTH 6 and 7. Then in addition M=1 mod9 is necessary: along long 7-runs the limit 7/9 must map to 6/9 or7/9; combined with M=1 mod3, only 7/9 is possible. The all-one loop is at c*=(M-1)/9. Long runs of ones give arbitrarily late visits to this carry, and the necessary and sufficient graph test is precisely that 0 and c* lie in the same SCC. The same entropy formula applies, by the Perron measure, which almost surely realizes both loops for unbounded times. This cleanly separates the monochromatic alternatives from the simultaneous condition.

## Exact examples and finite census

The least normalized nontrivial M is 91, with A=11 and MA=1001. Its zero SCC is
```
0->0, 0->9, 9->10, 10->10, 10->1, 1->0
```
with loop labels 0 and 1 and the connecting paths labeling 11 or 00. Equivalently the input has every run of each bit of length at least two, up to a head. Its entropy is the golden-ratio log phi (compress the two loops and two length-2 connectors: (1-z)^2=z^4), so exact Hausdorff dimension is log(phi)/log(10). It automatically has tapes with arbitrarily long runs of both colors. In contrast M²=8281 has no such witness, consistent with the signed three-tap square rigidity.

All normalized M>1 up to 100000 passing the long-zero criterion:
```
91 901 991 1111 9001 9091 9901 9991
10111 11011 11101 90001 90091 90901 90991
98911 99001 99091 99901 99991
```
Twenty in total. The non-binary M require cancellation via actual carries. Four (1111, 10111, 11011, 11101) fail the both-colors baseline mod9. All the other sixteen pass the both-color SCC test. The largest shortest nontrivial returning word length in this range is 11, at M=98911, with A=101101 and MA=10000001011; word length counts output positions including carry flush, not input's significant digits.

Exact replay; any normalized M must end 1, since the least nonzero digit of a binary A is 1 and no factors 10 remain in M. With baseline M mod3=1 this gives M=1 mod30. Search only those M; the given bound is exact.
```js
function reach(M,start){
 let n=Math.floor(M/9)+1,S=new Uint8Array(n),Q=new Int32Array(n);
 S[start]=1;Q[0]=start;let z=1;
 for(let i=0;i<z;i++)for(let b=0;b<2;b++){
  let x=Q[i]+M*b,d=x%10;if(d>1)continue;let c=Math.floor(x/10);
  if(!S[c]){S[c]=1;Q[z++]=c}
 }return S;
}
function witness(M){
 let n=Math.floor(M/9)+1,P=new Int32Array(n).fill(-1),bit=new Uint8Array(n),Q=new Int32Array(n);
 let c=Math.floor(M/10),z=1;P[c]=-2;Q[0]=c;bit[c]=1;
 for(let i=0;i<z;i++){
  c=Q[i];if(c===0){let s="";while(c>=0){s+=bit[c];c=P[c]}return s}
  for(let b=0;b<2;b++){let x=c+M*b;if(x%10>1)continue;let k=Math.floor(x/10);
   if(P[k]===-1){P[k]=c;bit[k]=b;Q[z++]=k}
  }
 }return null;
}
let M0=[],both=[],longest=0;
for(let m=31;m<=100000;m+=30){
 let a=witness(m);if(a===null)continue;
 if(!/^[01]+$/.test((BigInt(a)*BigInt(m)).toString()))throw Error("witness");
 M0.push(m);longest=Math.max(longest,a.length);
 if(m%9===1){let c=(m-1)/9;if(reach(m,0)[c]&&reach(m,c)[0])both.push(m)}
}
if(M0.join()!=="91,901,991,1111,9001,9091,9901,9991,10111,11011,11101,90001,90091,90901,90991,98911,99001,99091,99901,99991"||both.length!==16||longest!==11)throw Error("census");
```
The result also implies that if an arbitrary given tape (including the actual half-gap parity tape) has unbounded 6-runs and infinitely many 7s, every M not passing the finite test produces infinitely many outsiders. Passing is an existential witness, not a guarantee for that actual tape. The dimension is conditional on the requested long-run hypothesis, which is not known for pi itself.

## Three independent archive bridges

- [Guarded Collatz pumping memory 2026-10-04](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_guarded_pumping_memory_20261004.md): one legal return word is not automatically repeatable when the arithmetic register is unbounded. In the present case the bounded exact carry SCC certifies repeatability.
- [Wrapped neutral tournament refill](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/symmetry_port_return_20261113/clock/PROOF.md): an actual port-return word, rather than a scalar count, can be substituted indefinitely; here the binary witness A is physical and the zero carry is the protected interface.
- [Alternating-tail Collatz DFAO sharp non-power extremals](https://github.com/eliottcassidy2000/math/blob/main/research/weil-collatz-alternating-tail-dfao-sharp-nonpower-extremals.md): the actual recurrent state and arbitrary finite prefix must be distinguished. This decimal automaton locates the exact SCC where long-run tails can live, not merely any real-valued limit mantissa.

No conclusion that pi has unbounded 6- or 7-runs is made.
