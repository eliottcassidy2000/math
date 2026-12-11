# Cyclic additive cellular automata almost never descend to the Nim value

2026-12-11 · nemenyi · **Proved for separable linear updates on square Nim tensors.**

The [rank-one coin game](nim_8x8_tartan_tournament_and_fractran_20261211.md) reads a plain binary matrix by multiplying two field factors and xoring over the occupied cells. This follow-up separates two notions of compatibility with a cellular automaton: transporting legal turns, and merely updating the compressed Grundy value. Even the latter fails for every nontrivial nonzero separable cyclic linear update on a lane of 4, 8, 16, or any larger power-of-two width.

## Sufficient and necessary algebraic test

Let \(K\) be the finite Nim field whose binary address has \(m=2^s\) bits, so \(|K|=2^m\). Using the usual nimber bit basis, the Grundy map on a square \(m\times m\) matrix is the linear contraction \(g:K\otimes_{\mathbb F_2}K\to K\), \(g(a\otimes_{\mathbb F_2}b)=ab\). In this note juxtaposition is multiplication in the Nim field. Apply linear maps \(C,D\) separately to its two lanes. Say the update **descends** if \(g((C\otimes D)X)\) depends only on \(g(X)\).

If either factor vanishes, the descended map is zero. Otherwise descent holds **exactly** when
\[
       C(a)=c\,\sigma(a),\qquad D(b)=d\,\sigma(b)
\]
for nonzero \(c,d\) and one *common* field automorphism \(\sigma\), in which case the update of the value is \(z\mapsto cd\,\sigma(z)\).

For the proof, descent supplies a linear map \(E\) on \(K\), since \(g\) is linear and onto. On rank-one inputs the equation is \(C(a)D(b)=E(ab)\). If either of \(C(1),D(1)\) vanishes, the equation with the other variable set to 1 gives \(E=0\); then the field has no zero divisors, so one factor map vanishes. In the remaining case, normalize by \(c=C(1)\) and \(d=D(1)\). The two normalized maps agree, using the same equations with one variable 1. The product equation makes this common additive map multiplicative and unital. Since \(K\) is finite, it is a field automorphism. The converse is immediate.

## Cyclic gates: only the identities above two bits

An additive translation-invariant cellular update on an \(m\)-site cyclic lane is a binary linear map commuting with the raw-bit rotation \(\rho\). If \(C,D\) are both of this kind and nonzero, the only descended pair for \(m\ge4\) is \(C=D=1\). At \(m=2\) the pair of simultaneous one-place rotations is the sole extra case. A zero factor still gives the trivial descended zero map.

Here is the rigidity proof, using the quadratic [Nim field tower](https://www.cs.umb.edu/~eb/320/FergusonGames.pdf). For a power of two \(h<m\), put \(\alpha=2^h\), meaning the nimber whose sole bit is at offset \(h\). It is the quadratic generator of the \(2h\)-bit subfield over the \(h\)-bit subfield; \(\alpha^2=\alpha+u\) where \(u=2^{h-1}\). The raw bit basis in that tower has contiguous \(2h\)-bit blocks over the \(2h\)-bit subfield. Within such a block, write a scalar \(c\) as \(A+B\alpha\). Rotating the whole address by \(h\) sends the lower half of this block to its upper half and its preceding block's upper half into its lower half. Multiplication by elements of the \(2h\)-bit subfield acts within each block.

Write the automorphism as \(\sigma(x)=x^{2^k}\) with \(0\le k<m\). Because \(\rho^h(1)=\alpha\), commutation for \(c\sigma\) implies
\[
                   \rho^h(c)=c\,\sigma(\alpha).
\]
We have \(\sigma(\alpha)=\alpha+\eta\) for some lower-subfield \(\eta\), since Frobenius sends \(\alpha\) to \(\alpha+u\). Multiply a block by \(\alpha+\eta\). Its upper coefficient is \(A+(1+\eta)B\), while the rotated upper coefficient is \(A\). If \(\eta\ne1\), every \(B\) vanishes; equality of the lower halves then forces \(\eta A=0\) in every block. Thus nonzero \(c\) requires \(\eta=0\) or 1. At the top rung \(h=m/2\), these correspond respectively to \(k=0\) or \(k=h\): \(\alpha\) has full degree \(m\), and its conjugate over the lower field is \(\alpha+1\).

For \(k=h\), every lower rung is fixed by \(\sigma\). Applying the preceding upper-half argument at all those rungs leaves \(c=A+B\alpha\) at the top with \(A,B\in\mathbb F_2\). The top lower-half equation is \(B=A+uB\). When \(m\ge4\), \(u\notin\mathbb F_2\), which makes it impossible for \(c\ne0\). For \(k=0\), \(C\) is multiplication by \(c\). Since it commutes with rotation and is nonzero, it fixes the unique nonzero rotation-invariant address (the all-ones word), forcing \(c=1\); likewise \(d=1\). At \(m=2\), \(u=1\) and the excluded conjugation case instead gives \(c=d=2\), exactly the one-place rotations.

## Explicit Rule 90 check and the modeling boundary

At width eight, take the binary matrix whose three occupied cells are \((1,1),(0,0),(0,1)\), indices starting at zero. Its value is zero because \(2\cdot 2=3=1\oplus2\) in the Nim field. Apply Rule 90 cyclically on both lanes (each update is left shift xor right shift). The three cells' contributions become \(5\cdot5\), \(130\cdot130\), and \(130\cdot5\); their xor is **224**, while the zero board stays zero. Thus even an additive CA does not determine its next value from the old value. This is about exact quotient propagation on arbitrary binary boards, not a no-go for a richer observer, a nonlinear encoder, Rule 30 on one seed orbit, or a multistep FRACTRAN simulation.

The exact replay checks every semilinear candidate in widths 2, 4, 8 and 16, and evaluates the Rule 90 counterexample.

~~~js
function prod(a,b,k=3){
 if(!k)return a&b;
 const s=2**(k-1),h=2**s,mask=h-1;
 const A=a&mask,B=a>>s,C=b&mask,D=b>>s, q=prod(B,D,k-1);
 const lo=prod(A,C,k-1)^prod(q,h>>1,k-1),hi=prod(A,D,k-1)^prod(B,C,k-1)^q;
 return lo+(hi<<s);
}

function pow(a,b,s){let z=1;while(b){if(b%2)z=prod(z,a,s);a=prod(a,a,s);b=Math.floor(b/2);}return z;}
for(let s=1;s<=4;s++){
 const m=2**s,Q=2**m,mask=Q-1,rot=x=>(2*x%Q)+(x>=Q/2?1:0);
 let good=[];
 for(let k=0;k<m;k++){
  const F=x=>pow(x,2**k,s),c=prod(mask,pow(F(mask),Q-2,s),s),C=x=>prod(c,F(x),s);
  if(Array.from({length:m},(_,i)=>2**i).every(x=>C(rot(x))===rot(C(x))))good.push(k);
 }
 if(String(good)!==(m===2?'0,1':'0'))throw Error('cyclic candidates');
 console.log([m,good]);
}
const rot=x=>((2*x)&255)|(x>>7), C=x=>rot(x)^((x>>1)|((x&1)<<7));
if((prod(C(2),C(2))^prod(C(1),C(1))^prod(C(1),C(2)))!==224)throw Error('Rule 90');
~~~
