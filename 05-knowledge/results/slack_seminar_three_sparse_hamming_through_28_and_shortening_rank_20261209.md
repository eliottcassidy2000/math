# Three-sparse Hamming encoders through degree 28, and an exact shortening test

Extend [Shannon's witnesses through degree 20](slack_seminar_three_sparse_hamming_witnesses_through_20_20261209.md) and [Gauss's degree-eight shortening bank](slack_seminar_three_sparse_shortened_hamming_8_20261209/README.md). The three nontrivial cyclic trinomials below were found by exact field replay; degree 24 is another multiple of eight, where the primitive-trinomial shortcut is unavailable.

For \(n=2^s-1\), let \(\alpha=X\bmod P\). The following \(1+X^a+X^b\) vanish among \(n\)th roots exactly on the Frobenius orbit of \(\alpha\). P is given as the hexadecimal bitmask of its coefficients.

| s | P | a | b |
|---:|---:|---:|---:|
|21|200005|2|21|
|22|400003|1|22|
|23|800021|5|23|
|24|1000087|7|11300301|
|25|2000009|3|25|
|26|4000047|1|45521982|
|27|8000027|3|58538346|
|28|10000009|3|28|

The proof is the [cyclic generator criterion](slack_seminar_three_sparse_hamming_witnesses_through_20_20261209.md): take any basis of the cyclic shifts, or the first n−s shifts. Every probe then depends on at most three inputs, and the resulting full Hamming distance and length are optimal. For the primitive-trinomial rows 21, 22, 23, 25 and 28, this also gives all sphere-optimal shortenings of length \(2^{s-1}<n'\le 2^s-1\): take the \(n'-s\) consecutive **nonwrapping** shifts inside the retained interval of length \(n'\). They are independent by their leading terms and lie in the shortened code. The retained parity-check columns span the full s-dimensional space (there are too many to fit in a hyperplane). Thus these shortenings already have the required dimension \(n'-s\) and distance at least three.

## Exact criterion for shortening with surviving shifts of the same trinomial

Remove a set R of t output positions, and let \(F=R\cup(R-a)\cup(R-b)\) mod n be the shift indices forbidden by those positions. The span of all remaining shifts has dimension
\[
 n-|F|-s+\operatorname{rank}_{\mathbb F_2}\{\alpha^{-j}:j\in F\}.
\]
In particular if \(n-t>2^{s-1}-1\), the surviving shifts generate the full shortened Hamming code precisely when the displayed field rank equals \(|F|-t\). This is an exact test for this chosen cyclic witness, not a nonexistence certificate for all possible three-sparse representations.

Indeed the relations on the n shifts form the s-dimensional simplex space of vectors \((\mathrm{Tr}(\gamma\alpha^{-j}))_j\). Each is a relation: its convolution with the coefficient vector of the trinomial is zero because \(1+\alpha^a+\alpha^b=0\). Nondegeneracy of the trace pairing and the gcd dimension s show these are all relations. The relations on the surviving shifts are exactly those simplex vectors zero on F. This proves the formula.

A useful analytic shortening rule follows: if \(a+t\le s\), deleting t consecutive output slots succeeds. Translate to \(R=[0,t-1]\). The field span from F is the sum \(W+\alpha^aW+\alpha^bW=W+\alpha^aW\), where \(W=\langle1,\alpha^{-1},\ldots,\alpha^{-(t-1)}\rangle\). The two exponent intervals have combined size \(t+\min(t,a)\) and lie within a block of at most s consecutive exponents, which are independent. Meanwhile \(|F|\le2t+\min(t,a)\). The formula therefore gives at least the full shortened dimension, with equality since all surviving shifts belong to that code. This certifies at least 17,25,24 consecutive removals for the new nonprimitive-trinomial cases s=24,26,27 respectively, without searching for new triangle rows.

## Exact standalone replay

~~~js
const rows = [
 [21,0x200005,2,21,[7,127,337]],
 [22,0x400003,1,22,[3,23,89,683]],
 [23,0x800021,5,23,[47,178481]],
 [24,0x1000087,7,11300301,[3,5,7,13,17,241]],
 [25,0x2000009,3,25,[31,601,1801]],
 [26,0x4000047,1,45521982,[3,2731,8191]],
 [27,0x8000027,3,58538346,[7,73,262657]],
 [28,0x10000009,3,28,[3,5,29,43,113,127]]
];
for (const [s,P,a,b,primes] of rows) {
 const top=2**s, n=top-1;
 let rem=n;
 for(const q of primes) {
   for(let k=2;k*k<=q;k++) if(q%k===0) throw Error('factor primality');
   while(rem%q===0) rem/=q;
 }
 if(rem!==1) throw Error('factorization');
 const mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>>=1;
   x<<=1;if(x&top)x^=P;}return z;};
 const pow=(e)=>{let x=2,z=1;while(e){if(e&1)z=mul(z,x);
   e>>>=1;x=mul(x,x);}return z;};
 if(pow(n)!==1||primes.some(q=>pow(n/q)===1)) throw Error('not primitive');
 if((pow(a)^pow(b))!==1) throw Error('does not vanish at alpha');
 if(b===s&&P===(top|(1<<a)|1)){console.log(s,'primitive trinomial');continue;}
 const table=(c)=>Uint32Array.from({length:1024},(_,j)=>
   mul((j&255)<<((j>>>8)*8),c));
 const A=table(pow(a)), B=table(pow(b));
 const step=(T,x)=>T[x&255]^T[256|((x>>>8)&255)]^T[512|((x>>>16)&255)]^T[768|(x>>>24)];
 let x=1,y=1,roots=0;
 for(let j=0;j<n;j++){
   if((x^y)===1){if(!j||(j&(j-1)))throw Error('extra root');roots++;}
   x=step(A,x);y=step(B,y);
 }
 if(roots!==s)throw Error('missing root');
 console.log(s,roots);
}
~~~

This is a finite set of certificates, not a proof that ternary-sparse cyclic Hamming encoders exist at every degree or every shortening.
