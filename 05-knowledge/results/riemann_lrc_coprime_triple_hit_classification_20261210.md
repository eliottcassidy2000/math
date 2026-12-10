# A quarter of the coprime Lonely Runner candidates can give a three-hit phase

**Result.** In the [original dyadic speed-one decoder](riemann_lrc_raw_speed_one_optimal_full_decoder_20261210.md), put \(L=2D,\ M=LD,\ Q=L+1\) and restrict to odd \(1\le m<D\) with \((m,Q)=1\). Let \(d\) be the least positive residue of \(Mm^{-1}\pmod Q\). A count of **three** varying deleted points is possible if and only if \(d\) is even and \(d<D\); every such triple is a length-three arithmetic progression of difference \(d\). Asymptotically one quarter of the coprime candidates allow a triple. The other three quarters have only ternary answers, so every full-class adaptive decoder requires at least
\[
       (1-o(1))\log_3 D
\]
queries in the worst case, improving the earlier [four-answer lower bound](https://github.com/eliottcassidy2000/math/commit/5c011ead5be86deaec8a5ae4a75319de7aa56936). The leading constant of the optimal query count is not determined.

## 1. A triple forces literal equally spaced addresses

Use arbitrary integer lifts inside the same open arc of length \(L\), even for a wrap. The [atom equation](riemann_lrc_raw_speed_one_optimal_full_decoder_20261210.md) is
\[
        ma=Qk+Mh,\qquad |k|<D,\quad k\ \mathrm{odd}
\]
with the two omissions \(a=\pm Q\bmod M\). Two atoms with the same \(h\) are at least \(2Q>L\) apart. Also two atoms in a common arc cannot have \(h\)'s differing by three or more: their product-address difference would have size at least \(3M-2Q(D-1)>M>mL\). Thus there are at most three atoms, and in a triple their \(h\)'s are consecutive.

Number the atoms \(a_0,a_1,a_2\) by increasing \(h\). From the second difference of their atom equations and \((m,Q)=1\) we have \(Q\mid a_0-2a_1+a_2\). This difference is even and of absolute value \(<2L<2Q\), hence is zero. The endpoints are in increasing address order since \(m(a_2-a_0)\ge2M-2Q(D-1)>0\). Their step is positive, even, less than \(D\), and congruent to \(Mm^{-1}\pmod Q\). This proves necessity, identifies the step uniquely, and works for all real phase starts.

## 2. Sufficiency and an exact phase measure

Given even \(0<d<D\) as above, write \(md=M-Qt\) and put \(r=D-t\). Then \(t\) is even, \(0<t<D\), and \(r\) is positive even. Any odd central index \(k\) with \(|k|<r\) makes three full atoms, with signed \(k\)-indices \(k+t,k,k-t\) in a suitable increasing-address lift. They fit in an open arc because \(2d<L\). Exactly \(r\) odd \(k\)'s are available before the omissions.

The two omitted atoms have indices \(\pm m\). Since \(md=Qr-D\) and \(d<D\), we have \(m>2r-1+r/D\) and hence \(m\ge2r+1\). Thus neither \(\pm m\) nor \(\pm(m+t)\) can be a central index; the only central indices potentially excluded are \(\pm(m-t)\). Therefore the number \(T_m\) of surviving triples is exactly
\[
                  T_m= r-2\mathbf1_{\{|m-t|<r\}}.
\]
If \(r\ge4\), this is positive. When \(r=2\), the two losses would require \(m=D-3\) or \(D-1\) and \(md=3D+2\). The respective divisibility tests require \(D-3\mid11\) or \(D-1\mid5\); neither is possible in the admissible dyadic range with \(0<d<D\) (the \(D=4,\ m=1\) case would have \(d>D\)). So positivity holds here too. Thus the residue criterion is both necessary and sufficient, not just a potential-hit estimate.

Each surviving triple is counted on an open interval of starts of length \(L-2d\); two such intervals cannot overlap, as at most three atoms ever fit. For coprime \(m\) passing the residue test,
\[
              \Pr_{x\ \mathrm{uniform}}(F_m(x)=3)
                      =\frac{T_m(L-2d)}{M}.
\]
On integer start phases, the exact number of three-hit starts is \(T_m(L-2d-1)\), because both interval endpoints are integers and excluded. There are no further triple starts.

## 3. Count the residue chart and obtain a larger lower-bound constant

Write \(d=2y\). Since \(2M\equiv1\pmod Q\), the test is exactly the modular hyperbola
\[
       4my\equiv1\pmod Q,\qquad 1\le m<D,\quad m\ {\rm odd},
       \qquad 1\le y<D/2 .
\]
The odd progression in \(m\) has step 2, a unit modulo \(Q\). The [complete Kloosterman bound used for modular inverse equidistribution](https://academic.oup.com/qjmath/article/73/1/01/6168578) gives the rectangle count
\[
     \frac{(D/2)(D/2-1)}{Q^2}\varphi(Q)+O(Q^{1/2+o(1)})
                =\frac{\varphi(Q)}{16}+O(Q^{1/2+o(1)}).
\]
For clarity, write the two indicators as discrete Fourier expansions. At frequencies \(a,b\), the complete sum is bounded by \(\tau(Q)\sqrt{Q\,\gcd(a,b,Q)}\). The zero-zero term supplies the displayed main term. For any divisor \(e\mid Q\), each progression's sum of absolute Fourier coefficients over the **nonzero** multiples of \(e\) is \(O((Q/e)\log Q)\) by the geometric-series estimate; multiplying frequencies by the progression step preserves this set. Majorize \(\sqrt{\gcd(a,b,Q)}\) by \(\sum_{e\mid\gcd(a,b,Q)}\sqrt e\) and sum. Two nonzero frequencies contribute \(O(Q^2\log^2 Q)\) before the \(Q^{-2}\) normalization and Weil factor, and one zero frequency contributes \(O(Q^2\tau(Q)\log Q)\), sufficient for the stated error. The same argument works for every subrectangle of the two ranges.

There are \(\varphi(Q)/4+O(2^{\omega(Q)}+1)\) total admissible coprime multipliers by inclusion–exclusion in the odd progression. Since \(\varphi(Q)=Q^{1-o(1)}\), the triple-capable fraction tends to \(1/4\). In fact the three-hit probability averaged over uniform coprime \(m\) and continuous uniform \(x\) tends to \(1/96\): conditional on the hyperbola rectangle, \((m/D,d/D)\) tends to uniform measure on the unit square by the same subrectangle counts. With \(u=m/D,\ v=d/D\) the phase formula is \(uv(1-v)/2+O(1/D)\), uniformly there. Its square average is \(1/24\), and only a quarter of the coprime inputs occur in that rectangle.

For the lower bound, fix the other three quarters as the hard input class. Every query, including one on an arbitrary denominator, has at most three different candidate-dependent answers; if the grid misses denominator \(M\) it has just one. A depth-\(q\) deterministic strategy has at most \(3^q\) leaves, and the hidden good-time sets are distinct. The class has \(D^{1-o(1)}\) members, giving the displayed bound. For a randomized strategy with worst-case query cap \(q\), and success at least \(1-\epsilon\) on each hidden input, each fixed random seed can be correct on at most \(3^q\) of the class members. Averaging over seeds gives \(3^q\ge(1-\epsilon)D^{1-o(1)}\), with the class size as above. Thus the same leading lower constant holds at any fixed success probability.

## Exact replay

The code checks the criterion, exact triple counts, and continuous three-hit measure by direct atom enumeration through \(D=2048\). Each row reports \(D\), number of coprime multipliers, residue-test count, actual triple-capable count, average continuous three-hit probability and maximum triple count for a single multiplier.

```js
function mod(x,m){return (x%m+m)%m;}
function gcd(a,b){while(b){[a,b]=[b,a%b];}return a;}
function inv(a,M){
 let r0=M,r1=a,s0=0,s1=1;
 while(r1){const k=Math.floor(r0/r1);[r0,r1]=[r1,r0-k*r1];[s0,s1]=[s1,s0-k*s1];}
 return mod(s0,M);
}
function atoms(D,m){
 const L=2*D,M=L*D,w=inv(mod(m*(L-1),M),M), z=[];
 for(let b=1-D;b<D;b+=2){const a=mod(w*b,M);if(a%L!==1 && a%L!==L-1)z.push(a);}
 return z.sort((a,b)=>a-b);
}
function oracle(z,D,x){
 const M=2*D*D,L=2*D;
 return z.reduce((sum,a)=>{const r=mod(a-x,M);return sum+(0<r&&r<L ? 1 :0);},0);
}
function scan(s){
 const D=2**s,L=2*D,Q=L+1,M=L*D;
 let units=0,tripleRows=0,raw=0,prNumer=0,ext=0,maxTriple=0;
 for(let m=1;m<D;m+=2) {
  if(gcd(m,Q)!==1)continue;units++;
  const d=mod(M*inv(m,Q),Q), k0=(M-m*d)/Q;
  const valid=0<d&&d<D&&d%2===0;
  raw+=+valid;
  const topics=[];
  if(valid)for(let k=-(D-k0)+1;k<D-k0;k+=2){
   if([k-k0,k,k+k0].every(z=>Math.abs(z)!==m))topics.push(k);
  }
  const z=atoms(D,m);const y=z.concat(z.map(a=>a+M));let brute=0;
  for(let j=0;j<z.length;j++)if(y[j+2]-y[j]<L){
   if(!valid||y[j+1]-y[j]!==d||y[j+2]-y[j+1]!==d)throw Error("unexpected triple");
   if(y[j+3]-y[j]<L)throw Error("unexpected four");
   brute++;
  }
  if(brute!==topics.length)throw Error([D,m,brute,topics.length]);
  if(brute){tripleRows++;prNumer+=brute*(L-2*d);maxTriple=Math.max(maxTriple,brute);}
 }
 return [D,units,raw,tripleRows,prNumer/(units*M),maxTriple];
}
console.log(Array.from({length:9},(_,i)=>scan(i+3)));
```
