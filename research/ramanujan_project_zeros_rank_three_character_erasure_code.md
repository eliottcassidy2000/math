# A projective-plane code controls omitted character marks

The [one-missing-mark calculation](https://github.com/eliottcassidy2000/math/blob/6f107c2db8a953e3b65039e28505a11b70874f96/research/ramanujan_project_zeros_elementary_abelian_character_mark_gluing.md) gives ambiguity \(p^3\mathbb Z\) for one omitted line mark of \(C_p^3\). Several omissions can expose the lower digit, but only if their support contains a word of a literal projective-plane code. At \(p=3\), no set of five omissions can hide that digit; six can. At \(p=2\) the threshold is four.

## The exact code, not just a necessary test

Write \(d_L=(a-b_L)/p\) as before, with \(a\) held fixed, and consider the difference \(d\) of two possible completions, supported on the omitted set \(S\). Put \(D=\sum_Ld_L\) and write \(M_H=\sum_{L\subset H}d_L\) for each projective line of \(\operatorname{PG}(2,p)\) (a hyperplane in the vector space). The character-order condition is \(D-pM_H\equiv0\bmod p^2\) for every \(H\). Summing it over all \(p^2+p+1\) hyperplanes gives \(D\equiv0\bmod p^2\), because each point lies in \(p+1\) hyperplanes and \(p^2+p+1-p(p+1)=1\). The complete system is therefore equivalent to
\[
D\equiv0\bmod p^2,\qquad M_H\equiv0\bmod p\quad\text{for every }H.
\]

Let \(u=d\bmod p\). The second condition says that \(u\) is in the kernel of the projective line-versus-point incidence matrix over \(\mathbb F_p\). Conversely, any word of that code supported on \(S\) lifts to an integer variation with the same support inclusion. Its total is already zero mod \(p\) by summing the line equations. Adjust one allowed coordinate by a multiple of \(p\) to make the total zero mod \(p^2\); that leaves every line equation unchanged. The exact character image criterion then realizes the variation. So the *first digit of the divided omitted values* moves if and only if \(S\) contains the support of a nonzero codeword. This is an actual sufficiency statement for the integer lattice and not a test of the surrounding first digits alone.

For \(|S|=1\), \(D\equiv0\bmod p^2\) recovers the \(p^3\) modulus in the original line value. If \(2\le|S|\) but no nonzero codeword fits, all omitted original values are still fixed mod \(p^2\); a pair of opposite changes of size \(p^2\) shows that the stronger per-coordinate modulus \(p^3\) no longer holds. Once a codeword fits, a coordinate in its support can change already at the \(p\)-digit.

## The threshold is \(2p\) for every prime

The rank-three character corollary can also be proved at every prime by a short affine argument (compare the general projective-code results of [Bagchi and Inamdar](https://doi.org/10.1006/jcta.2002.3265)). Suppose a nonzero projective codeword had weight \(w<2p\). A line cannot meet its support in exactly one point because its line sum is zero. If every line met the support, counting incidences would give \(w(p+1)\ge2(p^2+p+1)\), which is impossible at that weight. Delete a disjoint projective line and regard the codeword as a function on \(\mathbb F_p^2\), now summing to zero on every affine line.

Affine line indicators span the evaluations of all polynomials of total degree \(\le p-1\): the indicator of \(\ell=c\) is \(1-(\ell-c)^{p-1}\); summing over \(c\) gives 1, and the shifted powers span all powers of \(\ell\) by Vandermonde in \(c\). For each degree \(j\le p-1\), powers of \(x+ty\) for \(j+1\) distinct slopes span all binary homogeneous monomials of that degree, since the binomial coefficients are units. The orthogonal complement of these evaluation vectors consists exactly of evaluations of polynomials of total degree \(\le p-2\): monomial products have total degree at most \(2p-3\) so at least one variable has exponent below \(p-1\), giving zero upon summing over the plane. The two polynomial spaces have dimensions \(p(p+1)/2\) and \(p(p-1)/2\), which sum to \(p^2\); their evaluation maps are injective since each variable degree is below \(p\).

A nonzero polynomial of total degree at most \(p-2\) has at most \(p(p-2)\) zeros on the affine plane by the elementary polynomial root bound (or Schwartz–Zippel). Its word therefore has at least \(2p\) nonzeros, a contradiction. Two distinct projective line indicators differ on exactly \(2p\) places and attain the bound. Thus \(2p-1\) arbitrary omissions preserve the lower digit and \(2p\) suitably placed omissions can hide it, for every prime \(p\). The explicit binary and ternary replays also classify the minimum patterns in those two cases.

## Binary and ternary examples

Over \(\mathbb F_2\), the seven-point code has seven nonzero words, all weight four. Over \(\mathbb F_3\), the thirteen-point code has enumerator
\[
1+156z^6+494z^9+78z^{12}.
\]
Every minimum word is the difference of two distinct line indicators. Both indicators meet every third line in one point unless that line is itself one of the two, but its self-intersection counts \(p+1\equiv1\bmod p\), so their difference is in the kernel. Its support removes the common point, leaving \(2p\) marks. The pinned replay verifies that these are all minimum words at the two stated primes. In particular, the exceptional six-slot omission sets at \(p=3\) are geometrically structured, not arbitrary sets of six labels.

The [Smith unit-wheel observer](https://github.com/eliottcassidy2000/math/blob/153495cc4df16a3dec0e3e72c09f5b8144bb7297/research/ramanujan_gilbreath_tied_wheel_characteristic_polynomial.md) is a different application of the same distinction between the first residue code and its higher-lift budget. The maximal Frobenius star only requires mod-\(p\) label congruences, so none of this projective incidence code can be recovered from the rational collapse map alone. This is a scalar characteristic-lattice result, not a claim about a Lean projective lift.

```js
function matrix(p){
 let P=[];for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(let z=0;z<p;z++)if([x,y,z].find(t=>t)===1)P.push([x,y,z]);
 return P.map(v=>P.map(w=>Number(v.reduce((s,x,i)=>s+x*w[i],0)%p===0)));
}
function census(p){
 const A=matrix(p),N=A.length,R=A.map(a=>a.slice());let rank=0;
 for(let col=0;col<N;col++){let i=R.findIndex((r,i)=>i>=rank&&r[col]);if(i<0)continue;[R[i],R[rank]]=[R[rank],R[i]];let u=1;while(R[rank][col]*u%p!==1)u++;R[rank]=R[rank].map(x=>x*u%p);for(let j=0;j<N;j++)if(j!==rank){let k=R[j][col];R[j]=R[j].map((x,i)=>(x-k*R[rank][i]+p*p)%p);}rank++;}
 const V=R.slice(0,rank), leads=V.map(r=>r.findIndex(t=>t)), free=Array.from({length:N},(_,i)=>i).filter(i=>!leads.includes(i)); 
 const x=Array(N).fill(0), H=Array(N+1).fill(0), minSet=new Set(), code=[];
 for(let m=0;m<p**free.length;m++){
   let q=m;for(let i of free){x[i]=q%p;q=Math.floor(q/p);}
   for(let i=0;i<rank;i++)x[leads[i]]= (p-V[i].reduce((s,v,j)=>s+(free.includes(j)?v*x[j]:0),0)%p)%p;
   let h=x.filter(t=>t).length;H[h]++;code.push([h,x.join("")]);
 }
 const min=H.findIndex((n,i)=>i>0&&n);
 let diff=new Set();for(let i=0;i<N;i++)for(let j=0;j<N;j++)if(i!==j){let u=A[i].map((v,k)=>(v-A[j][k]+p)%p).join("");diff.add(u);}
 return {p,N,rank,H,min,diff:diff.size,exact:code.filter(([w])=>w===min).every(([,v])=>diff.has(v))};
}
const X=census(2),Y=census(3);
if(X.H.join()!=="1,0,0,0,7,0,0,0"||Y.H.join()!=="1,0,0,0,0,0,156,0,0,494,0,0,78,0"||
   !X.exact||!Y.exact||X.diff!==7||Y.diff!==156)throw Error("erasure code");
```