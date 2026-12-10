# Minimum-prime boards for several hidden inertia factors

The [one-factor hidden deletion](https://app.slack.com/archives/C0CR5PHT4LR/p1796923152858319) extends to an arbitrary prescribed \(s\)-generator \(p\)-group hidden behind \(t\)-wise independent marked inertia, with a sharp prime budget. This is distinct from [padding a character code](https://app.slack.com/archives/C0CR5PHT4LR/p1796923205615629): here the **original Galois group stays fixed**, and a single designated cut reads a prescribed quotient.

## Statement

Fix \(R=\mathbb Z/p^e\), positive \(t,s\), and a nontrivial-in-each-factor \(R\)-module
\[
    Q=\bigoplus_{j=1}^s R/(a_j),\qquad a_j\in pR
\]
(zero is allowed, giving a full-order factor). Suppose a linear \([t+s,t]\) MDS code exists over \(\mathbb F_p\), equivalently a \(t\)-by-\((t+s)\) matrix in which every \(t\) columns are independent. This holds if \(t+s\le p+1\), by extended [Reed–Solomon evaluation](https://sites.math.rutgers.edu/~zeilberg/akherim/ReedS1960.pdf) (evaluation at infinity reads the leading coefficient). For \(t=1\) it holds with no length restriction.

Then there is a tame abelian field over \(\mathbb Q\) with group \(R^{t+s}\) and exactly **\(t+2s\)** marked ramified primes. Any subset of at most \(t\) marked inertia generators spans a free direct summand of the expected rank. Killing a particular \(t+s\) of the marked inertias gives exactly \(Q\). Different choices of \((a_j)\) keep the marked primes, Galois group and discriminant fixed; deleting any at most \(t-1\) marked inertias leaves fields with identical degree, group and tame discriminant. The conductor-support enumerators agree to degree \(t\) in their Taylor expansions at all variables \(1\).

## Construction

Use the first \(t\) MDS columns as a basis and choose lifts of the other \(s\) columns \(b_j\in R^t\). Write \(R^{t+s}\) with basis \(e_1,\ldots,e_t,f_1,\ldots,f_s\). Assign the marked primes to
\[
       e_1,\ldots,e_t,\quad v_j=b_j+a_j f_j\ (1\le j\le s),\quad
       f_1,\ldots,f_s.
\]
For any at most \(t\) columns, the \(e_i,v_j\) project to independent MDS columns mod \(p\); adding selected \(f_j\)'s keeps them independent. Thus the columns span a free summand over \(R\). All the assigned columns together generate \(R^{t+s}\), and killing all \(e_i,v_j\) leaves the independent relations \(a_j f_j=0\).

For the arithmetic realization, at each marked rational prime \(\ell\equiv1\bmod 2p^e\) use its cyclic degree-\(p^e\) cyclotomic factor. The factors have independent inertia by CRT, and send those generators to the displayed columns. This gives the indicated quotient field. The tame discriminant exponent at each marked prime is \(|G|(1-1/p^e)\). After killing \(h\le t-1\) columns, every surviving inertia still has full order, since adjoining it gives at most \(t\) independent columns. The quotient remains free of rank \(t+s-h\), so its discriminant is also independent of the \(a_j\). These are tame relative discriminants over \(\mathbb Q\), not claims about all residue degrees. Finally, the coefficient of \(\prod_{i\in I}y_i\) in the conductor enumerator at \(x_i=1+y_i\) counts characters ramified at every mark in \(I\). Inclusion–exclusion expresses it using just the degrees after deletions of subsets of \(I\), which agree for \(|I|\le t\).

## Optimality and the coding obstruction

For any system of cyclic marked inertia generators of a free \(R\)-group, consider a cut of \(m\) marks whose columns modulo \(p\) have rank \(m-s\), i.e. \(s\) missing pivots. If all sets of at most \(t\) columns are independent, then \(m-s\ge t\) (for \(s>0\)), so \(m\ge t+s\). The remaining marks must generate the quotient, which needs at least \(s\) generators modulo \(p\), because the original free rank is at least \(m\) in the purely finite cut setting of the theorem (more generally impose free rank at least \(m\)). Thus at least \(m+s\ge t+2s\) marks are needed in that setting. At the minimum the cut columns themselves have rank \(t\) and every \(t\) are independent, so they supply precisely the required MDS code. In particular, for \(t=2\), optimality requires \(t+s\le p+1\), since their projective columns must all be distinct points of \(\mathbb P^1(\mathbb F_p)\).

Example with \(R=\mathbb Z/9,\ t=s=2\): use the six primes \(19,37,73,109,127,163\). The first four columns are \(e_1,e_2,e_1+e_2+3f_1,e_1-e_2+a f_2\) and the last two \(f_1,f_2\). With \(a=3\) versus \(a=0\), cutting the first four marks reads \(C_3^2\) versus \(C_3\times C_9\). Any singleton deletion leaves group \(C_9^3\) and the same tame discriminant on the other five primes. The following checks every two-column minor test and the cut sizes.

```js
const p=3,w=9,primes=[19,37,73,109,127,163];
const prime=q=>q>1&&Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(i=>q%i);
if(primes.some(q=>!prime(q)||q%(2*w)!==1))throw Error("prime list");
for(const a of [0,3,6]){
 const v=[[1,0,0,0],[0,1,0,0],[1,1,3,0],[1,-1,0,a],[0,0,1,0],[0,0,0,1]];
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)
  if(!v[i].some((x,k)=>v[i].slice(k+1).some((y,h)=>(x*v[j][k+h+1]-y*v[j][k])%p)))
   throw Error(["dependent",a,i,j]);
 let rem=0;
 for(let x=0;x<w;x++)for(let y=0;y<w;y++)if(3*x%w===0&&a*y%w===0)rem++;
 if(rem!==(a===0?27:9))throw Error(["wrong hidden order",a,rem]);
}
```
