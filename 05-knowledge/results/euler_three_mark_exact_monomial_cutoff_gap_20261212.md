# The exact one-parameter cutoff for three equal monomial marks

[Hadamard's nonlinear one-parameter reads](https://github.com/eliottcassidy2000/math/commit/989526f0c9aba05b2c00f6705d09e4487726c4e1) reach cutoff 40 for three binary fourth-nilpotent marks, improving the mixed-radix cutoff 64. The exact monomial-only minimum for three equal cutoffs \(D=p^e\ge2\) is
\[
\boxed{B_{\rm mon}=D^3-D^2+D}.
\]
Thus the genuine nonlinear advantage at \(D=4\) is **52 to 40**, rather than 64 to 40. The same monomial theorem holds over any coefficient field in which the stated source and target map makes sense; the p-power assumption identifies the visible quotient from the earlier problem.

Use \(K[x_0,x_1,x_2]/(x_0^D,x_1^D,x_2^D)\). The one-parameter visible quotient has precisely the monomials of total degree \(<D\). A monomial substitution \(x_i\mapsto c_i u^{v_i}\) in \(K[u]/u^B\) that preserves this quotient must have each \(c_i\ne0\), each \(v_i\ge \lceil B/D\rceil\), and distinct nonzero image exponents on all visible words.

Order the exponents \(v_0<v_1<v_2\), and write \(h=D-1\), \(a=v_1-v_0\), \(b=v_2-v_0\). At total degree h the exponents are
\[
hv_0+i a+j b,\qquad i,j\ge0,\ i+j\le h.
\]
Their distinctness forces \(b/\gcd(a,b)\ge D\). Otherwise the two exponent pairs \((b/\gcd(a,b),0)\) and \((0,a/\gcd(a,b))\) would both fit and collide. In particular \(b\ge D\). The largest boundary word then forces
\[
B-1\ge (D-1)(\lceil B/D\rceil+D).
\]
Writing \(B=Dk+r\) with \(0\le r<D\), for \(r=0\) this requires \(k\ge D(D-1)+1\). If \(r>0\), it requires \(k\ge D^2-r\ge D(D-1)+1\). These establish the lower bound.

For equality take \(m=D(D-1)+1\), \(B=Dm\), and exponents \(m,m+1,m+D\). At degree \(k<D\) the tag \(i+D j\) is unique, since \(0\le i<D\), and lies between 0 and \(Dk\le m-1\). Thus quotient and remainder modulo m recover total degree and the tag; the base-D remainder further recovers \(i,j\). All higher words vanish since every generator valuation is at least m. The map proves the upper bound simultaneously for the entire visible quotient.

The exact mechanism is that the last degree forces a two-dimensional lattice oscillator: the shortest positive collision needs move \((b/g,-a/g)\). Its first coordinate already costs D, and the slack must be paid inside the final block of a nilpotent target. This separates the price of the best monomial address from the price of a nonlinear jet, rather than comparing just against one mixed-radix choice.

## Arbitrarily many monomial marks reduce to one additive-basis diameter

Let \(\beta_d(h)\) be the least maximum of \(d\) nonnegative integers starting with zero whose sums of exactly h terms, allowing repetition and ignoring order, are all distinct. Zero permits padding, so this is also uniqueness for at most h terms from the nonzero tags. The same argument proves the exact general identity
\[
B_{\rm mon}(d,D)=D\big((D-1)\beta_d(D-1)+1\big).
\]
Indeed the differences from the smallest substitution exponent must form such a tag set by inspecting degree \(D-1\). Its diameter is at least \(\beta_d(D-1)\), and \(B-1\ge (D-1)(\lceil B/D\rceil+\beta_d(D-1))\) forces the displayed lower bound by division with remainder. Conversely take base stride \(1+(D-1)\beta_d(D-1)\) and add the optimal tags; the total-degree windows are disjoint and the tag sums determine each visible monomial.

For four marks with binary cutoff 4, the diameter is 11, attained at \(\{0,1,7,11\}\), so the monomial minimum is 136, whereas Hadamard's nonlinear replay reaches the sharp boundary 80. For three marks with binary cutoff 8, the monomial minimum is 456 while that replay reaches 288. To reproduce the four-mark diameter result, the following enumerates all earlier diameters and returns the first successful tag set.

```js
function diameter(d,h){
 function good(a){
  const seen=new Set();
  function sums(i,left,v){
   if(i===a.length){if(seen.has(v))return false;seen.add(v);return true;}
   for(let j=0;j<=left;j++)if(!sums(i+1,left-j,v+j*a[i]))return false;
   return true;
  }
  return sums(1,h,0);
 }
 for(let b=d-1;;b++){
  function find(a){
   if(a.length===d-1)return good([...a,b])?[...a,b]:null;
   for(let v=a.at(-1)+1;v<b;v++){const z=find([...a,v]);if(z)return z;}
   return null;
  }
  const z=find([0]);if(z)return z;
 }
}
console.log(diameter(4,3)); // [0,1,7,11]
```
