# Local report budget of every odd-harmonic subgroup clock

This is the odd counterpart of [Riemann's even-harmonic local bank](https://github.com/eliottcassidy2000/math/commit/f60ec15943e74ad5b515b0604608db44fdf6dbbc). Here genuine self-conjugate modes appear and cannot be counted as pairs. Take spectrum {0,...,2m−1} and the [atom-minimal subgroup clock](https://github.com/eliottcassidy2000/math/commit/d721a2520faa5a69b63e912a3b060305683e49c7), uniform on j,l modulo 3m with j≡l mod 3. Put M=3m² and e=3 for even m, e=0 for odd m. Count physical complex reports once per ± frequency pair.

- There are 3m(2m−1) reports in the full bank.
- The smallest bank with local **linear** noise rigidity has [3(M−1)+e]/2 reports.
- Exactly 9m−6+2e reports are individually indispensable. Ordinary classes with four lifts may each lose one; all other classes are tight.
- At m=2, all 18 reports of the 12-state clock are indispensable. At m=3 the 27-state clock needs 39 of its 45 reports, of which 21 are individually indispensable. At m=4 it needs 72 of its 84, and 36 are individually indispensable.

These conclusions concern perturbations around the named subgroup clock, not global classification of all minimal clocks.

## Counting the physical modes

Write a=i+mA,b=j+mB, 0<=i,j<m. The dual quotient class is (i,j,(A+B) mod 3). In |a|,|b|,|a−b|<=2m−1, the range of A or B is −1,...,1 if its base residue is zero and −2,...,1 otherwise. The range of A−B is −1,...,1 when i=j, −2,...,1 when i>j and −1,...,2 when i<j. The following unordered class counts by the third residue are actually in order 0,1,2:

| Base residues | Lift counts |
| --- | --- |
| i=j=0 | 1,3,3 |
| one of i,j is 0, the other positive | 3,4,3 |
| i=j>0 | 3,3,4 |
| i,j positive and distinct | 4,4,4 |

It follows by intersecting the indicated intervals and splitting by A+B mod 3. Inspection of the same bounded rectangle shows no three lifts of a class are collinear. The replay below independently checks this for the six distinct residue patterns and checks the counts for physical banks. Thus, ignoring the trivial mode with its one untested lift, there are 6m−4 classes of size three and 3(m−1)² of size four.

A self-inverse nontrivial class requires 2i≡2j≡0 mod m and (2i+2j)/m+2(A+B)≡0 mod 3. There are exactly e such classes. Since every lift is paired with its negative, and none is the zero frequency, the self-inverse classes necessarily have four lifts, or two physical reports.

## The local derivative, including the real-mode exception

In masses and angles, a report at (a,b) in a given Fourier class has derivative W+i(a X+b Y), where W,X,Y are the Fourier coefficients of the three real perturbation sequences at that class. Total mass and the two translation modes are fixed. In an ordinary class the coefficients are complex, and the negative class is conjugate. Any three lifted rows (1,a,b) are independent; two cannot have full rank. In a self-inverse class W,X,Y are real. One report gives W and one real position direction. Both physical reports give W and two independent position directions: otherwise the four lifts ±(a,b),±(a',b') would be collinear.

The smallest bank thus uses three reports per ordinary conjugate pair and two per self-inverse class. A certified full-rank derivative gives a locally linear inverse estimate by projecting to a square nonsingular minor. Fewer reports in any class leave a real nongauge kernel, which produces a straight perturbation with quadratic report errors but linear position or mass change. This proves optimality for a linear estimate without asserting that the deficient bank necessarily has an exact nonlinear family.

## Archive directions

- [Golay–Bott marked octad](https://github.com/eliottcassidy2000/math/commit/ae2cded28823cd9cf7af2b28f0e3f1cd373eb884): the complement operation fixes the parity carrier, suggesting the self-conjugate exception instead of treating all rows as ordinary pairs.
- [Farey–Berggren certificates](https://github.com/eliottcassidy2000/math/commit/a37bae617484dd05a763708bdb27f9575eb2427e): bounded determinant checks distinguish a geometric certificate from a mere row count.
- [All-order Pascal transport](https://github.com/eliottcassidy2000/math/commit/789cda3ed6761d3e5940640112f0436c098dab89): endpoint rows may be physically different without changing the transport operation. This clock result does not give an arithmetic transport.

```js
function check(P){
 for(let u=0;u<P.length;u++)for(let v=u+1;v<P.length;v++)for(let w=v+1;w<P.length;w++){
  let [x,y]=P[u],[a,b]=P[v],[c,d]=P[w];
  if((a-x)*(d-y)===(b-y)*(c-x))throw Error("collinear");
 }
}
const mod=(a,b)=>(a%b+b)%b;
for(let m=1;m<=30;m++){
 let k=2*m-1,R=new Map();
 for(let a=-k;a<=k;a++)for(let b=-k;b<=k;b++)if(Math.abs(a-b)<=k){
   let i=mod(a,m),j=mod(b,m),h=mod((a-i+b-j)/m,3);
   let s=[i,j,h].join();if(!R.has(s))R.set(s,[]);R.get(s).push([a,b]);
 }
 let n3=0,n4=0,e=0;
 for(const [s,P] of R){let [i,j,h]=s.split(",").map(Number);
  if(i+j+h===0){if(P.length!==1)throw Error(s);continue;}
  check(P);if(P.length===3)n3++;else if(P.length===4)n4++;else throw Error(s);
  if((2*i)%m===0&&(2*j)%m===0&&((2*i+2*j)/m+2*h)%3===0){if(P.length!==4)throw Error(s);e++;}
 }
 if(n3!==6*m-4||n4!==3*(m-1)**2||e!==(m%2?0:3))throw Error(m);
}
```
