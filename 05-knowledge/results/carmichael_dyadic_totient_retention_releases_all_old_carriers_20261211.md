# Sharp dyadic totient retention while 13, 19 and 1033 all divide the odd part

**Proved, with an exact finite chart.** For \(m=2^kD\), \(D\) odd, let \(A(m)\) count inverse totients and \(j\) be the length of the initially omitted segment of \(5,17,257,65537\), stopping at the first divisor as in the [3–7 chart](riemann_carmichael_uncapped_3_7_carrier_drift_20261211.md). If \(79,6199,4903,457\) are absent from \(D\), then for every \(k,h\ge0\)
\[
 A(2^h m)\ge \lceil c_j A(m)\rceil,\qquad
 (c_0,c_1,c_2,c_3,c_4)=(2/3,4/5,8/9,16/17,32/33).
\]
There is no restriction on the powers of \(13,19,43,1033\) dividing \(D\), and \(173\) need not be omitted. This differs from the [single-donor classification](riemann_carmichael_43_row_single_donor_classification_20261211.md), which keeps \(13,19\) absent. The usual actual small Fermat towers still show sharpness for \(j=2,3,4\). This is multiplicity retention, not Carmichael's conjecture.

## Two terminal rows into 19 repair different grades

Release all powers of \(3,7,43,1033,13,19\) from the odd inverse. These are absorbers, with all odd predecessor factors supported on the same bank. Remove simple copies of the four omitted terminal primes, and simple copies of any of the four higher Fermats; keep higher powers of a Fermat in the fixed base. The terminal primes are justified by their literal factorizations:
\[
 79-1=2\cdot3\cdot13,\quad
 6199-1=2\cdot3\cdot1033,\quad
 4903-1=2\cdot3\cdot43\cdot19,\quad
 457-1=8\cdot3\cdot19 .
\]
Without the last row the same graph gives \(2/3,4/5,8/9,12/13,12/13\). Replacing \(457\) by \(229=1+4\cdot3\cdot19\) gives \(2/3,4/5,8/9,16/17,29/30\). Thus it is not just the extra availability of a second terminal into 19: the grade of that row matters.

For comparison one can drop the unnecessary \(173\) from the earlier full 43-level bank by using only \(1033\) as the terminal into 43, when \(13,19,1033\) are absent; the sharp five factors all hold. The new bank goes further and allows all three of those terminal-era primes to carry arbitrary exponent.

## Exact normalization and finite check

After fixing a base, compare the odd exponent residual vector in the absorber coordinates. A chosen item spends the odd predecessor exponents of its \(p-1\). For a positive leftover in any coordinate one must choose that absorber and give it exponent one plus the leftover; with zero leftover, a chosen absorber is simple and an unchosen absorber is absent. Each such choice is reconstructed uniquely and the exponent has no effect on its dyadic grade. Unseen primes outside the bank remain in the base, so this partitions the actual fibers, not an artificial enlarged universe. A base can have a Fermat fixed at exponent at least two; then its simple switch is off. Every omitted prefix Fermat is free in every base. Beyond the largest possible incoming debit on each coordinate only the positivity of that residual matters, so the finite representatives saturated one above that debit are exhaustive.

For relative odd grade counts \(a_g\), the actual full count at grade \(g\) is \(a_g+\sum_{i\le g}a_i\), from the two options at exact grade and one dyadic padding option for any lower grade. Thus comparing every current count to the previous maximum gives the uniform bound for all shifts at once, and summing over the fixed bases gives the global inequality with the integer ceiling. The exact replay below enumerates absorber/terminal selections once per residual and then convolves the sixteen Fermat masks. It verifies primality and all predecessor factorizations as well as the four distinct retention rows.

~~~js
const FER=[5,17,257,65537];
const gcd=(x,y)=>y?gcd(y,x%y):x;
const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;};
function audit(abs,ex){
 const items=[...abs,...ex],pr=abs.map(z=>z[0]),n=pr.length;
 const maskOf=[];
 for(let m=0;m<16;m++){let j=0;while(j<4&&(m&(1<<j)))j++;let plus=[0];for(let i=0;i<4;i++)if(m&(1<<i))plus.push(...plus.map(g=>g+(2<<i)));maskOf.push([j,plus]);}
 const cap=Array(n).fill(1);let top=0;
 for(let [p,g,row] of items){
  if(!prime(p)||p-1!==(2**g)*row.reduce((a,v,i)=>a*pr[i]**v,1))throw Error("item "+p);
  top+=g;for(let i=0;i<n;i++)cap[i]+=row[i];
 }
 const sel=[];
 for(let f=0;f<1<<items.length;f++){
  const d=Array(n).fill(0);let g=0;
  for(let i=0;i<items.length;i++)if(f>>i&1){g+=items[i][1];for(let k=0;k<n;k++)d[k]+=items[i][2][k];}
  sel.push([f,g,d]);
 }
 const best=Array.from({length:5},()=>[1,1]);
 const a=Array(n).fill(0);
 function go(i){
  if(i<n){for(a[i]=0;a[i]<=cap[i];a[i]++)go(i+1);return;}
  const poly=new Uint16Array(top+1);
  outer:for(let [f,g,d] of sel){
    for(let j=0;j<n;j++)if(d[j]>a[j]||(d[j]<a[j]&&!(f>>j&1)))continue outer;
    poly[g]++;
  }
  for(let [j,sh] of maskOf){
   let C=new Uint16Array(top+32);
   for(let g=0;g<=top;g++)if(poly[g])for(let t of sh)C[g+t]+=poly[g];
   let L=0,prev=0;
   for(let g=0;g<C.length;g++){L+=C[g];let z=L+C[g];if(z*best[j][1]<prev*best[j][0])best[j]=[z,prev];prev=Math.max(prev,z);}
  }
 }
 go(0);
 return best.map(([a,b])=>{let d=gcd(a,b);return [a/d,b/d];});
}

const A=[[3,1,[0,0,0,0,0,0]],[7,1,[1,0,0,0,0,0]],
 [43,1,[1,1,0,0,0,0]],[1033,3,[1,0,1,0,0,0]],
 [13,2,[1,0,0,0,0,0]],[19,1,[2,0,0,0,0,0]]];
const P=[[79,1,[1,0,0,0,1,0]],[6199,1,[1,0,0,1,0,0]],
 [4903,1,[1,0,1,0,0,1]]];
const S=[[2,3],[4,5],[8,9],[16,17],[32,33]];
const assert=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify(a));};
assert(audit(A,[...P,[457,3,[1,0,0,0,0,1]]]),S);
assert(audit(A,P),[[2,3],[4,5],[8,9],[12,13],[12,13]]);
assert(audit(A,[...P,[229,2,[1,0,0,0,0,1]]]),[[2,3],[4,5],[8,9],[16,17],[29,30]]);
const base=[[3,1,[0,0,0]],[7,1,[1,0,0]],[43,1,[1,1,0]]];
assert(audit(base,[[13,2,[1,0,0]],[19,1,[2,0,0]],[1033,3,[1,0,1]]]),S);
~~~
