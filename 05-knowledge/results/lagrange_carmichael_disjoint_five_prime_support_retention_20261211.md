# A disjoint-chart proof for five-prime odd supports in inverse-totient retention

2026-12-11 · Lagrange

Let \(A(m)=|\varphi^{-1}(m)|\), and for odd \(D\) let \(j\) be the length of the initially absent prefix of \(5,17,257,65537\). For every \(D\) with at most **five distinct prime factors**, and all \(k,h\ge0\),
\[
 A(2^{k+h}D)\ \ge\ \big\lceil c_j A(2^kD)\big\rceil,\qquad
 c_j=\frac{2^{j+1}}{2^{j+1}+1}.
\]
There is no bound on the exponents in \(D\). This is an independent proof of [Hadamard's concurrent five-support theorem](https://github.com/eliottcassidy2000/math/commit/fc5cee60ed672aea943c49771d60fdb5c83420f4). It needs no effective omission test by valuations: it chooses charts by absence alone. The same support-only certificates leave an undecided set of relative density below **\(6\cdot10^{-8}\)** among odd \(D\). Neither claim answers Carmichael's conjecture.

## 1. Absence of either 3 or 7 already suffices

If \(3\nmid D\), every odd preimage contains at most one factor 3, and the optional simple 3 is completely free: it costs only grade one, since \(\varphi(3)=2\). In each exterior base the odd-root grade polynomial is \((1+t)\) times the free simple Fermat factors. Those factors have shifts \(2,4,8,16\); any higher power of an available Fermat kept in the base turns off its simple switch. The free mask still contains the first \(j\) switches. Hence the occupied grades are disjoint blocks of length at least \(L=2^{j+1}\) with unit coefficients (one may group into consecutive length-\(L\) packets). The full count at grade \(g\) is the cumulative coefficient sum through \(g\) plus the coefficient at \(g\). It increases inside a block, and dropping off a block costs at most one with cumulative sum at least \(L\). The ratio is at least \(L/(L+1)\). Exterior bases shift the grade by a constant and summing them preserves the bound.

If \(7\nmid D\), use 3 as absorber and make 7 a simple terminal with predecessor debit one at 3, since \(7-1=2\cdot3\). Release both from an exterior base. For residual 3-exponent \(a=0,1,\ge2\), the three grade polynomials are respectively
\[
                  1+t,\qquad 2t+t^2,\qquad t+t^2 .
\]
The same free Fermat mask multiplies these polynomials. In the middle case a block's coefficients are \(2,1,2,1,\ldots,2,1\). The full count at a coefficient 2 and at its following 1 is equal, and then rises at the next pair. Falling off a block again costs at most one, now against total mass at least \(L\). The same ratio follows. This is a one-absorber, one-terminal chart, valid at arbitrary valuations of every prime other than the excluded 7.

## 2. A fourth disjoint bank

The [earlier disjoint-chart theorem](https://github.com/eliottcassidy2000/math/commit/d7918e62d1cb52a87a802cde05f334a43cacd35b) has three pairwise disjoint omission banks
\[
 \{13,19,37\},\quad \{79,6199,4903,457\},\quad\{157,24793,127\}.
\]
A new fourth is \(\{29,43,337\}\) with absorbers \(3,7\). In fact the following replacements for the last terminal also work:
\[
 \{29,43,p\},\qquad p\in\{337,883,3529,7057\}.
\]
The literal predecessor factorizations are \(29-1=4\cdot7\), \(43-1=2\cdot3\cdot7\), and
\[
 337-1=16\cdot3\cdot7,\quad
 883-1=2\cdot3^2\cdot7^2,\quad
 3529-1=8\cdot3^2\cdot7^2,\quad
 7057-1=16\cdot3^2\cdot7^2.
\]

The replay below uses the established absorber normalization. After an exterior base is fixed, a subset of released items spends its predecessor debits in each odd coordinate. A positive leftover forces the corresponding absorber with exponent one more than the leftover, while zero leftover permits it simple or absent according to the selected subset. This is a bijection, with grade given by the selected items. Residual coordinates beyond the total possible debit have fixed admissibility rules, so checking one saturated representative covers all larger valuations. Convolving each odd grade polynomial with the Fermat mask and comparing the cumulative-plus-current count with its previous maximum verifies every upward dyadic shift. The replay checks all sixteen masks, not only the all-free mask.

By Section 1, a support missed by the combined certificates contains both 3 and 7. These two primes belong to none of the four disjoint omission banks. Hitting every bank costs at least four additional primes, so no support of size at most five is missed.

## 3. The remaining support density

The previously tested 20 banks involve neither 3 nor 7 nor any new prime in the Section 2 replacement family. Let \(P_{\rm old}\) be the exact CRT probability of hitting all 20, as in the earlier replay. The new four banks are all hit exactly when 29 or 43 is present, or when both are absent and all four replacement primes are present. With \(T=337\cdot883\cdot3529\cdot7057\), the relative density of the set left undecided by the listed charts is therefore
\[
 P_{\rm old}\cdot\frac1{21}\cdot\frac{71T+1176}{29\cdot43\cdot T}
 = 0.0000000573531752977\ldots < 6\cdot10^{-8}.
\]
CRT independence justifies all three factors, since their prime sets are disjoint. This is the density of an explicit finite prime-support condition, not a prediction of actual failures. The integer below uses the numerator and denominator emitted by the [earlier standalone replay](../../04-computation/hadamard_carmichael_disjoint_dyadic_retention_20261211.js).

```js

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


const S=[[2,3],[4,5],[8,9],[16,17],[32,33]];
function check(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify(a));}
check(audit([[3,1,[0]]],[[7,1,[1]]]),S);
const A=[[3,1,[0,0]],[7,1,[1,0]]], base=[[29,2,[0,1]],[43,1,[1,1]]];
const replacements=[[337,4,[1,1]],[883,1,[2,2]],[3529,3,[2,2]],[7057,4,[2,2]]];
for(const t of replacements)check(audit(A,[...base,t]),S);
const four=[[13,19,37],[79,6199,4903,457],[157,24793,127],[29,43,337]];
if(new Set(four.flat()).size!==13||four.flat().some(p=>p===3||p===7))throw Error("disjoint");
const oldNum=15730982202372175514517226761144331124284525n;
const oldDen=743654093793429147652709415557450469419974294453n;
const T=replacements.reduce((a,t)=>a*BigInt(t[0]),1n);
const num=oldNum*(71n*T+1176n), den=oldDen*21n*29n*43n*T;
if(num*10n**9n>=60n*den)throw Error("density");
```
