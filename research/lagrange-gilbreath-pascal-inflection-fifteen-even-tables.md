# Pascal inflection gives four orientations, and two carries give fifteen

**PROVED in the abstract symmetric height-table model.** Extend [Hardy's adjacent two-for-one carry](https://github.com/eliottcassidy2000/math/blob/f2f56fb16c0cd154b90c1c19477603c44deba3e7/research/hardy-gilbreath-symmetric-pascal-carry-even-six-family.md). A width \(k\) table has binary heights at proper weights and height 2 at full weight. Start from \(h(0)=0\) and \(h(w)=1\) for \(0<w<k\), the standard even-width degree-\((k-1)\) table.

- At every \(k=t^2-2\) with even \(t\ge4\), there are four more tables of degree exactly \(k-1\). Let \(j=(k-t)/2\). Set the two layers \(j,k-j\) to zero. Also set one of the reflected \(j-1\) layers and one of the reflected \(j+1\) layers to zero, independently. The four penultimate differences are \(1-E,1,1,1+E\), where \(E=(t^2-4)\binom{k}{j}/(tk)>1\).
- If additionally \(t\ge8\) and \(3\nmid t\), the two-for-one carry and this inflection carry use disjoint layers. Choosing independently whether and how to perform them gives **15 distinct tables of exact degree \(k-1\)**. The proper support polynomial of this family is \(x^{k-1}+2x^{k-4}+4x^{k-5}+8x^{k-8}\). For example this construction produces 15 at width 62.
- Whenever \(k-1\) is an odd prime power, the shift obstruction shows these degrees are minimal. No infinitude of prime-power predecessors is assumed in the fifteen-table family, and neither bound asserts that these are all the tables.

## The three-site classification

Use one side of the reflected Pascal row, on three consecutive pair types \(j-1,j,j+1\) with \(2\le j\) and \(j+1<k/2\). The removal multiplicity at each type is 1 or 2. Write \(A=\binom{k}{j-1}\), \(C=\binom{k}{j}\), \(B=\binom{k}{j+1}\). The top cancellation is \(aA+cB=bC\), with \(a,b,c\) the removal multiplicities of the left, center and right pair. Now \(AB/C^2=j(k-j)/((j+1)(k-j+1))>1/2\). If an outer multiplicity is 2, AM–GM gives a sum strictly greater than \(2C\). Even with both outer multiplicities 1 the sum exceeds \(C\). Thus only \((a,b,c)=(1,2,1)\) can work. By the adjacent binomial ratios, \(A+B=2C\) iff \((k-2j)^2=k+2\). This classifies the stated local move, not arbitrary cancellations.

At this inflection \(A=(t-2)C/t\) and \(B=(t+2)C/t\). In the signed next row the mean contribution of removing one member of an outer pair is half that pair's total. The signed mean of all removals is zero because the top cancellation holds. Flipping an outer choice changes the next coefficient by \((t+2)A/k\) or \((t-2)B/k\); these are both \(E\). The independent choices thus give the announced four coefficients.

## Composing the carries without losing another degree

Put \(J=(k-2)/3\). The adjacent carry uses pair types \(J,J+1\), with next shifts \(\pm\binom{k-1}{J-1}\) about 1. The separation \(j-J=(t-1)(t-2)/6\ge t/2\) guarantees disjoint pair types. The first \(t/2\) binomial ratios after index \(J\) are at least \(3/2\): the smallest is bounded below by \((2J+3-t/2)/(J+t/2)\), which is at least \(3/2\) for \(t\ge8\). Hence \(\binom{k}{j}/\binom{k}{J}\ge(3/2)^{t/2}>t/2\). It follows that \(E>(t^2-4)\binom{k}{J}/(2k)>\binom{k-1}{J-1}+1\): for the final inequality the coefficient of \(\binom{k}{J}\) on the left exceeds \(15/32\), while \(J/k<1/3\) and \(\binom{k}{J}>8\). Thus no combination of the two shifts can turn penultimate coefficient 1 into zero. This is how the two independent cancellations preserve the advertised exact degree.

## Exact checks

```js
const row=n=>{let a=[1n];for(let j=1;j<=n;j++)a.push(a[j-1]*BigInt(n-j+1)/BigInt(j));return a;};
const diff=(R,h)=>R.reduce((s,x,i)=>s+x*h[i]*(((R.length-1-i)&1)?-1n:1n),0n);
for(let t=4;t<=32;t+=2){
 const k=t*t-2,j=(k-t)/2,A=row(k),B=row(k-1),C=A[j],E=BigInt(t*t-4)*C/BigInt(t*k);
 const I=[[]],J=[[]];
 for(let r of [j-1,k-j+1])for(let s of [j+1,k-j-1])I.push([j,k-j,r,s]);
 const K=(k-2)/3;
 if(t>=8&&t%3)for(let r of [K+1,k-K-1])J.push([K,k-K,r]);
 const U=new Set(),V=[];
 for(let x of I)for(let y of J){
  const Z=new Set(x.concat(y));if(Z.size!==x.length+y.length)throw Error("not independent");
  const h=Array(k+1).fill(1n);h[0]=0n;h[k]=2n;for(let r of Z)h[r]=0n;
  const u=diff(A,h),v=diff(B,h);if(u!==0n||v===0n)throw Error([t,x,y,String(u),String(v)]);
  U.add(h.join(""));if(!y.length&&x.length)V.push(v);
 }
 if(U.size!==I.length*J.length||V.sort((a,b)=>a<b?-1:a>b?1:0).join()!==[1n-E,1n,1n,1n+E].join())throw Error("spectrum");
}
```
