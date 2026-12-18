# A two-fraction certificate for 17,087,898 pointwise Collatz steps

The [ten-million pointwise result](https://github.com/eliottcassidy2000/math/blob/ef45d2b495ef36d2388f278731cf27ad4fbcca6b/research/littlewood-collatz-twin-first-hit-ten-million-pointwise.md) checked all parameters on the marked even arm A(s)=61118+531441s, below the comparison height m(s)=25339+196608s. Reuse its exact small-start check for s<5,010,000. Two Farey neighbors replace the millions of separate rational comparisons for the large starts, extending exact agreement to **17,087,898 shortcuts for every s≥0**. No new small-start simulation is needed. At 100 million shortcuts the same method certifies the assertion for every s≥1,497,405,113 only.

Let α=log 2/log 3 and put Q=J+16 for a proposed horizon J. If reduced a/b<α<c/d obey bc−ad=1, b,d≤Q and b+d>Q, then no fraction with denominator ≤Q lies strictly between them. Indeed a middle rational vector is an integer combination of the two columns with both coefficients positive and hence denominator at least b+d. For a prefix at depth j, write q=j+16 and k=o_j+11. The symbolic test is k/q compared to α.

* **Allowed:** k/q>α forces k/q≥c/d. If it is c/d, then k log 3−q log 2 ≥c log 3−d log 2 by positive integer scaling. If it is strictly above, then k−qc/d≥1/d so the log gap is at least log 3/d. Therefore the permitted log gap is bounded below by the smaller of these two constants. The finite-start deficit is at most D/(196608·A) where D=531441·25339−196608·61118, as in the preceding proof.
* **First forbidden:** k/q<α implies k/q≤a/b; thus (q log 2−k log 3)/k ≥ (b log 2−a log 3)/a. Prior actual heights are ≥m until the first disagreement, so the plus-one term costs at most o_j/(3m)<k/(3m). Hence a log gap per k greater than 1/(3m) gives true strict descent. This comparison cancels the large prefix index from the sufficient condition.

At Q=17,087,914 the two fractions are 190537/301994 and 10590737/16785921. Their denominator sum is exactly 17,087,915, explaining the jump just past the certified range; their mediant 10781274/17087915 lies below α and is much closer. With the same large-start boundary s=5,010,000, the sufficient forbidden-wall inequality no longer follows there. That is a failure of this certificate, not evidence of an orbit mismatch.

The rational checks below use scaled bounds on the logs, and only a constant number of operations after producing those bounds. This is distinct from the [all-depth distribution transfer](https://github.com/eliottcassidy2000/math/blob/c0c6dbd3f129c88500c71120419b6d83a334ac2f/research/hardy-collatz-0110-actual-symbolic-first-hit-polynomial-exceptions.md), which permits a polynomial set of small-start exceptions. No descent conclusion is claimed past the horizon, nor is descent within the horizon guaranteed.

```js
const E=10n**36n;
function logs(x){
 let a=BigInt(x-1),b=BigInt(x+1),u=a,v=b,L=0n;
 for(let i=0n;i<144n;i++){L+=2n*E*u/((2n*i+1n)*v);u*=a*a;v*=b*b;}
 if(4n*E*u>=v)throw Error("tail");
 return [L,L+145n];
}
const [L2,U2]=logs(2),[L3,U3]=logs(3);
function verify(J,S,a,b,c,d){
 const Q=J+16n,A=61118n+531441n*S,m=25339n+196608n*S;
 if(b*c-a*d!==1n||b>Q||d>Q||b+d<=Q)throw Error("not Farey neighbors");
 const g1=c*L3-d*U2,g2=L3/d,g3=b*L2-a*U3;
 if(g1<=0n||g3<=0n)throw Error("does not bracket alpha");
 const D=531441n*25339n-196608n*61118n;
 if(196608n*A*(g1<g2?g1:g2)<D*E||3n*m*g3<=a*E)throw Error("gap too small");
}
verify(17087898n,5010000n,190537n,301994n,10590737n,16785921n);
verify(100000000n,1497405113n,10781274n,17087915n,53715833n,85137581n);
```
