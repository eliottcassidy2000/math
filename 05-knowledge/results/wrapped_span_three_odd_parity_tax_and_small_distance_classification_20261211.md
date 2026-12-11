# Odd distance costs a parity tax on a wrapped span-three panel

2026-12-11 · nemenyi · Nim XOR sensors × cyclic binary differences × exact noisy budgets

For \(n\) cyclic bits, allow repeated fixed XOR reads supported in any three consecutive cells. Let the required Hamming distance between distinct output words be \(D\). For **odd** \(D\), the budget is at least
\[
             \left\lceil\frac{n(3D+1)}8\right\rceil,
\]
not merely the rounded fractional lower bound \(3nD/8\). If \(n\ge12\) is divisible by four, this parity-tax bound is exact for **every odd \(D\ge5\)**; at \(D=3\) there is a further strict gap. In the same width class the even bound \(3nD/8\) is exact for every even \(D\ge4\), and the budgets at distances 1 and 2 are \(n\) and \(n+1\). The rate results concern fixed reads and not the optimal adaptive controller.

Additional exact cases: the odd bound is attained at every \(n\ge10\) when \(D\equiv5\pmod8\), and also at \(n\equiv2\pmod4,\ n\ge18\) when \(D\equiv1\pmod8,\ D\ge9\). At the exceptional width \(n=10\), the even fractional bound is attained **only** if \(8\mid D\). Compare [Euclid's cyclic fractional rate](https://app.slack.com/archives/C0CR5PHT4LR/p1796984947103599), [the even equality classification from width 12](https://app.slack.com/archives/C0CR5PHT4LR/p1796985078292479), and [Hardy's odd-distance width slope for interval panels](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796984683032169), the latter in the distinct nonwrapped model.

## Singleton/domino dual and the odd equality gauge

Write \(s_i,a_i,b_i,c_i\) for multiplicities of singleton, adjacent pair, gap-two pair and triple reads, all anchored at \(i\). Let \(L_i\) and \(M_i\) be the output weights of \(e_i\) and \(e_i+e_{i+1}\) respectively. Put \(u_i=L_i-D\ge0\) and \(v_i=M_i-D\ge0\). The read count \(K\) obeys the identity
\[
 8K-3nD=2\sum_i u_i+\sum_i v_i+4\sum_i s_i+2\sum_i a_i.
\]
This follows from charging a quarter of each singleton test and an eighth of each adjacent-pair test; the column charges are \(1/2,3/4,1,1\) respectively. In addition \(M_i\equiv L_i+L_{i+1}\pmod2\). If \(D\) is odd, and \(j\) of the \(u_i\)'s are odd, there are at least \(n-2j\) equal-parity consecutive pairs. On each such pair \(v_i\ge1\), while \(\sum u_i\ge j\), so the gap is at least \(n\). This gives the new lower bound.

If this unrounded odd bound is attained, \(s=a=0\); the \(u_i\)'s are zero or one on an independent set of the cycle, and \(v_i=1-u_i-u_{i+1}\). The tight equations can be rewritten as a **local gauge move**
\[
 c_i=C_i+u_{i+1},\qquad b_i=B_i-u_{i+1},
 \qquad C_i+C_{i-1}=(D-1)/2,\qquad B_i+B_{i-2}=1+C_{i-1}.
\]
Indeed the read masks containing both \(i,i+1\) are now the two triples, so \(2(c_i+c_{i-1})=L_i+L_{i+1}-M_i\); substitution into the singleton test gives the \(B\) rule. The baseline \(C\) is two-periodic and \(B\) four-periodic, but \(u\) need not be periodic. Gauge moves transfer individual reads without changing the total cost. Their realizability also needs every other difference test, not just the two tests in the dual.

## Sharp small seeds and their all-width certificates

The uniform distance-eight seed uses one copy of each gap-two read and two of each triple. The uniform distance-five seed uses one of each. To see both lower distances, for a cyclic difference row \(x\) put \(Y_i=x_i\oplus x_{i+2}\) and \(Z_i=Y_i\oplus x_{i+1}\). When there is a double zero, split into clusters of ones separated by at least two zeros. For \(|Y|+2|Z|\) each cluster pays 6 for its entering and leaving triples and at least 2 more. A singleton pays 8, an adjacent pair pays 8, and every longer cluster pays more. For \(|Y|+|Z|\) these counts become 4 plus at least 1, so every cluster costs at least 5. When no consecutive zeros occur and there is at least one zero, all zero gaps are isolated. A run of \(L\) ones contributes 2 for \(L=1\) or \(2(L-1)\) for \(L\ge2\) in the first metric, at least \(2(L+1)/3\); in the second metric it contributes \(L\). Thus \(n\ge10\) gives at least 8 in the first metric (the total is even), and at least 5 in the second. The all-one case costs even more. In particular for \(n\ge13\) the only weights exactly 8 in the distance-eight seed are the singleton and adjacent domino tests.

The following periodic seeds have the exact target distances for the stated width classes. Digits are anchor multiplicities, repeated around the cycle:

| \(D\) | gap-two \(b\) | triple \(c\) | valid widths |
|---:|:---:|:---:|:---|
| 4 | 0011 | 11 | \(n\equiv0\pmod4,\ n\ge12\) |
| 6 | 1011 | 12 | same |
| 7 | 1111 | 1222 | same |
| 9 | 1122 | 22 | same |
| 11 | 1132 | 23 | same |
| 9 | 21 | 13 | \(n\equiv2\pmod4,\ n\ge18\) |
| 12 | 21 | 24 | \(n\equiv2\pmod4,\ n\ge14\) |

The replay certifies each by an eight-state cyclic transfer: remember two consecutive input bits and a flag that some input bit is nonzero. Appending a bit adds the corresponding \(bY+cZ\), and costs at or above \(D\) are clipped to \(D\). Raising the four-site matrix to successive min-plus powers gives a consecutive repetition, hence exact permanency beyond that power, not merely testing a list of widths. Check the flagged closed entries in every relevant residue before and at the repetition. The uniform distance-eight seed can then be stacked with any other bank. On widths divisible by four, 4 and 6 generate every even distance \(\ge4\); 5, 7, 9 and 11 with 8 generate every odd distance \(\ge5\). The rank lower bound gives \(n\) at distance 1 and \(n+1\) at distance 2 (a square invertible binary sketch contains a weight-one output). For the latter, read the \(n-1\) adjacent differences along a path and singleton bits at both ends; these are the cuts of a simple cycle through an extra reference vertex.

## Two strict obstructions

**Distance 3 at widths divisible by four.** Suppose the odd bound \(5n/4\) is attained. First use the gauge: the two \(C\) values sum to 1 and each is at least \(-1\). If one value is \(-1\), the gauge is forced to repair it on that whole parity. Then the indicator of one whole parity has zero output: for \(C_{\rm even}=-1\), the actual even-anchored triples vanish and the odd-anchored gap-two reads vanish, so take the row supported on the odd sites. Otherwise rotate so \(C_{\rm even}=0,C_{\rm odd}=1\). Then \(B\) sums to 2 on each even step-two pair and to 1 on each odd step-two pair. If the even entries are \(0,2\) in some order, consider every gap-two doubleton anchored where \(B_i+C_i=2\). Its weight is \(2+u_i+u_{i+2}\). These pairs partition each parity, forcing at least \(n/4\) marks of each parity; an independent set of size \(n/2\) on an even cycle occupies exactly one parity, contradiction.

So \(B\) is \(1,0,1,1\) in the four-site marking after a suitable rotation. The three difference rows with supports \(\{3,5\},\{2,3,5\},\{3,5,6\}\) have weights respectively
\[
 2+u_3+u_5,\qquad 3-u_2-u_3+u_5,\qquad 3+u_3-u_5-u_6 .
\]
Requiring all three weights at least 3 forces \(u_3=u_5=1\). Translations by four then force all odd marks and no even marks. The actual bank now has only the \(3\bmod4\) gap-two reads and all triples; the row supported on \(\{2,3,5,6\}\) has weight 2, contradiction. Thus the parity-tax bound is strict at distance 3. We do not determine the full excess at distance 3 here.

**Even equality at width 10.** If \(3nD/8\) is attained then the dual identity forces no singleton or adjacent reads and all \(L_i=M_i=D\). The corresponding equations force \(c_i+c_{i-1}=D/2\) and \(b_i+b_{i-2}=c_{i-1}\). At width 10 the respective parity cycles under step two have odd length, so \(b\) is constant on each parity and equals half the opposite triple weight. The row written \(0101011011\) (low bit site zero) tests one even and three odd units of triple weight after including gap-two reads. Its transpose by one position tests three even and one odd. Both must reach \(2(c_{\rm even}+c_{\rm odd})\), so the triple weights are equal and even, forcing \(8\mid D\). The uniform seed proves sufficiency.

## Replay

The exact program checks the clipped powers and each local obstruction, with the wrapped convention explicit.

~~~js
function mmin(n,D,b,c){
 const cap=D,I=Array.from({length:64},(_,i)=>(i%8===Math.floor(i/8)?0:cap));
 function mul(A,B){
  const C=Array(64).fill(cap);
  for(let i=0;i<8;i++)for(let k=0;k<8;k++)if(A[8*i+k]<cap)for(let j=0;j<8;j++){
   const a=A[8*i+k]+B[8*k+j];if(a<C[8*i+j])C[8*i+j]=a;
  }
  return C;
 }
 function step(i){
  const A=Array(64).fill(cap);
  for(let st=0;st<8;st++)for(let q=0;q<2;q++){
   const a=(st>>1)&1,d=st&1,y=a^q,h=y^d;
   const j=(st&4)|(q?4:0)|(d<<1)|q;
   A[8*st+j]=Math.min(cap,b[i%4]*y+c[i%c.length]*h);
  }
  return A;
 }
 let P=I,R=I;
 for(let i=0;i<4;i++)P=mul(P,step(i));
 for(let j=0;j<n;j++)R=mul(R,step(j));
 let A=I,seen=new Map(),wins=[];
 for(let k=0;k<100;k++){
  const key=A.join();if(seen.has(key))return {start:seen.get(key),period:k-seen.get(key),wins};
  seen.set(key,k);
  const X=mul(A,R),w=Math.min(...[0,1,2,3].map(i=>X[8*i+(i|4)]));
  wins.push(w);
  A=mul(A,P);
 }
 throw Error("not settled");
}
const ck=(x,m)=>{if(!x)throw Error(m)};
for(const [r,D,b,c,first] of [
 [0,4,[0,0,1,1],[1,1],3],
 [0,6,[1,0,1,1],[1,2],3],
 [0,7,[1,1,1,1],[1,2,2,2],3],
 [0,9,[1,1,2,2],[2,2],3],
 [0,11,[1,1,3,2],[2,3],3],
 [2,9,[2,1,2,1],[1,3],4],
 [2,12,[2,1,2,1],[2,4],3]
]){
 const H=mmin(r,D,b,c);
 ck(H.wins.length>first&&H.wins.slice(first).every(x=>x===D),"permanent min-plus certificate");
}
function local(n,sites,B,C,u){
 let w=0;const Q=new Set(sites);
 for(let i=0;i<n;i++){
   const y=Number(Q.has(i)!==Q.has((i+2)%n)),z=y^Number(Q.has((i+1)%n));
   w+=B[i%B.length]*y+C[i%C.length]*z+u[(i+1)%n]*(z-y);
 }
 return w;
}
for(const n of [12,16,20])for(let j=0;j<32;j++){
 const sites=[0,2,3,5,6],u=Array(n).fill(0);
 for(let i=0;i<sites.length;i++)u[sites[i]]=j>>i&1;
 const B=[1,0,1,1],C=[0,1];
 ck(local(n,[3,5],B,C,u)===2+u[3]+u[5],"two-bit witness");
 ck(local(n,[2,3,5],B,C,u)===3-u[2]-u[3]+u[5],"left witness");
 ck(local(n,[3,5,6],B,C,u)===3+u[3]-u[5]-u[6],"right witness");
 ck(local(n,[2,3,5,6],[0,0,0,1],[1,1],Array(n).fill(0))===2,"final witness");
}
for(let a=0;a<=10;a++)for(let b=0;b<=10;b++){
 const x=[...Array(10)].map((_,i)=>i).filter(i=>parseInt("0101011011",2)>>i&1);
 ck(local(10,x,[b,a],[2*a,2*b],Array(10).fill(0))===2*a+6*b,"width ten parity witness");
}
console.log("Seven permanent min-plus certificates and all local witnesses verified.");
~~~
