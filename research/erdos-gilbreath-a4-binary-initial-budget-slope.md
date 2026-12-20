# An identity gate bends the finite A4 Euler-score budget

[Hardy's full-count frontier](https://github.com/eliottcassidy2000/math/blob/98004e04385028ac40f090326aaacbe39eb90297/research/hardy-a4-euler-full-count-exact-finite-budget-frontier.md) is a line. The corresponding **local binary** frontier is not a line, at any positive face count. Under the independent reference, its initial slope for F=2,...,20 is exactly

    18 * 3^(F-1) / (27 * 3^(F-1) + 2F - 5).

The same expression is an attained lower bound for every F>=2. Its optimality beyond 20 is not claimed. At F=1 the exact initial slope is 9/11.

## Rigorous lower bound and strict bend at every size

Use independent counts (4,0,1) of probabilities (1,3,8)/12 and local scores j=(3,-1,0). The normalized full score is their product; its variance is 1. For an observed transcript, the retained fraction R is the expected squared conditional mean. C counts expected binary queries under the same independent law. A query can split the remaining possible counts of one named face arbitrarily, with feedback and rereads. Pooled queries are excluded.

Let c_n=3/2+(n-3/2)3^(-n) for n>=0. It is the exact binary full-score cost from [Gauss](https://github.com/eliottcassidy2000/math/blob/0a806cf60c342f961e6a5d0e7852d19aae576d65/research/gauss-a4-euler-exact-binary-full-score-cost.md) and [Lagrange](https://github.com/eliottcassidy2000/math/blob/0010cc71a4f9fbc80194d9fba63cdd9fb97fc3af/research/lagrange-a4-exact-finite-binary-full-score-endpoint.md): scan for 1, then refine only if there is no 1. Ask whether the first face fixes all four. On yes, run the exact binary scan on the other faces. On no, skip the rest. For F>=2 the no branch has conditional score zero because an untouched face has mean zero. On the yes branch the squared contribution from the gate is 9. Thus R=3/4 and C=1+c_(F-1)/12. Randomize between this policy and skip to reach the same slope at lower budgets. The gain over mixing the full exact scan with skip follows from

    9 c_F - 12 - c_(F-1) = 6(F-1) 3^(-F) > 0.

At F=1 just read the identity bit, including its nonzero conditional contribution on no. That gives R=9/11 at C=1, above the chord from (0,0) to (4/3,1). So the bend is not a finite-size numerical artifact. At F>=2 the all-four branch alone retains 75% because it contains only 1/12 of the reference mass but 3/4 of the square-weighted mass. This is the distinction between a rare local mark and a full certificate.

## Exact bound for F<=20

Enumerate posterior rectangles using masks 1,2,4 for the symbols 4,0,1. Each leaf remains a product rectangle even with adaptive queries; its unnormalized probability is W/12^F, with W the product of mask weights w. Its posterior score is the product of local weighted sums jbar divided by W. This also explains why choosing the next read from the posterior masks loses no information. For query price a/b, the value below is the unnormalized optimum of R - (a/b) C multiplied by b*99^F*12^F, including the weight of reaching that rectangle from the root. At each node either stop with the squared posterior score or take one split and pay the rectangle's query charge. Uninformative queries can be omitted; sorting masks quotients out exchangeability. Randomization cannot improve the maximum at a fixed price.

At the candidate price every root value is exactly zero, not merely small. It follows that all strategies obey R<=a C/b. The gate attains equality through its budget by randomization. States grow as binomial(F+6,6), from 7 at F=1 to 230230 at F=20.

~~~js
function certificate(F,a,b) {
  const w=[0,1,3,4,8,9,11,12].map(BigInt);
  const j=[0,3,-3,0,0,3,-3,0].map(BigInt);
  const K=99n**BigInt(F), memo=new Map();
  function V(s){
    const key=s.join("");
    if(memo.has(key))return memo.get(key);
    let best=b*s.reduce((v,x)=>v*(99n*j[x]*j[x]/w[x]),1n);
    const charge=a*K*s.reduce((v,x)=>v*w[x],1n);
    for(let i=0;i<F;i++){
      const x=s[i]; if(x===s[i-1])continue;
      for(let u=(x-1)&x;u>(x^u);u=(u-1)&x){
        const z=V(s.toSpliced(i,1,u).sort())+V(s.toSpliced(i,1,x^u).sort())-charge;
        if(z>best)best=z;
      }
    }
    memo.set(key,best);return best;
  }
  return [V(Array(F).fill(7)),memo.size];
}
for (let F=1; F<=20; F++) {
  const n=BigInt(F), t=3n**(n-1n);
  const [a,b]=F===1 ? [9n,11n] : [9n*t,(27n*t+2n*n-5n)/2n];
  const [value,states]=certificate(F,a,b);
  if(value!==0n)throw Error(String(F));
  console.log(F,states);
}
~~~

The budget and variance here are both for the independent reference. The result does not identify the entire binary frontier, the orientable-surface cost frontier, a pooled-query optimum, or actual prime behavior.
