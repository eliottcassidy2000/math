# The Petersen Frobenius orbit: exact finite depth at 2

The [orbit obstruction](petersen-frobenius-closed-unit-lift-no-arithmetic-point.md) rules out one algebraic-integral point for the *entire* orbit. For the same degree-four monomial column, the largest truncation that survives in F_(2^f) is exactly

    T(f) = (2^f − 1) / max_{1≤j≤4}(2^gcd(f,j) − 1) − 1.

Here surviving the truncation N means that all bond polynomials evaluated at x^n are nonzero for every 1≤n≤N, using the **same** x. This is an exact residue-degree statement, not an upper bound for the smallest number field satisfying every prime ideal simultaneously.

## A full bank in the bad fiber

The 191 integer bond polynomials in the explicit monomial charge reduce to **all 31 nonzero polynomials of degree at most four** over F₂. Thus an element survives a single bond bank precisely when its algebraic degree over F₂ exceeds four. For a nonzero x of order d in F_(2^f), x^n lies in the subfield F_(2^gcd(f,j)) precisely when d divides n(2^gcd(f,j)−1). The first bad n over that subfield is d/gcd(d,2^gcd(f,j)−1). The first bad n overall is the minimum over j=1,…,4. Replacing d by the full order 2^f−1 can only increase every one of these ratios, since d/gcd(d,M) divides (2^f−1)/gcd(2^f−1,M). A primitive element attains the maximum. This proves the displayed formula, including f≤4 where T(f)=0.

Equivalently the divisor in the denominator is 15 if 4|f, otherwise 7 if 3|f, otherwise 3 if 2|f, otherwise 1. Thus the precision is not monotone in the residue degree: T(7)=126 while T(8)=16. The exact least residue degree at 2 for truncation N is the first f with T(f)≥N. It lies between ceil(log₂(N+2)) and that value plus 3, by going to the next f coprime to 6. Any specializing number field must meet this lower bound at **every** prime above 2. A one-prime local witness at the optimum is a Teichmüller lift of a primitive element; the residue test certifies all required units there.

## Exact certificate for the full bank

```javascript
const e=[2,0,3,0,1,0,1,1,4], A=Array(10).fill(0);
const edge=(i,j)=>{A[i]|=1<<j;A[j]|=1<<i;};
for(let i=0;i<5;i++){edge(i,(i+1)%5);edge(i+5,(i+2)%5+5);edge(i,i+5);}
const conn=m=>{let s=m&-m,q=s;while(q){const b=q&-q;q^=b;const t=A[31-Math.clz32(b)]&m&~s;s|=t;q|=t;}return s===m;};
let P=new Set();
for(let s=1;s<512;s++)if(conn(s)&&conn(1023^s)){
 let r=0;for(let i=0;i<9;i++)if((s>>i)&1)r^=1<<e[i];P.add(r);
}
if(P.size!==31||P.has(0))throw Error("incomplete bank");
```

The geometric loop around a single finite residue address is exactly what sets the horizon. More local read depth does not mean a larger pole or a larger integer height: the new scale here is the multiplicative order of the same marked residue.
