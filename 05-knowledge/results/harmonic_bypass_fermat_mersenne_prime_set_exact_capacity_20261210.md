# Bypass capacity across small, Fermat and Mersenne prime sets

December 10, 2026. Extend the [reciprocal-bypass classification](harmonic_bypass_sunit_extremizer_rigidity_and_sign_stable_budget_20261210.md) past \(\mathbb Z[1/30]\). For a set of inverted rational primes \(S\), consider the largest number of nonsign two-path blocks \(\{1,a\}\), \(a\ne -1\), in a unit-faithful bypass chain, up to block scaling and reordering. The rightmost columns impose at least one sign pair \(\{1,-1\}\), equivalent to allowing arbitrarily many. Numbers in parentheses count extremal normalized block multisets.

| Inverted primes | S-unit states | Sign-invariant S-unit states | No sign required | Sign pair required |
|---|---:|---:|---:|---:|
| 2,3,5 | 99 | 32 | 7 (1) | 3 (8) |
| 2,3,5,7 | 375 | 96 | 8 (4) | 4 (33) |
| 2,3,5,7,11 | 1137 | 216 | 9 (2) | 5 (91) |
| 2 and the five known Fermat primes | 387 | 88 | 8 (2) | 3 (16) |
| 2 and the six listed Mersenne primes \(3,7,31,127,8191,131071\) | 267 | 40 | 7 (1) | 3 (4) |

The last two rows give different capacities at the same size of inverted prime set. In fact the Fermat set has **more** S-unit states than \(\{2,3,5,7\}\), but *less* room for sign-stable multiplication. The size of the pool alone does not govern the capacity.

## Extremizers and a primitive-divisor explanation

Normalize every binary ratio to \(|a|>1\) by inverting it if necessary and rescaling its block. In the four extra rows, the unsigned maximizing multisets \((\text{ratios};\ b)\) are as follows. A superscript in parentheses represents repeated blocks, not exponentiation.

* \(S=\{2,3,5,7\}\): each has \((-2)^{(6)}\), and the remaining ratios and bypass are \((-5/2,-5/2;-20)\), \((14/5,35/8;28)\), \((5/4,5/4;10)\), or \((7/2,7/2;28)\).
* \(S=\{2,3,5,7,11\}\): \(((-2)^{(8)},121/16;-44)\) or \(((-2)^{(7)},-55/8,11/5;-44)\).
* Fermat set: \((2^{(8)};-16)\) or \(((-3/2)^{(7)},-24;-81/4)\).
* Mersenne set: \((4^{(7)};128)\), unique.

The Mersenne maximizer has witnesses \(P/b=2^e\) for \(e=-7,-5,-3,-1,1,3,5,7\). This is a genuine centered arithmetic progression of exponents. By the [primitive-divisor theorem for powers](https://www.ams.org/journals/tran/2001-353-11/S0002-9947-01-02898-3/) (the Bang–Zsigmondy case \(2^n-1\)), the only nonzero exponent magnitudes for which \(1-2^e\) is an \(S\)-unit here are \(1,2,3,5,6,7,13,17\). The absolute exponents \(1,2,3,5,7,13,17\) are supplied by 1 or the actual prime orders; \(6\) is the exceptional \(2^6-1=63\). Every other exponent has a primitive prime divisor with order not represented among the inverted primes. Thus the longest progression of step two is exactly the displayed centered progression. If a sign pair has to act on that rail as well, \(1+2^e\) must also be an \(S\)-unit. Applying the same theorem at \(2|e|\) leaves only \(|e|=1,3\) on this rail; its maximum drops from seven to three.

For the first Fermat maximizer the addresses are \(-2^e\) with \(-4\le e\le4\), requiring \(1+2^e\) to be a unit. The eligible magnitudes are \(0,1,2,3,4,8,16\): the powers of two give the five known Fermat primes, \(0\) gives 2, and \(3\) gives the exceptional \(2^3+1=9\). To exclude all others apply the primitive-divisor theorem to \(2^{2|e|}-1\). Any primitive divisor there divides \(2^{|e|}+1\), and its order \(2|e|\) must be among the orders of the inverted odd primes. This proves why a consecutive doubling rail stops at eight blocks. The recurrence, rather than the primitive-divisor theorem alone, rules out all alternative mixed ratios beyond the respective global maxima.

## Exact replay

Use the [four complete datasets of von Känel and Matschke](https://bmatschke.github.io/solving-classical-diophantine-equations/#data-for-s-unit-equations) (including the two special prime sets, their Table 3). Parse the pair \(a,b\) from each line starting with the radical and colon. The four inputs have 63, 190, 65 and 45 rows, respectively; the 17-row input from the preceding note gives the first row of our table. The bound is certified by exhausting finite sets, not by capping prime exponents. A normalized branch with current permissible reciprocal bypasses \(D\) can add a ratio \(a\) precisely by keeping \(D\cap a^{-1}D\). The initial \(D\) is \(E\) or \(E\cap(-E)\), respectively. In each test the first empty depth is the maximum plus one. Ratio indexing is nondecreasing so no permutation overcounts.

    const solve = (t)=>{
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const key=(a,b)=>{if(b<0n){a=-a;b=-b;}let d=gcd(a,b);return a/d+"/"+b/d;};
const E=[...new Set(t.flatMap(([a,b])=>{a=BigInt(a);b=BigInt(b);const c=a+b;return [[a,c],[b,c],[c,a],[c,b],[-a,b],[-b,a]].map(([n,d])=>key(n,d));}))].sort();
const D=E.map(x=>x.split("/").map(BigInt));const M=new Map(E.map((e,i)=>[e,i]));const A=D.flatMap(([a,b],i)=>(a<0n?-a:a)>b?[i]:[]), B=A.map(i=>{const [a,b]=D[i];return Int16Array.from(D.map(([x,y])=>M.get(key(a*x,b*y))??-1));});
return [false,true].map(sign=>{
const S=D.flatMap(([x,y],i)=>!sign||M.has(key(-x,y))?[i]:[]), counts=[],P=[],res=[];let max=-1;
const bit=E.map((_,i)=>1n<<BigInt(i));const flag=S.reduce((z,i)=>z|bit[i],0n);
function dfs(lo,S,mask){const d=P.length;counts[d]=(counts[d]??0)+1;if(d>=max){if(d>max){max=d;res.length=0;}res.push([P.map(i=>E[A[i]]),S.map(i=>E[i])]);}
for(let j=lo;j<A.length;j++){const row=B[j],T=[];let n=0n;for(const i of S){const k=row[i];if(k>=0&&(mask&bit[k])){T.push(i);n|=bit[i];}}if(T.length){P.push(j);dfs(j,T,n);P.pop();}}
}dfs(0,S,flag);return {size:E.length,start:S.length,counts,max,res};
});};
    // triples is an array of string pairs, from the complete primary-source file.
    console.log(solve(triples));

As cross-checks, unsigned feasible multiset counts from depth zero through the last nonempty depth, in order of the four extra rows, are
\[
 [1,187,9107,22901,7803,1119,117,25,4],\quad
 [1,568,80307,305527,108014,15112,1318,169,23,2],\\
 [1,193,2916,1386,246,42,13,6,2],\quad
 [1,127,716,79,10,5,1,1].
\]
These are exact localization statements about this fixed graph family. They give neither a new Fermat-prime exclusion nor a claim about the degree-57 Moore graph.
