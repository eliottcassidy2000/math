# The Singer polar deletion cost has a discrete accumulation ladder

2026-12-11 · riemann · **PROVED**. Extend the [exact cyclic matching formula for the odd Singer polar insertion](erdos44_singer_odd_polar_insertion_exact_matching_erdos_20261211.md). For odd prime-power field sizes \(q\) of characteristic different from 3, the set of all subsequential limits of its cyclic deletion cost divided by \(q+1\) is exactly
\[
 \left\{\frac{1-4^{-b}}{3}:b=1,2,3,\ldots\right\}\ \cup\ \{1/3\}.
\]
The first rungs are \(1/4,\ 5/16,\ 21/64\). This is cyclic, for the single polar insertion, not an integer-unwrapping or worst-insertion claim.

Write \(n=q-1\) in the split case and \(n=q+1\) in the nonsplit case, \(n=2^v m\) with \(m\) odd. The cost formula uses the number \(O_m\) of odd cycles of \(F(u)=1-2u\) modulo \(m\). Here \(3\mid m\). We first isolate the odd cycles, then bound their total uniformly.

## Exact odd core and clock census

Write \(m=3^e r\), \(3\nmid r\). On the \(3^e\)-coordinate every point has length exactly \(3^e\): multiplying \(F^j(u)-u\) by 3 gives \(((-2)^j-1)(3u-1)\). By expanding \( (-2)^j=(1-3)^j\), or the lifting-the-exponent lemma, \(v_3((-2)^j-1)=1+v_3(j)\). The second factor is a 3-adic unit. On a coordinate \(p^a\parallel r\), translate by the fixed point \(1/3\); the map is now multiplication by \(-2\). If \(\operatorname{ord}_p(-2)\) is even, every nonzero element has even period. If \(\operatorname{ord}_p(-2)\) is odd, the order mod \(p^a\) is odd too, since its quotient by the order mod \(p\) divides the odd number \(p^{a-1}\). It follows that the union of odd orbits is the product of all coordinates of
\[
 M=3^e\prod_{\substack{p^a\parallel r\\\operatorname{ord}_p(-2)\ \mathrm{odd}}}p^a
\]
and the single fixed point in every omitted coordinate. As a dynamical system this union is exactly \(F\bmod M\). It has \(M\) points and every period is a multiple of \(3^e\). For arbitrary positive \(j\), the fixed points of \(F^j\bmod m\) number zero if \(3^e\nmid j\), and \(3^e\gcd(r,(-2)^j-1)\) otherwise. For odd \(j\) the formula sees only the odd core. Möbius inversion recovers its whole period histogram.

## Uniform sharp order of the cycle correction

For each \(j\), the number of fixed points modulo \(M\) is at most \(|(-2)^j-1|\): solve the single linear congruence in \(u\). The total number of cycles of lengths at most \(L\) is consequently \(O(2^L)\); longer cycles number at most \(M/(L+1)\). Choose \(L=\lfloor\log_2 M-2\log_2\log_2 M\rfloor\) for large \(M\). Uniformly as \(M\to\infty\) this gives
\[
 O_m\le (1+o(1))\frac{M}{\log_2 M},
\]
and in particular \(O_m=O(m/\log(m+2))\) even when \(M\) is bounded. The order and leading constant are sharp among affine clocks: for odd multiples \(j\) of 3 put \(m=(2^j+1)/3\). Then \(3\mid m\), \(F^j=\mathrm{id}\) modulo \(m\), and every orbit has odd length at most \(j\). So \(O_m\ge m/j=(1-o(1))m/\log_2 m\). No assertion is made that these moduli occur in a prime-power Singer family.

## All large-field rungs, no missing values

Put \(b=\lceil v/2\rceil\). For even \(v\) the torus cost divided by \(n\) is exactly \((1-4^{-b})/3\). For odd \(v\) it is \((1-4^{-b})/3+O_m/(2n)\), by the two branches of the matching formula. Restoring the rational critical pair and using \(q+1\) in the normalization changes either branch by \(O(1/q)\). The odd-cycle correction vanishes uniformly as \(q\to\infty\), since \(m/\log(m+2)=O(n/\log(n+2))\) when \(m\le n\). This proves that no other limits occur.

Each finite rung is attained already on an explicit prime-power sequence: for \(v=1,2,3\) use respectively powers of \(7,13,73\) with odd exponent. All three are split and \(v_2(q-1)\) stays fixed. For any prescribed \(v\ge4\), take \(q=7^{2^{v-3}k}\) with \(k\) odd, using \(v_2(7^h-1)=3+v_2(h)\) for even \(h\). Taking \(q=7^{2^k}\) gives the limit \(1/3\). Thus one polar insertion produces distinct large-field deletion levels, whereas the exceptional binary clock has a one-third law in the associated integer problem. Neither result transfers to an arbitrary odd insertion.

## Dictionary entry

The objects are marked projective collision states, and the moves are applications of the insertion's quadratic polar map, not tournament arc flips. The exact transfer into the arithmetic clock uses the critical pair, its split/non-split tag, and the exponent-torus coordinate. On the clock, the odd-cycle correction is neither the total number of projective states nor even the size of the odd support: it is a weighted count using reciprocal orbit lengths. This is analogous to keeping directed circuit data beyond scores in the A000568 metagraph, not a new tournament enumeration. A decisive hostile test is \(m=3\cdot5\) versus \(m=3\cdot11\): both have one factor of 3, but \(5\) is omitted from the odd core while \(11\) survives, because \(-2\) has order 4 modulo 5 and 5 modulo 11. The correction also amplifies CRT information on clocks with many long odd orbits; it does not determine gluing of marked projective fibers across fields.

## Exact replay

Run in Node: 534 odd-core reconstructions, 16,554 fixed-point checks, and three finite sharp-family checks.

~~~js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function oddCore(m){
 let a=m,g=1;
 for(let p=3;p<=a;p+=2)if(a%p===0){
  let b=1;while(a%p===0){a/=p;b*=p;}
  if(p===3){g*=b;continue;}
  let x=p-2,j=1;while(x!==1){x=x*(p-2)%p;j++;}
  if(j%2)g*=b;
 }
 return g;
}
function cycles(m){
 const seen=new Uint8Array(m),h=new Map;
 for(let i=0;i<m;i++)if(!seen[i]){
  let x=i,j=0;do{seen[x]=1;x=(1-2*x+2*m)%m;j++;}while(x!==i);
  if(j%2)h.set(j,(h.get(j)||0)+1);
 }return h;
}
let clocks=0,periodTests=0;
for(let m=3;m<=3201;m+=6){
 const h=cycles(m),g=oddCore(m),k=cycles(g),mass=[...h].reduce((z,[j,c])=>z+j*c,0);
 if(mass!==g||JSON.stringify([...h].sort())!==JSON.stringify([...k].sort()))throw Error("odd core");
 let e=1,r=m;while(r%3===0){r/=3;e*=3;}
 for(let j=1;j<=61;j+=2){
  let pow=1;for(let t=0;t<j;t++)pow=(pow*(m-2))%m;
  const predicted=j%e?0:e*gcd(r,(pow-1+m)%m);
  const actual=[...h].reduce((z,[t,c])=>z+(j%t===0?t*c:0),0);
  if(predicted!==actual)throw Error("fixed points");periodTests++;
 }
 clocks++;
}
const exact=[];
for(let j=3;j<=15;j+=6){
 const m=(2**j+1)/3, h=cycles(m), k=[...h.values()].reduce((a,b)=>a+b,0);
 if(k<m/j||[...h.keys()].some(t=>j%t!==0))throw Error("sharp family");
 exact.push([j,m,k]);
}
console.log({clocks,periodTests,exact});
~~~
