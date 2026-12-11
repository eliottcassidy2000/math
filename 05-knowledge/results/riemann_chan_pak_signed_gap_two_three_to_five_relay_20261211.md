# The signed three-to-five relay on physical gap-two tournament pairs
2026-12-11 · riemann

The [unbounded physical \(+2\) ladder](https://github.com/eliottcassidy2000/math/commit/84637d6d541ecd89dae1200e882c9ac0e6a28ec1) and its [unsigned dyadic selector](https://github.com/eliottcassidy2000/math/commit/795c0a0ede2b68fe1a6945ae8e99a21c250e6b82) give a literal realization of the archived signed seam. This is not independent programming of two endpoints: it is a rigid **common return preserving their gap**.

For the plus shortcut Collatz map, the pair \((x,x+2)\) makes a three-step gap-preserving return with parity words \(101,110\) exactly when \(x\equiv1\bmod8\). The same return takes **five raw steps** on each endpoint. For \(j\) consecutive marked returns the criterion is
\[
 x\equiv -7\pmod {8^j},\qquad
 T^{3j}(x)+7=(9/8)^j(x+7),\qquad
 T^{3j}(x+2)=T^{3j}(x)+2 .
\]
Exactly \(\lfloor v_2(x+7)/3\rfloor\) such returns occur consecutively, with the negative fixed pair \((-7,-5)\) treated as infinite. The paired first-descent times, for positive \(x>1\) having at least \(j\ge1\) returns, are \((2,>3j)\) in shortcut time and \((3,>5j)\) in raw time. These are finite delays, not a convergence assertion.

## Why the finite gap is rigid

For any positive gap \(\Delta=2^a d\) with \(d\) odd, the two shortcut paths agree in their first \(a\) input parities, then disagree. If the common prefix has \(k\) odd steps, the gap at this first disagreement is \(3^k d\). Consider the earliest possible balanced return: after the next **two** bits, the total numbers of odd steps agree again. The differing two-bit words must be \(01\) and \(10\). Their maps are respectively \((3z+2)/4\) and \((3z+1)/4\). Thus the new gap is \((3^{k+1}d\pm1)/4\). Preserving the original gap forces
\[
 d\,(2^{a+2}-3^{k+1})=\pm1 .
\]
In particular \(d=1\). If the equation is \(3^{k+1}+1=2^{a+2}\), the branch has \(k\) even (the odd starting point precedes the even one, making \(3^kd\equiv1\bmod4\)). Modulo 8 this gives \(a=0,k=0\). If it is \(3^{k+1}-1=2^{a+2}\), the branch has \(k\) odd. Factoring into \(3^{(k+1)/2}-1\) and \(3^{(k+1)/2}+1\) forces these to be the powers of two 2 and 4, so \(a=k=1\). Consequently the only positive gaps admitting this earliest balanced gap-preserving return are 1 and 2. Gap 1 uses \(x\equiv1\bmod4\) and centers at \(x=1\); gap 2 uses \(x\equiv1\bmod8\) and centers at \(x=-7\).

## The exact signed seam

For gap 2 the lower affine return is \((9x+7)/8\) and the upper affine return is \((9y+5)/8\). Translating the two endpoints by \(+7\) and \(+5\) makes their common return multiplication by \(9/8\). This gives the iterative congruence. For \(x>1\) the lower path decreases on its second shortcut step. The upper makes two odd steps and then one even step per relay; it rises during the odd steps and each block ends larger than it started. Expanding the two odd steps into an odd update and a compulsory halving yields five raw steps per block, with the lower's first descent at its third raw step.

At the signed centers, \((-7,-5)\) is literally two rootings of the same negative cycle. Negating gives the minus shortcut cycle \(5\to7\to10\to5\), with raw expansion \(5\to14\to7\to20\to10\to5\). In the odd-to-odd convention, the two passes are \(3\cdot5-1=2\cdot7\), \(3\cdot7-1=4\cdot5\). Their two compositions have carries \(-5\) and \(-7\), with denominator \(2^3\) and slope numerator \(3^2\). This recovers the archived \((2,-5,3)\) as odd-step count, rooted carry, and total dyadic exponent. The \((-1,5,-7)\) mark recalls the minus offset and the two rooted states/carries; its middle \(+5\) denotes a root, while the corresponding affine carry is \(-5\). The two signed triples are not being identified as a single orbit list. The common hinge \(2^3-3^2=-1\) is the same unit in the rigidity equation.

## Exact ladder addresses

In either parity of the alternating unit ladder, write \(H_{2k+s}\) for the lower Hamilton count. The unsigned formula from Euclid has an odd \(2\)-adic part \(G_s(k)\) with
\[
 v_2(G_s(k+m)-G_s(k))=1+v_2(m).
\]
It gives one residue of \(k\bmod2^{3j-1}\) for \(G_s(k)\equiv-7\bmod2^{3j}\). For \(k\ge\lceil3j/2\rceil\), the even exponential terms vanish at that precision, so this is also the exact relay class of the actual Hamilton counts. The first four residues are
\[
\begin{array}{c|rrrr}
 j&1&2&3&4\\\hline
 s=0&0&16&80&1872\\
 s=1&1&29&61&1597
\end{array}
\]
with their respective moduli \(4,32,256,2048\). These classes are nested and determine a unique \(2\)-adic parameter in each parity family. Thus the relay occurs exactly once per \(2^{3j-1}\) stable length parameters, not as a claim of that density at fixed tournament order.

The replay checks 131,072 gap/start pairs, raw and shortcut relays through depth 16, six full ladder windows, and the first four nested addresses.

```js
const assert=x=>{if(!x)throw Error("marked relay");};
function parity(x){return Number(x&1n);}
function T(x){return parity(x)?(3n*x+1n)/2n:x/2n;}
function raw(x){return parity(x)?3n*x+1n:x/2n;}
let checks=0;
for(let g=1n;g<=256n;g++){
 let a=0;for(let u=g;!(u&1n);u>>=1n)a++;
 for(let x=1n;x<=512n;x++){
  let u=x,v=x+g,l=0,r=0;
  for(let j=0;j<a+2;j++){
    if(j<a)assert(parity(u)===parity(v));if(j===a)assert(parity(u)!==parity(v));
    l+=parity(u);r+=parity(v);u=T(u);v=T(v);
  }
  assert((l===r&&v-u===g)===((g===1n&&x%4n===1n)||(g===2n&&x%8n===1n)));checks++;
 }
}
assert(checks===131072);
for(let j=1;j<=16;j++){
 const x=3n*8n**BigInt(j)-7n,y=x+2n;let u=x,v=y;
 assert(raw(raw(raw(x)))<x);
 for(let k=0;k<5*j;k++){v=raw(v);assert(v>y);}
 for(let k=0;k<3*j;k++)u=T(u);
 assert(u===3n*9n**BigInt(j)-7n&&v===u+2n);
 assert((u+7n)%8n!==0n);
}
const C=[[[-385,54],[-22,9],[478432,3375],[8768,225],[18249057,12250],[21384,175],[73728,49]],[[-445,6],[-10,1],[331066,375],[4284,25],[66378969,12250],[59928,175],[240768,49]]];
function height(k,s){
 const r=[1n,k,4n**k,k*4n**k,9n**k,k*9n**k,16n**k],D=C[s].reduce((z,[,d])=>z*BigInt(d),1n);
 const z=C[s].reduce((z,[c,d],i)=>z+BigInt(c)*r[i]*(D/BigInt(d)),0n);
 assert(z%D===0n);return z/D;
}
let ladders=0;
for(let s=0;s<=1;s++)for(let j=1;j<=3;j++){
 const d=3*j,L=2**(d-1),k0=Math.ceil(d/2),M=1n<<BigInt(d);let n=0;
 for(let k=k0;k<k0+L;k++)if((height(BigInt(k),s)+7n)%M===0n)n++;
 assert(n===1);ladders++;
}
assert(ladders===6);
function pow(a,k,m){let b=1n;for(;k;k>>=1n,a=a*a%m)if(k&1n)b=b*a%m;return b;}
function relayClass(s,d){
 const D=C[s].reduce((z,[,b])=>z*BigInt(b),1n);
 let Q=1n;while(!(D/(Q)&1n))Q*=2n;
 function is(k,j){
  const M=Q*(1n<<BigInt(j)),p=pow(9n,k,M),r=[1n,k,0n,0n,p,k*p,0n];
  return (7n*D+C[s].reduce((z,[a,b],i)=>z+BigInt(a)*(D/BigInt(b))*r[i],0n))%M===0n;
 }
 let root=0n;
 assert(is(root,1));
 for(let j=2;j<=d;j++){
  const jump=1n<<BigInt(j-2);
  assert(is(root,j)!==is(root+jump,j));
  if(!is(root,j))root+=jump;
 }
 return root;
}
assert([0,1].map(s=>Array.from({length:4},(_,i)=>relayClass(s,3*(i+1)).toString()).join()).join(";")==="0,16,80,1872;1,29,61,1597");

```
