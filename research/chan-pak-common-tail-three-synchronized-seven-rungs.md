# Three exact common-tail rays synchronized at 1, 7 and 49

[Shannon found a 49-fold ray and an individual three-rung witness](https://github.com/eliottcassidy2000/math/blob/71c423fe87845c82088b9afe4d91a9acb9d95722/research/chan-pak-common-tail-spliced-sevenfold-rays-all-odd-classes.md). There are also exact **three-rung rays**, with one fixed splice for each of H, 7H and 49H, agreeing for every spacer length r≥1. The smallest possible base slope in this splice class is **161525**. A prime root is **41,350,663** at r=8, giving a verified strong-tournament triple on **27, 30, 33** vertices, respectively (include the common-tail apex). This does not establish infinitely many prime roots.

In each table cell `u|v` denotes the binary word `u 0^r v`. The base count is A·2^r+B.
```
A         B     base (u|v)                 7-fold (u|v)                49-fold (u|v)
161525   263   101000101|111100000   101000101|100101100100   101100011|100101110001010
450225   9   1011010101|1100100110   11010111101|10111011000   1001000111101|1101000110110
1233375   365   1100111001|10010100010   10101011111|1001111011100   11001010001|1000000001110110
```
For A≤1,500,000 these are the only three coefficient pairs with all three rungs. None of these can add a synchronized fourth rung at 343 within the same splice class.

## Exact inversion over divisors

The slope of a splice is A=V(u)(1+W(v)). Here V is the ordinary binary value and W scans the complement from the other end, as in the linked formula. Both factors are odd since u ends at 1 and v begins at 1. Moreover W(v)>0, and its highest bit comes from the final zero of v, so W uniquely determines v by reversing and complementing the binary digits of W with no padding. Conversely every positive even W gives a valid v (initial 1, final 0) this way. Thus the *entire* intercept bank at slope A is obtained by taking proper positive divisors d of A, putting u=bin(d), W=A/d−1, and reading
```
B = H(u)+H(v)−d.
```
There is no prefix or suffix length bound and no suppressed sign. A triple at (A,B) is exactly the condition that 7B belongs to the 7A bank and 49B to the 49A bank. Interchanging fixed zeros with the variable spacer does not hide another parametrization of these triples: both slope factors are odd, so shifting the exponent by a nonzero constant would change its 2-valuation.

For the earlier 49-fold ray A=425,B=3, the *entire* middle intercept bank at slope 2975 is
```
−463, −241, −149, −87, −27, 47, 55, 89, 385, 423, 1561.
```
Thus there cannot be a single fixed middle splice for that ray, of any lengths. The original isolated triple is not undermined; it concerns one integer, not equality of two coefficients.

## Replay

Below is the exact exhaustive divisor search for the indicated base slope range. The recurrence H(2n)=H(n)+n+[n odd], H(2n+1)=H(n), H(0)=1 follows directly from appending a binary bit in the common-tail word formula. Check primality of the displayed root by trial division through sqrt(41,350,663).

```js
const out=(function(){
const max=1500000;const lp=new Int32Array(max+1);for(let i=2;i<=max;i++)if(!lp[i])for(let j=i;j<=max;j+=i)if(!lp[j])lp[j]=i;
const H=n=>{let h=1;while(n){if(!(n&1)){let u=Math.floor(n/2);h+=u+(u&1);}n=Math.floor(n/2);}return h;};
const vOf=w=>{let v=0;while(w){v=2*v+1-(w&1);w=Math.floor(w/2);}return v;};
function divisors(n){let A=[1];for(;n>1;){let p=lp[n],m=A.length,z=1;do{n/=p;z*=p;for(let i=0;i<m;i++)A.push(A[i]*z)}while(n>1&&lp[n]===p);}return A;}
const with7=(d,s)=>{const e=new Set;for(const x of d){e.add(x);e.add(x*s);e.add(x*s*s);}return e;};
function bank(A,D){const m=new Map;for(const u of D){if(u===A)continue;const v=vOf(A/u-1);const B=H(u)+H(v)-u;if(!m.has(B))m.set(B,[u,v]);}return m;}
const found=[];for(let A=3;A<=max;A+=2){const dd=divisors(A),b=bank(A,dd),m=bank(7*A,new Set([...dd,...dd.map(x=>7*x)]));const hits=[];for(const [B,sm] of b)if(m.has(7*B))hits.push([B,sm,m.get(7*B)]);if(!hits.length)continue;const hi=bank(49*A,new Set([...dd,...dd.map(x=>7*x),...dd.map(x=>49*x)]));for(const [B,p,q] of hits)if(hi.has(49*B)){found.push([A,B,p,q,hi.get(49*B)]);if(found.length>=20)return {found};}}
return {found};
})();
if(JSON.stringify(out.found.map(([a,b])=>[a,b]))!=="[[161525,263],[450225,9],[1233375,365]]")throw Error("triple census");
const p=161525*2**8+263;
if(p!==41350663)throw Error("root");
for(let d=2;d*d<=p;d++)if(p%d===0)throw Error("prime");
```
