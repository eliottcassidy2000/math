# All shifted square chords on a square-parameter 110 ascent, and the signed 47 seam

This answers the [signed table and square-sum discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797430939767039). The useful separation is between a square relation on translated heights, a common quotient of the raw multiplication pages, and a genuine first-hit or eventual meeting. They are three different marks.

## The only chords are scaled 3–4–5 triangles

Use sign s=+1 or −1 and the shortcut x↦x/2 for even x and (3x+s)/2 for odd x. Start at x(0)=8^k m−5s, with m≡1 mod 8 and m=r². Through time 3k the parity word is (110)^k. The actual translated heights at the three phases are obtained by adding s times 5,7,10 respectively. If H_t is the resulting height, then
```
H_t = 2^(3k−t) · 3^o(t) · m,   o(t)=2 floor(t/3)+(t mod 3).
```
The pair (t,u) of distinct times has square sum iff
```
(t,u)=(3i+2,3i+6),   0≤i≤k−2,   k−i even.
```
There are floor(k/2) disjoint pairs. Their two heights and sum are exactly 16n², 9n², 25n² with n=2^(3(k−i−2)/2)·3^(i+1)·r. If square endpoints are required, no assumption of a square parameter is needed: any square endpoint forces m to be a square or three times an odd square, and the latter is incompatible with m≡1 mod 8.

For the classification, set D=u−t and J=o(u)−o(t). If J>0, factor H_t+H_u as 2^(3k−u)·3^o(t)·m·(2^D+3^J). The last factor is coprime to 6, so the two explicit outer exponents must be even. For D≤2 and J>0 the last factor is 5, 7, or 13. For D≥3 and odd J it is 3 mod 8. For even J>0, a square b² requires (b−3^(J/2))(b+3^(J/2))=2^D. The factors have gcd 2, so the smaller is 2 and 3^(J/2)=2^(D−2)−1. Mod 8 excludes D≥5. This leaves D=4, J=2, precisely an EOOE window starting in phase 2. The outer parity condition gives the indicated k−i parity. If J=0 there is just the even step, o(t) is even, and the sum has odd 3-adic valuation.

## The same square chord opens seven overlap layers only on the minus rail

For a chord, the **raw** signed table moduli 4x+s are M=64n²−39s and N=36n²−19s. Hence 9M−16N=−47s. So gcd(M,N) is 1 or 47 and it is 47 exactly when 36n²≡19s mod 47. The plus side has no root; the minus side has n≡±10 mod 47. Consecutive chords multiply n by 9/8, which is 7 modulo 47 and has order 23. The two signed residue classes lie in opposite cosets of that order-23 subgroup. As r varies, exactly 2 min(floor(k/2),23) residue classes modulo 47 see a minus seam somewhere on the ascent.

For two moduli M>N, equal entries at a common product ab occur in bands jL≤ab<jL+N, L=lcm(M,N). In the 47 case there are exactly **27 populated bands in the full square and 7 in the central eighth wedge** 1≤a≤b≤(N−1)/2, counting j=0. Indeed N/M<9/16 limits j to 26 or 6 respectively. For positive j in range take a=floor(sqrt(jL)), b=ceil(jL/a). Then b≤a+2, ab−jL<a, and the bounds M/N<1.78 and N≥3619 keep b within the relevant cap. With gcd 1 only the unwrapped band occurs. These are equal entries of raw table pages, not equality of orbit vertices.

| At k=2, r=19 (n=57), times 2 and 6 | First table | Second table | Common quotient | Central wedge bands |
|---|---:|---:|---:|---:|
| Plus | 207,897 | 116,945 | 1 | 1 |
| Minus | 207,975 | 116,983 | 47 | 7 |

In both rows the translated heights are 51,984 and 29,241, summing to 285². The raw heights instead sum to 25n²−15s, not a square. There is also a clean aliquot exclusion: the larger translated endpoint 16n² cannot have aliquot successor 9n², since the divisors n²,2n²,4n²,8n²,16n² give σ(16n²)≥31n². The reverse direction cannot occur for even n by parity of the divisor sum of a square; the odd case is left open here.

The range is different from [raw cross-rail contacts](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-collatz-off-row-raw-square-chords-one-dyadic-level.md), [aligned block starts](https://github.com/eliottcassidy2000/abstract-structures/blob/ae68cfbd5b254a0f81887edcf21efb852519a7d9/concepts/guarded-computation/collatz-two-rail-square-sum-chord-cap-and-88-receipt.md), and the [earlier mod-19 overlap](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus_collatz_mod19_central_wedge_exact_layers_aliquot_weights.md). A genuinely meeting pair from the [53-step fresh-join progression](https://github.com/eliottcassidy2000/math/blob/52199e977256a04b91c4c0680ffeddd28100a443/research/littlewood-collatz-first-spill-exact-fresh-rival-lengths.md) coexists with the minus seam at k=10, r=22,566,583,195. On the plus rail, the two distinct incoming edges meet at 887,823,658,550,003,444,819,230,609,010; on the minus rail, times 26 and 30 have the common quotient 47. The latter does not certify the former. None of this implies descent for every seed.

## Replay

```js
const audit=(()=>{
const abs=x=>x<0n?-x:x;
function gcd(a,b){while(b)[a,b]=[b,a%b];return abs(a);}
function sqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
const square=n=>sqrt(n)**2n===n;
function step(x,s){return x%2n?(3n*x+s)/2n:x/2n;}
function orbit(k,r,s,T=3*k){
 const A=[8n**BigInt(k)*r*r-5n*s];
 for(let i=0;i<T;i++)A.push(step(A[i],s));
 return A;
}
function shifted(a,s){return a.map((u,j)=>u+s*[5n,7n,10n][j%3]);}
function table(x,s){return 4n*x+s;}
function layers(M,N,cap){
 const L=M*N/gcd(M,N),max=Number(cap*cap/L);
 for(let j=1;j<=max;j++){
  let t=BigInt(j)*L,a=sqrt(t), b=(t+a-1n)/a;
  if(!(1n<=a&&a<=b&&b<=cap&&a*b>=t&&a*b<t+N))throw Error('layer');
  if(a*b%M!==a*b%N)throw Error('table');
 }
 return max+1;
}
let audited=0,seams=0;
for(let k=1;k<=30;k++)for(const r of [1n,3n,7n,19n,43n])for(const s of [1n,-1n]){
 const a=orbit(k,r,s),H=shifted(a,s);
 const expect=new Set;for(let i=0;i<=k-2;i++)if((k-i)%2===0)expect.add((3*i+2)+":"+(3*i+6));
 for(let t=0;t<H.length;t++)for(let u=t+1;u<H.length;u++){
  audited++;
  if(square(H[t]+H[u])!==expect.has(t+":"+u))throw Error('chord');
  if(!expect.has(t+":"+u))continue;
  const n=sqrt(H[t]/16n),M=table(a[t],s),N=table(a[u],s);
  if(H[t]!==16n*n*n||H[u]!==9n*n*n||9n*M-16n*N!==-47n*s)throw Error('identity');
  const same=s===-1n&&[10n,37n].includes(n%47n);
  if(gcd(M,N)!==(same?47n:1n))throw Error('gcd');
  const w=layers(M,N,(N-1n)/2n),f=layers(M,N,N-1n);
  if(w!==(same?7:1)||f!==(same?27:1))throw Error('count');
  if(same)seams++;
 }
}
for(const [s,m,n] of [[-1n,207975n,116983n],[1n,207897n,116945n]]){
 const A=orbit(2,19n,s),H=shifted(A,s);
 if(table(A[2],s)!==m||table(A[6],s)!==n||H[2]!==51984n||H[6]!==29241n)throw Error('small');
}
{
 const plus=orbit(10,22566583195n,1n,31),minus=orbit(10,22566583195n,-1n);
 const rival=[479505754607979959919377842175n];
 for(let i=0;i<53;i++)rival.push(step(rival[i],1n));
 if(plus[31]!==887823658550003444819230609010n||plus[31]!==rival[53]||plus[30]===rival[52]||gcd(table(minus[26],-1n),table(minus[30],-1n))!==47n)throw Error('joint');
}
return [audited,seams];
})();
if(String(audit)!=="432450,50")throw Error(audit);
```
