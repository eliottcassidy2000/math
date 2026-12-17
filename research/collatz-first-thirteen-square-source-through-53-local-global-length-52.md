# First thirteen landings: square sources excluded through 53

Under the [named square chord and depth-64 missed-phase hypotheses](https://github.com/eliottcassidy2000/math/blob/c93d48a49b1d4d4d08be75f130592d98f604a399/research/collatz-first-thirteen-odd-chord-locks-all-length-under-032-percent.md), there is no smaller fresh **square** source within 53 inverse steps. This is stronger for square sources than the previous length-45 bound for arbitrary sources. At reverse length 52 the one permitted odd-square ending gives an everywhere locally soluble equation with no integral solution. The one length-53 ending fails 41-adically. Neither result excludes an ordinary nonsquare rival.

Strip any final EE pairs from an even square source, retaining the same incoming edge and the same chord. All shorter words through 45 are already excluded even without requiring a square source. Any eligible even-square word therefore yields an eligible odd-square word in the audited range 46–53. To find such an odd-square word, require suffix OEO (E(z)=2z, O(z)=(2z−1)/3). Before those three moves, the predecessor w must satisfy 8(w+1)<9x+15. Given a reverse prefix k with A x+C over D and t steps left before OEO, positivity gives w+1≥(2/3)^t((Ax+C)/D+1). Discard when this lower bound violates the height inequality throughout x≥27584393904123. At each prefix enforce integrality on x=1019+512·3^14v; at the leaf enforce the integral OEO endpoint. This relaxes the full dyadic corridor after the retained forward word, so exclusion remains valid on every finer corridor class.

Across both forward words the only outputs below 54 are the same two at step five, one each at lengths 52 and 53. Substituting x=(32q²−85)/113 and calling the source r² gives

| Length | Equation |
|--:|:--|
| 52 | 2^52 q² − 113·3^30 r² = 34169356509521263 |
| 53 | 2^53 q² − 113·3^31 r² = 107114876230201421 |

At 53 the right side is divisible by 41 exactly once, while the ratio of the coefficients has nonsquare class 2·113·3 mod 41. A valuation-one norm of a nonsplit unramified quadratic form is impossible: reduction mod 41 forces q and r both divisible by 41, contradicting the identity mod 41².

## Length 52: an integral-orbit obstruction invisible to the local reads

Set X=2^26 q, Y=3^15 r, and N=34169356509521263. The norm X²−113Y²=N is prime. The element beta = 193113436−5257479 sqrt(113) has norm N. Modulo N the two roots of 113 correspond to beta and its conjugate; any integral solution X+Y sqrt(113) is divisible in Z[sqrt(113)] by one of those two generators. Explicitly choose the sign so that the numerator of (X+Y sqrt(113)) times the conjugate of the chosen generator vanishes in both coordinates modulo N. The quotient has norm 1. The least positive norm-1 unit larger than one is 1204353+113296 sqrt(113); the exact finite check below tests all smaller positive Y. Dividing by its powers shows every norm-1 unit is a signed power. Its sqrt coefficient is divisible by 16 and its scalar coefficient odd, so each solution has X divisible by exactly four, just as beta does. In particular **2^26 never divides X**.

Yet the original length-52 equation is soluble over the reals and every Z_p. At 2 set q=0 and lift the 1 mod 8 unit for r². At 3 and 113 set r=0 and lift the nonzero square for q². At p=N the slope ratio is a nonzero square (the explicit norm generator certifies that), so factor into two linear forms and take one factor to be a unit. At all remaining primes the nonzero target is a norm over the residue field, with a nonsingular lift. This is local solubility of the raw pair equation, not a joint claim for every additional marked phase. A meter of separate modular square checks cannot discover this integral-orbit obstruction.

## Exact replay (Node/JS)

```js

const min=27584393904123n,n0=1019n, G=512n*3n**14n;
const P=Array.from({length:100},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i));
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const A0=[
 ["1101101101011",[5,10,12,13]],["1101101101101",[5,8,10]]
];
function run(word,keep,Lstart,Llast) {
 let a=1n,b=1n,c=0n,out=[];
 for(let j=1;j<=13;j++){
  const odd=word[j-1]==="1";
  if(odd){a*=3n;c=3n*c+b;}
  b*=2n;
  if(!keep.includes(j))continue;
  for(let L=Lstart;L<=Llast;L++){
   let visits=0,hits=[];
   const R=L-3;
   function go(k,h,C,s){
    visits++;
    const A=a*Q[k],D=b*P[h], t=R-k;
    if((A*n0+C)%gcd(A*G,D)!==0n)return;
    const Z=D*P[t];
    const d=8n*A*Q[t]-9n*Z, v=8n*(C+D)*Q[t]-15n*Z;
    if(d>=0n&&d*min+v>=0n)return;
    if(k===R) {
     const CC=8n*C-7n*D, DD=9n*D, AA=8n*A;
     if((AA*n0+CC)%gcd(AA*G,DD)===0n)hits.push([j,L,h+2,s+"OEO",a.toString(),b.toString(),c.toString(),AA.toString(),CC.toString(),DD.toString()]);
     return;
    }
    if(k||odd)go(k+1,h,2n*C,s+"E");
    if(k||!odd)go(k+1,h+1,2n*C-D,s+"O");
   }
   go(0,0,c,"");
   if(hits.length){out.push({j,L,visits,hits});}
   if(L===Llast&&!hits.length)out.push({j,L,visits,hits});
  }
 }
 return out;
}

const out=A0.map(([w,k])=>run(w,k,46,53).flatMap(z=>z.hits));
if(JSON.stringify(out.map((S)=>S.map(([j,L,h])=>[j,L,h])))!==JSON.stringify([[[5,52,34],[5,53,35]],[[5,52,34],[5,53,35]]]))throw Error('tapes');
const eq=out[0].map(([j,L,h,w,a,b,c,ka,kc,kd])=>{
 const B=BigInt(b),C=BigInt(c),A=BigInt(ka),K=BigInt(kc),D=BigInt(kd),J=BigInt(a)+B;
 const vals=[A*B,D*J,A*C-J*K],g=vals.reduce(gcd);
 return vals.map(v=>v/g);
});
const N=34169356509521263n,F=2479385341n, N53=107114876230201421n;
if(eq[0].some((v,i)=>v!==[2n**52n,113n*3n**30n,N][i])||eq[1].some((v,i)=>v!==[2n**53n,113n*3n**31n,N53][i]))throw Error('elimination');
function pow(a,k,m){let z=1n;for(a%=m;k;k>>=1n,a=a*a%m)if(k&1n)z=z*a%m;return z;}
for(let d=2n;d*d<=F;d++)if(F%d===0n)throw Error('F not prime');
if(F*F<=N||(N-1n)%F||pow(2n,N-1n,N)!==1n||gcd(pow(2n,(N-1n)/F,N)-1n,N)!==1n)throw Error('prime certificate');
if(N53%41n||!(N53%1681n)||pow(2n*113n*3n,20n,41n)!==40n)throw Error('41-adic veto');
if(193113436n**2n-113n*5257479n**2n!==N||1204353n**2n-113n*113296n**2n!==1n)throw Error('norms');
for(let y=1;y<113296;y++){const t=113n*BigInt(y)**2n+1n,s=BigInt(Math.floor(Math.sqrt(Number(t))));
 if(s*s===t||(s+1n)**2n===t)throw Error('smaller unit');
}
if(N%8n!==7n||N%3n!==1n||pow(N*pow(2n,60n,113n),56n,113n)!==1n)throw Error('bad local unit');
```
