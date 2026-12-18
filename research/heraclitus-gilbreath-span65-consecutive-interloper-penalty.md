# The span-65 ordering effect for intervening primes

The two tied width-seven shapes behind the [actual consecutive-prime collision](https://github.com/eliottcassidy2000/math/blob/e33f8d1becf71f6bf8416aa365b67ebc67c70393/research/heraclitus-gilbreath-actual-width-seven-cubic-moment-collision.md) can be put 150 ordinary units apart at the [sharp local minimum separation](https://github.com/eliottcassidy2000/math/blob/dab118c2771f3960d0e56b82d4ebf19fb67efd7c/research/littlewood-gilbreath-span65-nearest-partner-and-singular-ratio.md). Call the doubled tapes A (apex 7) and B (apex 1).

**Unconditional finite wheel fact.** With A first, 69 even interior sites are forced composite by the marked pattern and 47 remain wheel-admissible. With B first, only 60 are forced composite, leaving 56. The counts by smallest blocking prime are (44,16,9) for A first and (44,16,0) for B first at 3,5,7. No other prime can block the remaining sites.

**Conditional asymptotic.** Under the prime-tuple conjecture for these fixed patterns, *the order with fewer admissible interior sites is nevertheless about 5.38% more likely to be spoiled by an intervening prime*, among starts where all 16 marked sites are prime. This is a conditional asymptotic, not a prediction at either observed isolated start.

## Derivation

For one order, write D for the 16 marked offsets and E for the unmarked even offsets in [0,130]∪[150,280]. The interval between the two windows is irrelevant. Let M_D(X) count starts ≤X for which all marks are prime and let B_D(X) count such starts with at least one prime in E. Under the standard [Hardy–Littlewood prime-tuple asymptotic](https://arxiv.org/pdf/1208.2419#page=2), Bonferroni gives

    B_D(X) ~ (Σ_(x∈E) S(D∪{x})) X/(log X)^17,
    B_D(X)/M_D(X) ~ C_D/log X,
    C_D = Σ_(x∈E) S(D∪{x})/S(D).

Indeed the single-extra-site union contributes the 17-tuple terms; any double intersection is either obstructed or O(X/(log X)^18). This is why only the usual leading asymptotic for each tuple is needed, not a second term for the marked-only count. Each obstructed tuple contributes at most finitely many starts above the wheel primes.

The local quotient for adding one site x is

    (p/(p−1)) (p−ν_p(D∪{x}))/(p−ν_p(D)),

where ν counts occupied residues. At p>280 all sites are distinct, so every surviving x and both orders have the same convergent, positive tail K=∏_(p>280) p(p−17)/((p−1)(p−16)). The finite rational sums C_D/K are approximately 176.8261708850 (A first) and 167.7959712594 (B first). Dividing gives exactly

    C_Afirst / C_Bfirst =
      17942695781125191485454524536361745705 / 17026394059980436298095962426302629408
      ≈ 1.0538165461.

The marked-only frequency ratio is a different statistic. Counting the possible sites misses the weighting within this first conditional correction for actual consecutiveness.

## Exact replay

~~~js
const A=[0,2,15,18,29,32,54,65].map(x=>2*x),B=[0,2,14,20,27,33,54,65].map(x=>2*x);
const P=Array.from({length:279},(_,k)=>k+2).filter(n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;});
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function red(a,b){let d=gcd(a,b);return [a/d,b/d];}
const plus=([a,b],[c,d])=>red(a*d+b*c,b*d), mul=([a,b],[c,d])=>red(a*c,b*d);
function run(A,B){
 const D=[...A,...B.map(y=>150+y)], dig=P.map(p=>new Set(D.map(y=>y%p)));
 let s=[0n,1n],k=0,blocked={};
 for(let x=0;x<=280;x+=2)if((x<=130||x>=150)&&!D.includes(x)){
  let f=[1n,1n];for(let i=0;i<P.length;i++){
   let p=P[i],a=p-dig[i].size,b=a-Number(!dig[i].has(x%p));
   if(!b){blocked[p]=(blocked[p]||0)+1;f=[0n,1n];break;}
   f=mul(f,[BigInt(p*b),BigInt((p-1)*a)]);
  }
  if(f[0])k++;
  s=plus(s,f);
 }
 return {s,k,blocked};
}
const u=run(A,B),v=run(B,A),q=red(u.s[0]*v.s[1],u.s[1]*v.s[0]);
if(u.k!==47||v.k!==56||q.join("/")!=="17942695781125191485454524536361745705/17026394059980436298095962426302629408")throw Error("replay");
~~~
