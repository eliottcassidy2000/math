# Every doubled short Type II row lies on a marked Pell ray

**Proved, for the short Type II divisor fibers.** This continues [Gauss's universal bound](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md) by reversing its descent. The universal count addresses multiplicity, not the existence of a witness for each prime. [Erdős–Straus #242 remains open](https://grandchallenge.ai/MATH-PROGRAMME/erdos/problems/0242/).

Fix m≥4. For every squarefree b≥1 and positive integer H, put M=mH and define
```
s_0=1, t_0=M;
s_(j+1)=s_j+M b t_j,
t_(j+1)=t_j+M s_(j+1).
```
Then the **complete** list of collision pairs, in all rows, is
```
Y=H b s_j t_j,
(u,v)=(g s_j², g b t_j²),   g | H² b.
```
These are the pairs of divisors of Y² congruent modulo D=mY−1. In particular it is the **smaller** primitive divisor u/g that is always a square. The parameters are unique for a given row and pair. For primes p>mK² and Y≤K, the row actually has two Type II witnesses precisely for these pairs and p≡−m g s_j² (mod D). Without that prime-size condition the list is exact for candidate divisor collisions, not necessarily ordered Type II witnesses.

## Exact reversal

In the inherited descent, write the primitive ordered pair as (αs²,βt²) with coprime entries and squarefree coefficients. Keep H=Y/(αβst) and M fixed. The initial sign is plus; every nonterminal shear interchanges the two coefficients and reverses the sign. At the terminal step the sign must be plus, the quotient q=(v−u)/(gD) is 1, the smaller primitive term is 1, and the coordinates are (1,M). Thus the number of nonterminal interchanges is even: the smaller coefficient is α=1 **in the original pair**, and the other coefficient b=β is unchanged after each pair of reverse interchanges.

The reverse step is unique. Starting from a plus state (s,t) with coefficients (1,b), reverse the sign-flip descent once by taking coordinates (t,s+Mbt) with coefficients (b,1), then again by taking (s+Mbt,t+M(s+Mbt)) with coefficients (1,b). This is the displayed recurrence. Conversely, these two shears preserve the equation
```
b t² − s² = M b s t − 1
```
in the plus states. They preserve coprimality of the weighted squares: first s changes by a multiple of bt, then t changes by a multiple of the new s. Both coordinates increase strictly as soon as a pair of shears is applied, and the equation ensures the prescribed order. Since the primitive product is b s²t², multiplying both entries by g gives divisors of Y² precisely when their least common multiple g b s²t² divides Y², i.e. g|H²b. In each case the difference is gD. The map from Type II ratios to the divisor residue class is u≡−pY (mod D), and mY≡1 gives the stated condition on p. The chart labels, coprime reduction, and order are essential.

## The first new row and how rare the higher rays are

At j=0 the row is Y=mH²b and the pair is (g,g mY) for each g|Y/m. These are exactly the obvious collisions at each multiple of m. Every additional ray starts at
```
Y_1 = H b M(1+b M²)(2+b M²).
```
This is monotone in H and b, so the **first** row with a non-obvious collision is m(m²+1)(m²+2). For m=4 it is **1224**, with (u,v)=(289,5184) modulo 4895, requiring p≡3739 (mod 4895). At that row the extra pair is unique; the other doubled residues come from the divisors of 306. Thus the early repeat need not look like the −4/−1/4 family, but its first possible location is exact.

For fixed m, all j≥1 and Y≤K require m^5 H^6 b³≤K. Summing b≤(K/m^5)^(1/3)/H² yields O_m(K^(1/3)) possible (H,b) even without squarefreeness. The number of j for each is O(log K), since each iteration grows geometrically. There are τ(H²b) choices of g, which are O_ε(K^ε) with ε adjusted to absorb the logarithm. Therefore the number of higher-ray doubled residue classes in rows ≤K is **O_(m,ε)(K^(1/3+ε))**. This counts pairs (row,residue), not primes. Different collision pairs cannot share a residue in one row, by the inherited no-three-divisors result. The baseline exact count is Σ_(n≤K/m) τ(n); the error consists only of these higher rays.

## Finite replay

The following checks every divisor collision through row 7000 for m=4,…,8, including the first higher-ray rows at 1224 and 3510. It is a hostile check, not the proof.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function divs(n,sq=false){
 let L=[1];for(let p=2;p*p<=n;p++)if(n%p===0){let v=0;while(n%p===0){n/=p;v++;}
 const base=L.slice();for(let j=1,x=p;j<=(sq?2*v:v);j++,x*=p)for(const d of base)L.push(d*x);}
 if(n>1)for(const d of L.slice()){L.push(d*n);if(sq)L.push(d*n*n);}
 return L.sort((a,b)=>a-b);
}
const B=7000, out=[];
for(let m=4;m<=8;m++){
 const V=Array.from({length:B+1},()=>[]);
 let first=null;
 for(let H=1;m*H*H<=B;H++)for(let b=1;b*m*H*H<=B;b++){
  if(divs(b).some(d=>d>1&&b%(d*d)===0))continue;
  const M=m*H; let s=1,t=M,j=0;
  while(H*b*s*t<=B){
   const Y=H*b*s*t;
   for(const g of divs(H*H*b))V[Y].push(g*s*s+":"+g*b*t*t);
   if(j>0&&(!first||Y<first.Y))first={Y,H,b,s,t};
   s+=M*b*t;t+=M*s;j++;
  }
 }
 let N=0;
 for(let Y=1;Y<=B;Y++){
  const D=m*Y-1,A=new Map(), hits=[];
  for(const d of divs(Y,true)){
   let r=d%D;if(A.has(r)){const e=A.get(r);if(e===null)throw Error("triple");
    hits.push(e+":"+d);A.set(r,null);}else A.set(r,d);
  }
  if(hits.sort().join()!==V[Y].sort().join())throw Error(JSON.stringify({m,Y,hits,V:V[Y]}));
  N+=hits.length;
 }
 out.push({m,N,first});
}
console.log(out);
```
