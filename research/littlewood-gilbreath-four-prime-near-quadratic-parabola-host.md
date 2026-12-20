# Four-prime Gilbreath hosts at the quadratic exponent

The [general polynomial host](https://github.com/eliottcassidy2000/math/blob/73dec3530061e54df224f8a3bf3da9e1c79046e3/research/littlewood-gilbreath-polynomial-span-divisibility-hosts.md) put the width for four selected primes between Ω_Q(K²) and O_Q(K³ log K). It has exponent exactly two up to a subpower: for fixed Q and all large K there is an admissible K-shift host, all shifts 1 modulo 2Q, of width

    O_Q(K² exp(C sqrt(log K)))

such that every four shifts give six positive pairwise distinct Gilbreath half-gap entries, all divisible by Q. Thus the usual [consecutive-prime subtuple theorem](https://arxiv.org/pdf/1311.7003#page=2) supplies recurrent instances among actual consecutive primes once K is sufficiently large. This does not constrain the wall at the prime 2.

## Project potential collisions to two moments

On four sorted labels a<b<c<d set g=(b−a,c−b,d−c). The six board entries (using ordinary rather than half-gaps, which does not affect collisions) are the absolute values of g₁,g₂,g₃,D₁,D₂,D₁±D₂ for D₁=g₂−g₁ and D₂=g₃−g₂; only one choice is used for the last entry for any given input. A zero or equality of two distinct entries implies a nontrivial relation among a,b,c,d (endpoints certify nontriviality, as in the general host). The possible relations are each individual form =0 or the sum/difference of forms from distinct entries =0. Their coefficients sum to zero. The full four-support list, up to sign, is

    1 −1 −1  1        1 −3  3 −1        1 −1  1 −1
    1 −2  2 −1        2 −2 −1  1        2 −4  3 −1
    1 −4  4 −1        1 −1 −2  2        1 −3  4 −2
    2 −5  4 −1        1 −4  5 −2

This can be checked by expanding the seven signed forms above and pairing only forms from different entries. Every listed relation has two positive and two negative coefficients; the two products of weights are either equal or have ratio, up to inversion, 6/4 or 8/5.

Choose a prime p≡7 mod120, which makes both 6 and 10 nonsquares. Put a parameter x in [0,p/32), and encode it as A(x)=32p x+[x²]_p, with least nonnegative remainder. This chart is monotone. Every candidate equality in A-values is carry-free in the following signed sense: the remainder sum has absolute value <32p, so the coefficient-weighted sum of x's must vanish over the integers, and the sum of their second moments vanishes mod p. Relations with at most three nonzero coefficients are now impossible by the three-row Vandermonde matrix (constant, linear, quadratic) over F_p on distinct parameters.

For a four-support relation write the weights as (u,v) versus (s,t) and corresponding parameters x,y,z,w. From equality of weighted means and second moments,
    
    uv(x−y)² = st(z−w)² mod p.

For unequal products the nonsquare test rules this out: 6/4 has class 6, and 8/5 has class 10. For equal products and equal sums, align the two multisets of weights to get (u,v) on both sides. The positive difference choice forces identical parameter pairs, not four distinct points. The negative difference choice forces

    (v−u)x − 2v y + (u+v)z = 0 mod p.

When u=v it already forces y=z. Otherwise the three coefficients are nonzero, sum to zero, and have positive weight sum ≤8 in absolute value. The short parameter interval lifts this congruence to a genuine equality. It is then a strict convex average with bounded integer weights, irrespective of the order of these three parameters.

## Remove the small three-point menu and translate

On [0,p/32) use the [weighted Behrend shell](https://github.com/eliottcassidy2000/math/blob/6760684ca4881fdfba8596d4f26cd9fb03d645c8/research/littlewood-gilbreath-three-prime-near-linear-sphere-host.md) with radix at least 8 times the digit bound. It avoids every strict weighted average with positive weight sum ≤8 and has ≫p exp(−C₀ sqrt(log p)) parameters. Their encodings lie in [0,O(p²)) and avoid all board collisions. Translate and scale by 2Q as in that note: counting primes 1 modulo 2Q in a suitable interval of length Θ_Q(p²) and averaging over translations retains ≫_Q p exp(−C₀ sqrt(log p))/log p prime offsets for one translate. Taking p of order K exp(C₁ sqrt(log K)) in the fixed class 7 modulo 120 is permitted by the prime number theorem in progressions, for large fixed C₁. Choose K of the prime offsets; as they exceed K the host is admissible. Translation leaves all differences intact and scaling gives the required Q divisibility.

## Small replay of the moment chart

This greedy finite example excludes the same weighted-average menu before encoding. It is not the density argument and does not try to find a translating prime host or an actual block.

```js
function replay(p){
 const L=Math.floor(p/32), B=32*p, res=[];
 for(let s=0;s<L;s++){
   let fits=true;
   const T=[...res,s];
   for(let i=0;i<T.length-2;i++)for(let j=i+1;j<T.length-1;j++)for(let k=j+1;k<T.length;k++){
     const u=T[j]-T[i],v=T[k]-T[j],g=(a,b)=>b?g(b,a%b):a,h=g(u,v);
     if((u+v)/h<=8) fits=false;
   }
   if(fits)res.push(s);
 }
 const H=res.map(x=>B*x+x*x%p).sort((a,b)=>a-b);
 let n=0;
 for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++)for(let k=j+1;k<H.length;k++)for(let l=k+1;l<H.length;l++){
   const a=H[j]-H[i], b=H[k]-H[j], c=H[l]-H[k], d=Math.abs(b-a), e=Math.abs(c-b), f=Math.abs(e-d);
   const z=[a,b,c,d,e,f]; if(z.includes(0)||new Set(z).size!==6)throw Error("collision");n++;
 }
 return {p,parameters:res.length,span:H.at(-1)-H[0],quadruples:n};
}
console.log(replay(3607), replay(3727));
```

Both prime moduli give 10 points and all 210 quadruples pass. The two spans are 12,582,276 and 13,000,476. A pair-sum collision already forces equal separated top gaps, which is why a linear-scale host like the three-prime one is not available here.
