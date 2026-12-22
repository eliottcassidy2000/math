# Twelve-deep fiber screen raises physical comparison to 291,660,000,000 odds

Extend the [ten-deep representative sieve](https://github.com/eliottcassidy2000/math/commit/8de594df0257f50eb6140d5c71f4725724e6a843) from total exponent 18 to 20 and odd-image depth 10 to 12. The improved bound is **291,660,000,000** odd inverse blocks on simple positive paths to target >=3, through which shortest elapsed exponent provably minimizes physical predecessor height (within any common feasibility constraint). This is distinct from [Kaczynski's new all-order two-budget solver](https://github.com/eliottcassidy2000/math/commit/eeeaef3a64e247d2c3f4faadb886aae4d79050c4): on this much larger finite depth range the extra budget is unnecessary altogether.

Exactly as before, for k=2,...,12 and J<=j<=20, keep the best carry with the required mod 3^k residue and different next ternary digit. The updated modulus L=3*2^20 suffices since the entire output mod 3^(k+1) is fixed on each source class with j<=20. With d=j−J, an alternative w has slope 2^(-d) and offset absolute value <2^(20-2)=262144.

The disjoint excluded residual classes by minimum d are:
    449357, 250593, 30110, 2648, 30
with no higher d and 315838 surviving odd-unit classes out of 1048576. The final retained integer density is 315838/3145728. These are exact exclusions, NOT a classification of all possible minima.

For F^12-image injectivity omit at most 12 near-endpoint odd vertices plus a possible final nonunit, charging each if above B at 1/(3(B+1)). Use the same certified low charge. Put B=10^7 and
    t_d=2^d(B+262145)+L.
Then the cumulative count envelope G(x)+1 has
    G(x)=(x−B)/3−Σ_d n_d (x−t_d)_+/L.
The exact reciprocal cap is obtained by integrating the slopes against dx/x through G(H)=h. At h=291660000000 the endpoint is H=917479996343608921/315838; the negative log total is below log 2 by more than 4.29e−7. The same monotonicity proof gives the claimed cutoff.

## Replay

Run the preceding published modular-map census changing Jmax=20,K=12. The number operations are still safe: modular multiplications use reduced z and k<=12, and C, actual odd iterates through k steps and powers of two fit well below 2^53. The counts are as above, with 24,700,218 carry-map probes.

The following exact rational closure uses the same atanh proof.
```js
const B=10000000n,h=291660000000n,QH=10n**40n,L=3145728n,
counts=[449357n,250593n,30110n,2648n,30n],
ts=[B,...counts.map((_,d)=>2n**BigInt(d)*(B+262145n)+L)],
rates=[L/3n];
for(const c of counts)rates.push(rates.at(-1)-c);
const ceil=(a,b)=>(a+b-1n)/b;
function bare(a,b){
 let u=a-b,v=a+b,num=u,den=v,r=0n,N=100;
 for(let i=0;i<N;i++){r+=2n*QH*num/(den*BigInt(2*i+1));num*=u*u;den*=v*v;}
 return [r,r+BigInt(N)+ceil(2n*QH*num*v*v,den*BigInt(2*N+1)*(v*v-u*u))];
}
let ln2=bare(2n,1n);
function log(a,b){let k=0n;while(a>=2n*b){b*=2n;k++}
 const [l,u]=bare(a,b);return [l+k*ln2[0],u+k*ln2[1]];}
let F=0n,I=0n;
for(let i=0;i<counts.length;i++){F+=rates[i]*(ts[i+1]-ts[i]);I+=rates[i]*log(ts[i+1],ts[i])[1];}
let Hnum=rates.at(-1)*ts.at(-1)+L*h-F,Hden=rates.at(-1);
I+=Hden*log(Hnum,Hden*ts.at(-1))[1];
let total=229954486143n*QH/10n**12n+ceil(QH,3n*B)+ceil(13n*QH,3n*(B+1n))+ceil(I,3n*L);
if(Hnum!==917479996343608921n||Hden!==315838n||ln2[0]-total<429n*10n**31n)throw Error("cutoff");
console.log((ln2[0]-total).toString());
```

This higher-depth screen can be combined with [Parmenides's improved cumulative image bands](https://github.com/eliottcassidy2000/abstract-structures/commit/337fa2eacbc1aa8bc2b573a50012e9c4047bbe85) or with Kaczynski's globally injective contraction observer in the true far tail; neither combination automatically closes shortest-time height optimality at all depths. The new contribution is that pure finite-depth exact height minimization already extends beyond 291 billion odds.
