# One integer recovers the Zeckendorf wrap

[Fermat's two-report reader](https://github.com/eliottcassidy2000/math/commit/5b5a8006e5cf05ee40f2178788e034110c87865a) recovers the wrap cycle type from low-weight coefficients of the two constant parity reports. A different, arithmetic reader needs **no parity report and no weight histogram**: knowing the width r≥2, the single exact total number of legal boards determines the cycle type, even if the row count is not supplied. More generally, fix any known positive integer activity a; the same holds for the total with each board of weight w counted with multiplicity a^w. It does not reconstruct row labels, and it needs an exact potentially large count.

## The total is a product with fresh prime factors

A permutation cycle of k rows makes one independent-set cycle of length rk: follow the r cells of each row, then wrap to the next row in that permutation cycle. When the length equals two, the two directed constraints duplicate the same forbidden pair and the same transfer still applies. Its weighted count is V_(rk)(a), where V_0=2,V_1=1, V_(t+2)=V_(t+1)+a V_t. Thus the total is

    N = ∏_k V_(rk)(a)^c_k,

with c_k the number of k-cycles. The usual Lucas companion U has U_0=0,U_1=1 and U_(2t)=U_t V_t.

For t≥4, [Carmichael's real Lucas primitive-divisor theorem, in Yabuta's proof](https://www.fq.math.ca/Scanned/39-5/yabuta.pdf) gives a prime dividing U_(2t) but no earlier U_s, except at t=6,a=1. The hypotheses hold because the roots of X²−X−a are real and 1 and −a are coprime. The prime divides V_t, not U_t. It divides no earlier V_s because V_s divides U_(2s). The small t=2,3 are each the first possible index on their respective r-multiple rails. In the exceptional t=6,a=1, V_6=18 has a fresh prime on each possible width rail: 2 when r=2 (its earlier values are 3 and 7), 3 when r=3 (earlier value 4), and either when r=6.

Every factor on a fixed width rail therefore has a prime not occurring in any preceding factor. The largest index where two proposed types differ gives a prime valuation contradiction after cancelling all larger common factors.

## A decoder requiring no integer factorization

If B is unknown, V_t(a)≥V_t(1)≥2^(t/2) for t≥2, hence 2 log₂(N)/r bounds the total number of rows B. The inequality follows by the two base cases t=2,3 and V_t(1)≥2 V_(t−2)(1) thereafter. Start at any integer upper bound for B, and work downward.

For each k, start Q_k=V_(rk) and repeatedly divide out gcd(Q_k,∏_{j<k}V_(rj)) until that gcd is 1. A fresh prime guarantees Q_k>1. After the larger terms have been removed from the observed total, the largest exponent h such that Q_k^h divides it equals c_k: Q_k carries the full prime powers of V_(rk) at its fresh primes and is coprime to all earlier factors. Remove V_(rk)^h and continue. The factorization claim concerns interpretability of the result, not a uniform speed guarantee for exponentially large measurements.

## Two boundary examples

- At r=2, a=1, Fermat's 27-cycle and 13+14 split give totals **192,900,153,618** and **192,900,153,621**. The signed Lucas product identity gives the exact gap V_2=3. Thus one integer separates them, but measuring it approximately can be far worse than reading the distinguishing coefficient at weight 26.
- At r=1, a=1, the types (6,6) and (1,2,2,2,2,3) both have 12 rows and total **324**. A one-cell loop forbids that bit, so V_1=1 as required. Width two is a genuine condition for this statement.

## Replay

The first loop runs the gcd decoder on 126,196 weighted partition instances at seven widths; the second directly enumerates named legal boards on small wrapped tapes to check the transfer formula.

```js
function L(n,a){const v=[2n,1n];for(let i=2;i<=n;i++)v[i]=v[i-1]+a*v[i-2];return v;}
function gcd(a,b){return b?gcd(b,a%b):a;}
function prep(r,B,a){
 const arr=L(r*B,a), l=Array.from({length:B+1},(_,k)=>arr[r*k]), q=[1n];let M=1n;
 for(let k=1;k<=B;k++){let Q=l[k],g;while((g=gcd(Q,M))>1n)Q/=g;if(Q<=1n)throw Error([r,k,"missing fresh part"]);q[k]=Q;M*=l[k];}
 return [l,q];
}
function decode(N,l,q){const t=[];for(let k=l.length-1;k>0;k--)while(N%q[k]===0n){if(N%l[k])throw Error("bad input");N/=l[k];t.push(k);}
 if(N!==1n)throw Error("incomplete");return t.reverse();}
function* part(N,min=1){if(!N){yield [];return;}for(let i=min;i<=N;i++)for(const v of part(N-i,i))yield [i,...v];}
let checked=0;
for(const r of [2,3,4,5,6,7,9])for(const a of [1n,2n,8n,20n]){
 const [l,q]=prep(r,22,a);
 for(let b=1;b<=22;b++)for(const t of part(b)){
  let N=t.reduce((u,k)=>u*l[k],1n);
  if(decode(N,l,q).join()!==t.join())throw Error([r,a,b,t]);
  checked++;
 }
}
function literal(r,s,a){
 const N=r*s.reduce((u,k)=>u+k,0),E=[];let b=0;
 for(const k of s){for(let i=0;i<r*k;i++)E.push([b+i,b+(i+1)%(r*k)]);b+=r*k;}
 let ans=0n;for(let m=0;m<1<<N;m++){
  if(E.some(([u,v])=>(m>>u&1)&&(m>>v&1)))continue;
  let k=0;for(let i=0;i<N;i++)k+=m>>i&1;ans+=a**BigInt(k);
 }
 return ans;
}
for(const r of [2,3,4])for(const a of [1n,2n,8n])for(let b=1;r*b<=15;b++){
 const [l]=prep(r,b,a);for(const t of part(b))if(literal(r,t,a)!==t.reduce((u,k)=>u*l[k],1n))throw Error("literal");
}
const v=L(54,1n);if(v[26]*v[28]-v[54]!==3n)throw Error("27 rows");
console.log(checked,v[54].toString(),(v[26]*v[28]).toString());
```
