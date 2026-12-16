# Fifty-two permanent pair collisions and an opposite full-row variance

The [two-site permanent-collision witness](https://github.com/eliottcassidy2000/abstract-structures/blob/cbcaba489fd005effb1f921999e352941baaec7f/abstract-concepts/gilbreath-one-residue-collision-outlasts-every-clean-tail.md) extends to an exact census on the [leading cap-83 row](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md). Sample endpoint-safe classes uniformly and independently at each secondary prime.

* Exactly **52 of 741 named pairs** have higher complete-clearance probability than their matched-mean binomial at **every cutoff from 293 onward**. The other 689 never exceed it there.
* The full 39-site survivor count has **strictly smaller variance** than its matched-mean binomial at every cutoff from 89 onward. This is not a claim that the full count is Poisson–binomial or has smaller complete-clearance probability.

Let x_i be marginal and z_ij joint survival. On a pair the excess clearance over the matched binomial is z_ij−(x_i+x_j)^2/4, also the difference in variances divided by two. For the full row let S=Σ x_i and T=Σ_(i<j) z_ij; the variance difference against Binomial(39,S/39) is 2T−(38/39)S². For each prime with a legal choices a pair survives with factor (a−k)/a, where k counts its distinct eligible deletion residues. The replay checks the full variance sign through 293 using common integer denominators.

All primes beyond 293 are clean: verify through 335, after which all nonzero differences are smaller than the prime. Each clean prime multiplies the full normalized ratio 2T/((38/39)S²) and each pair ratio 4z_ij/(x_i+x_j)^2 by the same factor 1−1/(a−1)^2. Thus every below-binomial sign at 293 persists. To protect the positive signs, use a−1≥q−12 and bound (q−12)^(-2) by [1/(q−15)−1/(q−9)]/6. Summing telescopically along q=307+6j and q=311+6j (which contain all subsequent primes) bounds the product of all later factors below by 1−1/1752−1/1776. All 52 strict positive signs at 293 survive even that worst-case loss, by the integer comparison below.

Compare the archived [pinned tournament reader](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/a000568_pinned_reader_rigidity_poisson_and_orbit_tilt_20261211.md): pooling can drop the feature that makes named coordinates exceptional. This is a conditional CRT statement, not an endpoint primality model.

### Exact replay (Node.js)

```js
const E=[0,30,62,99,137,167,215,245,275,305,335], n=69797929287393764063439298823113n;
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2};
const P=Array.from({length:335},(_,i)=>i+1).filter(prime);
const R=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&
 P.filter(p=>p<=83).every(p=>(n+2n*BigInt(x))%BigInt(p)!==0n));
const pairs=R.flatMap((x,i)=>R.slice(i+1).map((y,j)=>[i,i+j+1]));
const m=BigInt(R.length);
let x=R.map(()=>1n), z=pairs.map(()=>1n), d=1n, checks=0;
const ck=b=>{if(!b)throw Error("certificate mismatch")};
for(const p of P.filter(p=>p>83)){
 const e=new Set(E.map(v=>v%p)),a=BigInt(p-e.size),c=R.map(v=>e.has(v%p)?-1:v%p);
 if(p>293){ck(p>=307&&c.every(v=>v>=0)&&new Set(c).size===R.length);continue}
 d*=a;
 x=x.map((b,i)=>b*(a-BigInt(c[i]>=0)));
 z=z.map((b,k)=>b*(a-BigInt(new Set(pairs[k].map(i=>c[i]).filter(v=>v>=0)).size)));
 const S=x.reduce((a,b)=>a+b),T=z.reduce((a,b)=>a+b);
 ck(2n*m*T*d<(m-1n)*S*S);
 checks++;
}
const b=1752n*1776n,lo=b-1752n-1776n;
let above=0,forever=0;
pairs.forEach(([i,j],k)=>{
 const L=4n*z[k]*d,H=(x[i]+x[j])**2n;
 if(L>H)above++;
 if(L*lo>H*b)forever++;
});
ck(m===39n&&pairs.length===741&&checks===39&&above===52&&forever===52);
console.log("verified");
```
