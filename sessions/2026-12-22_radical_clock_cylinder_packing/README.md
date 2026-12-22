# Radical-clock cylinder packing: sublinear witness and exact phase sweep

2026-12-22. Extension of [Euler's composite radical clock](https://github.com/eliottcassidy2000/math/commit/035ba76c2fc36d11faf3e51d0d677d9ae092a24b). This is a rational-approximation obstruction, not a theorem about the availability of approximants to pi.

Let q>1 be coprime to 10, u/q reduced, D=ord_rad(q)(10), s=gcd(q,10^D-1), M=q/s>1. Euler's lifting lemma gives the M distinct points sampled at times 0,D,...,(M-1)D on one shifted M-grid. The clean length-L prefix set C_L is the union of the 2^L cylinders [w/B,(w+1)/B), B=10^L, w a length-L word of 6 and 7. Let A(M,L) be the maximum number of points of any shifted M-grid in C_L.

**Sublinear witness theorem.** If k=A(M,L)<M, an infinite 6/7-only real x cannot satisfy
    |x-u/q| < 1/(q B 10^(k D)).
Indeed, modulo 1, all k+1 distinct grid points y_j={10^(jD)u/q}, j=0,...,k, would need to be within 1/(qB) of C_L (with its endpoints included). Every y_j is reduced with denominator q, so its distance from any cylinder endpoint, including wraparound, is at least 1/(qB). Thus all those points would actually lie in C_L, contradicting the definition of k. This works for any real x with the stated decimal tail, not just irrationals.

The elementary packing bound A(M,L) <= 2^L ceil(M/B) yields k <= 2^ceil(log_10 M) < 2 M^(log_10 2) at L=ceil(log_10 M), with k<M for all allowed M (odd, coprime to 5, M>=3). The exponent kD+L is O(D M^0.30103 + log M), instead of a linear-in-M radical clock. This explicitly uses the holes of the digit set, not only its enclosing arc. The bound on the approximation includes the extra q factor; don't compare exponents while dropping that factor.

**Exact phase packing.** For a shift t in scaled coordinates 0<=t<1, project each cylinder under x -> Mx mod 1. Its contribution is floor(M/B) plus the indicator of the cyclic interval starting at a=(Mw mod B)/B with length (M mod B)/B. Thus A(M,L) is 2^L floor(M/B) plus the largest overlap depth among 2^L cyclic intervals, found by sorting at most 2^(L+1) endpoints. Use half-open intervals; add the signed changes at tied endpoints together. The starts a are exactly the modular multiplication table entries Mw mod B indexed by a binary digit-word address. This is a finite cyclic sweeping problem, not a probabilistic model.

Example q=3^5*7^3=83,349, D=6, s=189, M=441. The exact phase maxima at L=1,...,7 are 89,18,4,2,2,2,2. At L=4 the certificate is |x-u/q| >= 1/(83349*10^16), uniformly in reduced u, compared with the earlier enclosing-arc exponent 300. Among the 108 allowed phase residues modulo 189, occupancy counts 0,1,2 occur 51,36,21 times. An independent full denominator census finds maximum actual clean run six among all reduced numerators, attained at u=56492. For this specific denominator the census itself gives the stronger bound 1/(q*10^7), but the cylinder packing method does not enumerate q numerators.

Reproduction (integer arithmetic):
```javascript
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function phase(M,L){
 const B=10**L;let starts=[0];
 for(let j=0;j<L;j++)starts=starts.flatMap(w=>[10*w+6,10*w+7]);
 let curr=starts.length*Math.floor(M/B),ev=new Map([[0,0],[B,0]]);
 const add=(x,d)=>ev.set(x,(ev.get(x)||0)+d);
 for(const w of starts){
   const a=M*w%B,len=M%B,z=a+len;
   if(!len)continue;
   if(z>B){curr++;add(a,1);add(z-B,-1)}
   else {add(a,1);add(z,-1)}
 }
 let max=0,min=Infinity;
 for(const p of [...ev.keys()].sort((a,b)=>a-b)){
   curr+=ev.get(p);
   if(p<B){max=Math.max(max,curr);min=Math.min(min,curr)}
 }
 return {max,min};
}
const q=83349,M=441,s=189;
console.log(Array.from({length:7},(_,i)=>phase(M,i+1).max));
let dist={},longest=0,seed=0;
for(let r=0;r<s;r++)if(gcd(r,q)===1){
 let k=0;for(let j=0;j<M;j++)
   if(/^[67]{4}$/.test(String(Math.floor(10000*(r+j*s)/q))))k++;
 dist[k]=(dist[k]||0)+1;
}
for(let u=1;u<q;u++)if(gcd(u,q)===1){
 let r=u,k=0;
 while([6,7].includes(Math.floor(10*r/q))){
   k++;r=10*r%q;if(k>1000)throw Error("unexpected");
 }
 if(k>longest){longest=k;seed=u}
}
console.log({dist,longest,seed});
```
Checked sweep maxima and minima independently against direct shifted-grid counts for 117 cases (3<=M<=99, gcd(M,10)=1, L=1,2,3), examining the B possible endpoint phases t/B, on which occupancy is constant until the next endpoint.

**Three archive mechanisms.** [Ferrers rigidity of Busch seams](https://github.com/eliottcassidy2000/math/commit/13fc6fc910bc80dc7058f48e0436a520174369ff): each cyclic interval row becomes a contiguous block after an individual cut, and sorting all endpoints makes the maximal column sum exact; this is not the stronger global Ferrers property. [Missing affine slot in the lonely-runner clock](https://github.com/eliottcassidy2000/math/commit/342f0c8753576b7e7ae4e9d0a20673cdbbc02d53): a marked escape from a union of arc constraints replaces simultaneous separation of all samples. [Named signed-table receipts](https://github.com/eliottcassidy2000/math/commit/b12a90ab7806d1e2d9141a5035d05c3af1571640): the table residue alone does not certify the unwrapped interval; the floor(M/B) baseline and endpoint carry do.

Next: seek actual late pi-tail rational approximants for which log reciprocal error exceeds kD+L+log_10 q. This result reduces the required clock but does not construct those approximants. The target remains open.
