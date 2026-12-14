# Both Erdős–Straus exits on a near-critical safe-prime arc

For a prime p and a first denominator x, suppose m=4x−p=2r+1 is a safe prime, with r an odd prime, and gcd(x,m)=1. Let D denote the residues of divisors of x. Retain the k active prime-factor copies of x, excluding residues 1. Write k=r−s. The recent [short-arc classification](https://github.com/eliottcassidy2000/math/commit/5fcb70b269da7e75b36f937a609941434daf66f6) (and [further deficit](https://github.com/eliottcassidy2000/math/commit/ef87168c553aebcdf160929c33aa5d40f971563e)) tells when D can have no opposite pair. That is only one exit of the fixed-row problem.

**The new filter.** Suppose a primitive-root chart a gives signed least exponents e_i with W=Σ|e_i|≤r−1, and k≥s. Then D is a *full* interval of width W in that chart. Put δ=r−1−W. The fixed row fails exactly when
```
|log_a p|_(2r) ≤ δ .
```
Here the norm means the least absolute cyclic representative. In fact there are exactly max(0,|log_a p|_(2r)−δ) starting divisor **residues** for the translated exit. This does not count distinct integer decompositions. Since p≡4x (mod m), the logarithm of p has parity W. Thus precisely δ+1 classes in the chart pass both necessary failure tests, out of the 2r a priori classes; these are the exponents in [−δ,δ] of parity W. This counts classes passing the tests, not classes realized by actual factors of x.

Two consequences:
- If W=r−1, the only way the row can fail is p≡1 (mod m). In particular, every opposite-free **mixed** box at deficit one works unless p≡1.
- If W=r−2, the row fails only at p≡a or a⁻¹. Here W is odd and the allowed logarithms are −1 and 1. At deficit two these together with the W=r−1 case exhaust the classified mixed opposite-free boxes. An all-square box is separate: both exits fail, since x and p≡4x are then squares whereas −1 is a nonsquare.

## Proof

The fixed-row factorization is (my−px)(mz−px)=(px)². The two factors must be positive and their product implies that their p-adic valuations are j and 2−j for j∈{0,1,2} (p∤x since m≠p). On removing p^j, the first factor is u|x², and integrality of y and z is equivalent to u/x≡−p^(1−j) mod m. Indeed both factors must be −px mod m; either congruence implies the other by their product and unit status. The values of u modulo m divided by x are exactly D/D, as divisors of x² split as products of two divisors of x and D is closed under d→x/d. Thus the two exits are −1∈D/D and −p∈D/D (j=2 is the inverse of j=0). If p=m, then m|x and the stated coprimality already excludes it.

To see that the short chart is filled, let w be its largest weight. If w=1 there is nothing to show. Otherwise each non-unit weight costs at least one unit of the budget W−k≤s−1, and a copy of weight w costs w−1. Hence at most 1+(s−1−(w−1))=s−w+1 copies have weight bigger than one. There are at least k−s+w−1≥w−1 copies of weight one. Their subset sums fill an interval of width at least w−1. Adding each remaining weight w'≤w joins two integer intervals with no gap. Negative exponents only translate the subset-sum set. The width is W<r, so reduction modulo 2r introduces no alias.

Now D/D gives exponent interval [−W,W], which excludes the antipode r. The other target −p has exponent r+log_a p and hence distance r−|log_a p| from zero. It is present exactly when that distance is at most W. Two intervals of W+1 integer points displaced by that cyclic distance have max(0,W+1−(r−|log_a p|)) points in common; the other arc around the circle cannot also intersect because W<r. Finally, log_a 4 is even and log_a x=Σe_i≡W mod 2. This also gives δ≡W mod 2, proving the parity count.

## Actual hard-class examples

Both examples have p≡1 mod 840 and m=11. They have a short chart with a=2, W=4=r−1, and no opposite pair, but the translated exit distinguishes them.

- p=26041, x=6513=3·13·167, with p≡4 mod 11. The translated exit works and gives 4/26041=1/6513+1/15418650+1/22351116598850.
- p=406561, x=101643=3·17·1993, with p≡1 mod 11. Both exits fail for this x only.

The reusable analogy is a near-complement read: the [one-wheel XOR copy budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-wheel-xor-copy-budget.md) tracks the one bit that survives aggregation; here the parity and position of the marked prime logarithm survive collapsing the divisor set to an arc. The result does not guarantee a good denominator for every prime, and [Erdős #242](https://www.erdosproblems.com/242) remains open.

```js
const md=(x,L)=>(x%L+L)%L;
const dist=(x,L)=>{x=md(x,L);return Math.min(x,L-x);};
function generator(m){
 for(let a=2;a<m;a++){let z=1,i=0;do{z=z*a%m;i++;}while(z!==1);if(i===m-1)return a;}
}
let boxes=0;
for(let m of [11,23,47,59]){
 const L=m-1,r=L/2,a=generator(m);
 let x=1, logs={};for(let i=0;i<L;i++){logs[x]=i;x=x*a%m;}
 function check(e,W,E){
  let D=new Set([0]);for(let v of e)D=new Set([...D,...[...D].map(z=>md(z+v,L))]);
  if(D.size!==W+1||[...D].some(z=>D.has(md(z+r,L))))throw Error('arc');
  let t=md(E+logs[4],L), delta=r-1-W;
  const n=[...D].filter(z=>D.has(md(z+r+t,L))).length;
  if(n!==Math.max(0,dist(t,L)-delta))throw Error([m,e,t,n]);
  boxes++;
 }
 function append(e,k,w,eSum,S){
  if(e.length===k){check(e,w,eSum);return;}
  for(let j=S;j<2*(r-1);j++){
   const v=(1+Math.floor(j/2))*(j%2===0?1:-1);
   if(w+Math.abs(v)+k-e.length-1>r-1)break;
   append(e.concat(v),k,w+Math.abs(v),eSum+v,j);
  }
 }
 for(let s=1;s<=Math.min(4,Math.floor(r/2));s++)append([],r-s,0,0,0);
}
const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(k=>n%k);
for(const [p,x,fs,expected] of [[26041,6513,[3,13,167],2],[406561,101643,[3,17,1993],0]]){
 if(!prime(p)||p%840!==1||4*x-p!==11||fs.reduce((a,b)=>a*b,1)!==x||!fs.every(prime))throw Error('witness');
 let D=new Set([1]);for(let f of fs)D=new Set([...D,...[...D].map(d=>d*f%11)]);
 if([...D].some(d=>D.has(11-d))||[...D].filter(d=>D.has(md(-p*d,11))).length!==expected)throw Error('exits');
}
const [p,x,y,z]=[26041n,6513n,15418650n,22351116598850n];
if(4n*x*y*z!==p*(x*y+x*z+y*z))throw Error('fraction');
console.log(boxes);

```
