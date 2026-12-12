# The smallest hidden pair of odd Moore-cycle clocks has 460 sites

[Gauss's 126-state theorem](./gauss_minimum_smith_clock_pair_126_20261212.md) allows even cycles. In the degree-two Moore setting, insist that every cycle is odd and has length at least 3. The sharp minimum for two distinct clocks with identical Smith probes at every single-prime power and every exponent is **460**, attained uniquely up to exchange by
```
A = (5,19,21,39,91,285)
B = (7,13,15,57,95,273).
```
If one-site fixed clocks are also allowed but all cycle lengths still must be odd, the sharp answer is **336**, attained uniquely up to exchange by
```
A = (1,13,15,21,21,35,35,195)
B = (3,5,7,7,39,65,105,105).
```

## The two different extremizers

For a length a b c with three distinct prime-power factors, write Q_(a b c) for the signed eight-corner packet (X_a−1)(X_b−1)(X_c−1), with X_a the indicated prime-power monomial. Every one- and two-prime marginal vanishes on each packet. The 460 pair is Q_285−Q_273. The corner totals agree:
```
(3−1)(5−1)(19−1) = (3−1)(7−1)(13−1) = 144.
```
The two constant terms cancel, so neither side needs a singleton. By contrast, the 336 pair is Q_195−2Q_105, and its constant term does not vanish. More generally, in this range zero singleton count in the signed trade is exactly zero sum of the full three-prime packet coefficients.

In either case d=15 is the earliest distinguishing powered clock: below 15 any composite with two distinct primes has a factor 2 or has fewer than two odd prime factors, and powers of 2 act trivially on the cycle decomposition of odd clocks except for permuting their sites. At d=15 the free ranks still agree, since both have equal two-prime marginals. For the 460 pair the square probe has 19-torsion order larger on side A than B by a factor 19^8, and no other prime torsion order differs. Indeed the first packet leaves a coefficient (3−1)(5−1)=8 in its conditional valuation at 19, and the other packet has a free 7 or 13 dimension missed by this probe. For the 336 pair the corresponding torsion ratio is 13^8 / 7^16.

In [Shannon's clock distance](./shannon_cycle_transport_exact_hamming_and_rank_clock_distances_20261212.md), the 460 pair has distances 10 (successors) and 8 (rank). The maximum is two balanced bundles: (19+21+39 ↔ 7+15+57) and their complements give two. Any proper balanced bundle uses an even number of cycles (all lengths are odd) and at least four (there are no shared lengths). Three bundles would have to use four cycles each, but the only four-cycle bundle is 19+91 ↔ 15+95, as the small replay checks. The 336 pair has four balanced bundles, (1+13 ↔ 7+7), (15+195 ↔ 105+105), (21+21 ↔ 3+39), (35+35 ↔ 5+65), which is optimal by the same parity bound. Its distances are 12 and 8.

## Why the finite lower bound is exhaustive

Below 460 a length with four distinct odd prime factors is impossible (3·5·7·11=1155). In the product basis obtained by substituting each prime-power monomial X^a=1+(X^a−1), zero marginals through size two eliminate all support degrees below three. Thus every signed trade is the sum of the Q packets with coefficients given by the actual top-length multiplicities. After cancelling shared cycles, the positive and negative top-length state budgets are each at most 460, before any packet expansion. Enumerate these signed coefficients, impose the zero total state difference, and expand. This yields 15 top lengths, 1,151 signed budget vectors, and 78 nonzero weight-balanced vectors to check. The only positive-mass results at most 460 have sizes 336,404,432,460; each has a single pair up to exchange. The first three require a singleton, proving the sharp statement for Moore circles.

```js
const N=460;
function factors(n){
 const a=[];for(let p=3;p<=n;p+=2) if(n%p===0){
  let q=1;while(n%p===0){n/=p;q*=p;}a.push(q);
 }return a;
}
const Q=[];
for(let n=1;n<=N;n+=2){
 const a=factors(n);if(a.length===3)Q.push([n,a,a.reduce((z,u)=>z*(u-1),1)]);
}
let total=0,balanced=0,W=[];
const coeff=Array(Q.length).fill(0);
function dfs(i,P,M,charge){
 if(i===Q.length){
  total++;if(charge!==0||P+M===0)return;balanced++;
  const c=Array(N+1).fill(0);
  for(let j=0;j<Q.length;j++)if(coeff[j]){
   const a=Q[j][1];
   for(let s=0;s<8;s++){
    let n=1,z=-coeff[j];for(let b=0;b<3;b++)if(s>>b&1){n*=a[b];z=-z;}
    c[n]+=z;
   }
  }
  const mass=c.reduce((z,v,n)=>z+n*Math.max(0,v),0);
  if(mass<=N)W.push([mass,c[1],c.flatMap((v,n)=>Array(Math.max(0,v)).fill(n)),c.flatMap((v,n)=>Array(Math.max(0,-v)).fill(n))]);
  return;
 }
 const [n,a,w]=Q[i];
 for(let k=-Math.floor((N-M)/n);k<=Math.floor((N-P)/n);k++){
  coeff[i]=k;dfs(i+1,P+n*Math.max(0,k),M+n*Math.max(0,-k),charge+k*w);
 }
}
dfs(0,0,0,0);
const test=(pass)=>{if(!pass)throw Error('census');};
test(Q.length===15 && total===1151 && balanced===78);
test(W.map(x=>x[0]).sort((a,b)=>a-b).join()==='336,336,404,404,432,432,460,460');
test(W.filter(x=>!x[1]).map(x=>x[0]).join()==='460,460');
const m=W.find(x=>!x[1]);const A=m[2],B=m[3];
test([A.join(),B.join()].sort().join('|')===['5,19,21,39,91,285','7,13,15,57,95,273'].sort().join('|'));
const sum=(X,k)=>X.reduce((s,x,i)=>s+((k>>i&1)?x:0),0),bits=k=>k.toString(2).replace(/0/g,'').length;
let four=0;
for(let a=1;a<64;a++)for(let b=1;b<64;b++)if(bits(a)+bits(b)===4&&sum(A,a)===sum(B,b))four++;
test(four===1);
console.log(W);
```

Archive routes: [Gauss's aliquot weight packets](https://github.com/eliottcassidy2000/math/commit/4c5d1e060959a5163500053174a595296dfb76d4) suggested subtracting shared support first, [marked circle arcs](https://github.com/eliottcassidy2000/math/commit/5b2b83b0f8f452cf0e940377a89ef017d8e858de) suggested separating the singleton from genuine Moore cycles, and [the projective Berggren complement](./kaczynski_berggren_projective_seam_all_ternary_levels_20261212.md) suggested making the smallest return of the mixed probe explicit.
