# A fixed wheel does not rule out dyadic right-edge mass collapse

This extends [Riemann's synthetic dyadic example](https://github.com/eliottcassidy2000/math/blob/80508253cee327f61f9c111b6a0c1fb29283cced/research/riemann-gilbreath-binary-tail-dyadic-mass-collapse.md) and tests the scope of the moving binary-tail aperture. Two distinctions matter: a wheel-admissible pattern is not a consecutive-prime pattern, and this obstruction is for each fixed wheel, with an amplitude bound that depends on the wheel.

## Exact mass in the original example

For N=2^k and 0<=r<N, Riemann's polynomial z^r/(1+z)^(r+1), truncated at N+r, has a 1 in position r+j iff j & r=0, by the binomial parity identity. Consequently its mass is 2^(k-popcount(r)) at *every* time, not just at dyadic milestones. Exactly binom(k,t) times have mass 2^(k-t). Mass is not monotone: as r crosses a power of two the weight can rebound sharply.

## Return to the other level instead

Let N=2^k>=2 and use the positive half-gap word
```
B (N times), B+1, B (N-1 times), then B+K,
```
where K>=4. Before the last gap, all first differences are binary. The initial right edge at depth one after B+1 is an N-term string of ones. The return to B injects another first-difference 1: it changes F(z)=1/(1+z) to (1+zF(z))/(1+z)=1/(1+z)^2, with truncations at the current edge length. Each of the next N-2 copies of B contributes a zero first-difference and multiplies the edge by z/(1+z). Just before the last gap, the edge from depth one is therefore
```
z^(N-2)/(1+z)^N = z^(N-2) + z^(2N-2)   (mod z^(2N-1)).
```
The two ones remain at those exact indices, regardless of N. The final first difference is K; it passes the two ones, one unit of descent at each, and exits at K-2>1. Until then every normalized apex at depth at least one is binary.

## Finite wheels

Take any finite wheel of primes, let P be the product of its odd primes (1 if there are none), take B=P, and choose K>=4 divisible by P. Convert half-gaps to actual gaps by multiplication by two. From an odd start a with gcd(a,P)=gcd(a+2,P)=1, the visited residues are *only* a or a+2 modulo P: all gaps except the unique B+1 are multiples of P. Such an a exists by CRT; each odd prime forbids only 0 and -2. In particular a=-1 mod P, odd, works. This proves simultaneous fixed-wheel admissibility for arbitrarily large N using the same three half-gap heights. The special wheel {2,3} already gives half-gaps {3,4,9} and terminal normalized value 4.

The wheel sees only the two residue shores; the direction and timing of the transition carry the nonbinary failure. This does not show that the listed endpoints are prime, that successive endpoints are successive wheel survivors, or that the entire tape can be retained at a uniform amplitude while the wheel grows. Those are essential gaps between this test and the actual conjecture.

## Replay
```js
function edge(g){
  let e=[];
  for(let y of g){
    e=e.map(a=>{const x=y;y=Math.abs(y-a);return x});
    e.push(y);
  }
  return e;
}
for(let n=2;n<=128;n*=2){
  const g=[...Array(n).fill(3),4,...Array(n-1).fill(3)];
  const one=edge(g).slice(1).flatMap((x,i)=>x?[i]:[]);
  if(String(one)!==String([n-2,2*n-2])||edge([...g,9]).at(-1)!==4)throw Error(n);
  for(let r=0;r<n;r++){
    const a=edge([...Array(n).fill(2),1,...Array(r).fill(1)]).slice(1);
    const w=2**(Math.log2(n)-r.toString(2).replace(/0/g,"").length);
    if(a.reduce((s,x)=>s+x,0)!==w)throw Error([n,r]);
  }
}
```
