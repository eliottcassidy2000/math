# Opposite prime wheels force opposite marks at every alternating length

[Euler's fixed-period alternating wheel](https://github.com/eliottcassidy2000/math/blob/cb5473247a1d9ff0890eb70ac1b0a3906f532bc6/research/euler-gilbreath-alternating-end-fixed-period-wheel-budget.md) shows that an intermediate prime can reject a named gap while retaining its period. There is a separate **signed** obstruction: at every length 2m≥6, one can choose a,b so the alternating suffix is admissible and *each prime separately* allows an end mark x=b±1, but no single sign works for all primes. This is the exact analogue of the mixed-sign CRT seam: keeping the unsigned support at each prime does not give a common mark.

## Full single-prime signed test

Write S=a+b. In half-gap offsets the 2m suffix primes sit at jS and a+jS, 0≤j<m; the marked predecessor is −b−σ, for σ=±1. For an odd p>m with p∤S, normalize by S and put η=p−m, A=a/S, I=S^(-1) in F_p. A common omitted residue for the two tracks has representations −i and A−j with 1≤i,j≤η. Hence a signed representative δ=j−i of A must lie in [−(η−1),η−1]. The *only* way the predecessor fills this hole is j−1=σ I modulo p. For fixed δ the possible j form the interval

    [1+max(0,δ), η+min(0,δ)].

If its length is at least two, one can choose a hole that survives. At δ=−(η−1), the only j is 1 and it always survives. At δ=+(η−1), j=η and the sign is vetoed precisely when σ I=η−1 mod p. Check all representatives in the displayed range: one surviving choice is sufficient. This recovers Euler's p=m+1 no-veto case and completes the exact intermediate-prime rule.

If p|S and p≥5, at most three occupied classes cannot exhaust the wheel. At p=3 dividing S, the choice a≡1 forces σ=+1: the classes in the suffix are 0,1, and the preceding point 1−σ hits the omitted class 2 for σ=−1. For a≡−1 the forced sign reverses; a≡0 permits both. The CRT obstruction below has no conflict at the binary wheel because the ordinary offsets, unlike the half-gap coordinates, are all even.

## Uniform opposite-sign construction

For m≥3 choose a prime p with m+2≤p≤2m+1 (Bertrand applied to m+1). Set a=1 and choose S>2 so that

    S≡0 mod q for all odd primes q≤2m+1 other than p,
    S^(-1)≡p−m−1 mod p.

These are compatible CRT conditions. Put b=S−1. The suffix is admissible. At p, A=I=η−1 has a unique signed representative because 2(η−1)<p in this range. Its only surviving suffix hole is filled when σ=+1; the minus mark survives. At 3, the plus mark survives and the minus mark fails. All other relevant odd primes divide S and have at least five classes, so they accept both signs. Primes greater than 2m+1 cannot be exhausted by the marked word.

The smallest case already appears with m=3, (a,b)=(1,5): the suffix offsets are 0,1,6,7,12,13. Modulo 3 the predecessor −4 kills the minus mark, whereas modulo 5 the predecessor −6 kills the plus mark. This example uses a smaller S than the uniform all-prime-divisibility construction. Hence a local existential test at every wheel, even with the period and both gap magnitudes fixed, can falsely approve a template. Retain the common sign as a one-bit integral mark.

This is an obstruction to gluing an admissible marked tuple, not a claim about which signed words are consecutive-prime windows or a bound at the prime-2 wall. It is a literal shared sign in the table wedge, the predecessor mark in the alternating comparison tree, and the same distinction between local phase feasibility and global coherence as in the CRT lattice comparisons.

## Replay

423,876 intermediate prime/period/edge/sign fixtures, plus the uniform ladder through m=70.

```js
console.log((()=>{let P=[];for(let j=2;j<210;j++)if(P.every(p=>j%p))P.push(j);
function hits(m,p,S,a,sgn){let T=new Set(),s=m=>Number(m%BigInt(p)),q=BigInt(p);for(let j=0;j<m;j++){T.add(s(BigInt(j)*S));T.add(s(BigInt(j)*S+a));}if(sgn)T.add(s((q*2n-(S-a+BigInt(sgn))%q)%q));return T.size;}
let chk=0;
for(let m=2;m<=34;m++)for(let p of P.filter(p=>p>m&&p<=2*m+1&&p>2))for(let S=1;S<p;S++){
 let inv=1;while((inv*S)%p!==1)inv++;const eta=p-m;
 for(let a=0;a<p;a++)for(let sg of [-1,1]){
  let al=a*inv%p,v=false;for(let delta=-(eta-1);delta<=eta-1;delta++)if((delta+p)%p===al&&(delta!==eta-1||(eta-1-sg*inv)%p!==0))v=true;
  if(v!==(hits(m,p,BigInt(S),BigInt(a),sg)<p))throw Error([m,p,S,a,sg]);chk++;
 }
}
const ladder=[];for(let m=3;m<=70;m++){const p=P.find(p=>p>=m+2&&p<=2*m+1),eta=p-m;let Q=1n;for(const q of P)if(q>2&&q<=2*m+1&&q!==p)Q*=BigInt(q);let t=1n;while((t*Q*BigInt(eta-1))%BigInt(p)!==1n)t++;const S=t*Q;
for(const q of P.filter(q=>q>2&&q<=2*m+1)){if(hits(m,q,S,1n,0)>=q)throw Error("suffix");const pos=hits(m,q,S,1n,1)<q, neg=hits(m,q,S,1n,-1)<q;if(pos!==(q!==p)||neg!==(q!==3))throw Error([m,q,p]);}
 if(m<=12)ladder.push([m,p,String(S)]);
}
return {chk,ladder,small:[3,5].map(p=>[p,hits(3,p,6n,1n,-1),hits(3,p,6n,1n,+1)])};})());
```
