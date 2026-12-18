# Exact one-return resolution of the cap-291 gap clock

The [cap-291 mandatory clock](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md) gives a largest-gap slope plus bounded error. The one-return error is an explicit **signed carry**, including when several gaps tie for the widest slope.

## Exact formula

Let M=10010, let O⊂[0,M] be the mandatory divided offsets, and take a prime p>M. Put a=p⁻¹ mod M and sort the labeled pairs (k_o,o), with k_o=ao mod M except that k_M=M. The bad macro-indices are (k_o p−o)/M; their circular wrap gap is 1. For each adjacent pair retain both d_i=Δk and c_i=Δo (signed in the displayed order). Let d=max d_i. Then the maximum number of full returns allowed by this prime is exactly

```
C(p) = floor(dp/M) − 1 + 1{some d_i=d has c_i<0}.
```

Indeed the actual gap is g_i=(d_i p−c_i)/M. Here |c_i|<M, c_i≡d_i p mod M, and 0<d_i<M. Thus g_i is either floor(d_i p/M) or its ceiling, with the ceiling exactly when c_i<0. For d_i<d,
ceil(d_i p/M)≤floor(dp/M), since p/M>1. A smaller slope can tie the floor but can never produce the extra return. Taking the maximum over *every* top-slope gap, not an arbitrary representative, proves the formula. The wrap gap cannot win since the gaps between 0 and p−1 sum to p−1 and there are fewer than M−1 of them. The largest allowable number is G−1: the longest open interval between mandatory hits has G−1 consecutive macro-indices. At p>M, at most one optional endpoint can hit in each return, and a return word avoiding that endpoint exists. The formula is for one prime independently, not a simultaneous word for several primes or an actual prime run.

At *every* depth m≥1 the number of feasible phases is exactly Σ_i (g_i−m)_+, including the wrap gap. Its first difference counts the gaps strictly larger than m, and its second difference recovers each exact gap multiplicity. In a fixed admissible residue class, C(p+M)−C(p)=d whenever both arguments are primes greater than M. No uniqueness of the top phase, or restriction to one local witness, is needed.

## Ties matter in the actual wheel

- Among the 2,880 unit classes, **138** have a tie at the top slope, up to **four** top-slope gaps. **25** have both carry signs among those tied gaps.
- At p=10069, the two top-slope gaps have d=280 and signed differences −3500 and +6510. They give gaps 282 and 281. Keeping only the wrong tied gap loses one full return: the true capacity is 281.
- The primes 10139 and 10303 both have floor(dp/M)=407. Their carries differ: capacities are respectively **406** and **407**. Thus the unsigned rounded clock cannot tell whether 407 returns pass.

This refines the [exponential dilation proof](https://github.com/eliottcassidy2000/math/blob/c0446809c23abca05578602d5808747b2b9efdc0/research/weil-gilbreath-hub-sharp-exponential-dilation.md) at its single-prime boundary, not its simultaneous CRT step. The [symmetric-return gauge](https://github.com/eliottcassidy2000/math/blob/34d11b31e02a438b1ae0af3c2fa379cad1afbaa6/research/gilbreath-symmetric-return-gauge-and-exact-shortest-cycles.md) already separates aggregate displacement from guard order. Here it is the sign of the physical offset difference that an aggregate gap loses, just as the [rooted-size atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) retains the named vertex, not merely the fiber size.

## Integer replay

Generate `common` by the mandatory-clock note. The data below use integer comparisons only.

```js
const M0=10010, gcd0=(a,b)=>b?gcd0(b,a%b):a;
function gapData(a){
 const v=common.map(o=>[o===M0?M0:a*o%M0,o]).sort((A,B)=>A[0]-B[0]);
 const D=v.slice(1).map(([k,o],i)=>[k-v[i][0],o-v[i][1]]);
 const d=Math.max(...D.map(x=>x[0])), top=D.filter(x=>x[0]===d);
 return {D,d,top};
}
let ties=0,mixed=0,max=0;
for(let a=1;a<M0;a++)if(gcd0(a,M0)===1){
 const {top}=gapData(a);
 ties+=top.length>1; max=Math.max(max,top.length);
 mixed+=top.some(x=>x[1]<0)&&top.some(x=>x[1]>0);
}
if([ties,mixed,max].join()!=="138,25,4")throw Error("ties");
for(const [p,a,k,c] of [[10069,509,281,281],[10139,5199,407,406],[10303,6047,407,407]]){
 const {D,d,top}=gapData(a);
 for(let q=2;q*q<=p;q++)if(!(p%q))throw Error("not prime");
 if(p*a%M0!==1||Math.floor(d*p/M0)!==k)throw Error("clock");
 const gs=D.map(([j,h])=>(j*p-h)/M0);
 if(gs.some(g=>!Number.isInteger(g))||Math.max(...gs)-1!==c||
    c!==k-1+Number(top.some(x=>x[1]<0)))throw Error("carry");
 if(p===10069&&top.map(x=>x[1]).sort((a,b)=>a-b).join()!=="-3500,6510")throw Error("mixed tie");
}
```
