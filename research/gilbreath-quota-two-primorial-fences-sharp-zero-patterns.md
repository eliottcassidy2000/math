# The two quota prime fences are sharp together as residue conditions

Retain the literal two-level Pascal quota endpoint with even e≥2. Write d=ea+b, where a is the low half-gap and a+b the high half-gap. Use P for the number of repeated endpoints in the [physical model](https://github.com/eliottcassidy2000/math/blob/a79ba1dadc721f263d6d26850927df7559348356/research/gilbreath-one-extra-quota-physical-two-primorial-fences.md), and put A=eQ+1 for the length of the trailing progression in prime points. At every odd prime p, the following are exact conditions for **some admissible residue pair of the stated zero/unit type**:

| Type mod p | Admissible for some pair iff |
|---|---|
| a=0, d=0 | always |
| a=0, d≠0 | p>P+2 |
| a≠0, d=0 | p>A |
| a≠0, d≠0 | p>max(A,P+e) |

In the mixed zero/unit rows all assignments of that type behave alike. In the two-unit row it is an **existential** classification: the ratio a/d=−1 always supplies a valid choice above the threshold; not every ratio does.

## Proof

Take half-offsets from the start of the trailing low run. The offsets are exactly the rectangle j d+i a, −P+1≤j≤0 and 0≤i≤e−1, the partial row −P d+i a for 1≤i≤e−1, the exceptional point −P d−b and the trailing progression 0,a,…,eQ a. Doubling all offsets changes no answer at an odd prime. This is the same physical chart as the [rectangular prime fence](https://github.com/eliottcassidy2000/math/blob/dedd216775c2209df4d567c742abf09a7e251570/research/gilbreath-quota-rectangular-prime-fence.md).

If a=0 and d is a unit, the union is precisely P+2 consecutive multiples of d. If d=0 and a is a unit, the rectangle, partial row and extra point ea are inside the trailing progression, which has A consecutive multiples of a. These give the two mixed cases. If both are units, the trailing progression excludes p≤A and the rectangular fence (including its boundary row) excludes p≤P+e.

For sharpness in the latter case take d=1 and a=−1. The rectangle and partial row then fill the integer interval [−P−e+1,0]; the trailing run fills [−eQ,0]; the exceptional point is −P−e−1. Their union has at most max(P+e,A)+1 points. The two quantities P+e and A are odd: Q is even, e is even, and P=Q((Q+m)/e−1)+1. Thus any odd prime larger than their maximum is strictly larger than this point count. That proves sufficiency while keeping the physical initial pulse.

Consequently one can impose **no unnecessary divisibilities at any relevant odd prime**, simultaneously by CRT. Choose a=0 exactly for p≤A, and d=0 exactly at relevant p≤P+2 or A<p≤P+e; for each row of the table choose compatible residues. Only primes up to the number of positions are relevant, and 2 is automatically avoided. Lift a,d independently by the CRT modulus to positive values with d>ea, giving b>0. This does not minimize their actual sizes simultaneously and is not an unconditional occurrence theorem for consecutive primes.

The shared CRT choice, the separate truncated sheets, and the retained first pulse are all essential to the conclusion. The pure low fence and the new joint divisibility statement say nothing about arbitrary parity lifts.

~~~js

const prime=p=>{if(p<2)return false;for(let k=2;k*k<=p;k++)if(p%k===0)return false;return true;};
const mod=(x,p)=>(x%p+p)%p;
function ok(Q,m,p,a,d){
 let e=m&-m,n=Q*Q+m*Q+e,P=n/e-Q,b=d-e*a,x=0,H=new Set([0]);
 for(let i=0;i<n;i++){
  const high=(i===0)!==(i<e*P&&(i+1)%e===0);
  x=mod(x+a+(high?b:0),p);H.add(x);
 }
 return H.size<p;
}
let checks=0;
for(const Q of [4,8,16,32])for(let m=2;m<Q;m++){
 const e=m&-m;if(e<2)continue;const P=(Q*Q+m*Q+e)/e-Q,A=e*Q+1;
 for(let p=3;p<200;p+=2)if(prime(p)){
  const pred=[p>P+2,p>A,p>Math.max(A,P+e)];
  const wit=[ok(Q,m,p,0,1),ok(Q,m,p,1,0),ok(Q,m,p,-1,1)];
  if(String(wit)!==String(pred))throw Error([Q,m,p,pred,wit]);
  for(let c=1;c<p;c++)if(ok(Q,m,p,c,1)&&!pred[2])throw Error("low nonzero ratio");
  checks++;
 }
}

~~~
