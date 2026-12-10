# Erdős #7: the shallow-tower exclusion extends through 32 later primes

2026-12-10. Improves the [31-later-prime shallow-tower certificate](https://github.com/eliottcassidy2000/math/commit/c0dfdcabbea4c865f926f8a512abab1f98e7507e) by using a finer distortion schedule. No new structural assumption enters. If the period (Q) of a hypothetical distinct odd cover has (v_3(Q)\le2) and (v_5(Q)\le1), it has at least **33 distinct prime factors at least 7**. Including 3 and 5 by the known (45\mid Q) criterion cited in the preceding proof gives **at least 35 total primes**. As before, powers at all later primes are unrestricted.

The earlier proof reduces to the first (m) primes at least 7 by stochastic monotonicity with schedules indexed by prime position. Its equal-cap hinge and tail argument are unchanged. Search over thousandths of the distortion parameters was used only to find a schedule: the entire final inequality is certified by exact nonnegative integer arithmetic below. For the first 32 later primes the total upper bound, with each term rounded up and with all discarded tail probability charged by its full first moment, is **0.9967871046**. Thus supports of size up to 32 fail. This is not an exclusion of deeper 3- or 5-towers or of arbitrarily many later primes.

## Exact replay

~~~javascript
const P=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149];
const d=[333,300,333,250,333,363,286,400,334,400,381,348,392,414,400,364,457,444,411,391,410,500,480,471,453,445,500,500,493,500,500,500];
const E=8, M=100000, W=10n**10n;
const lines=[[42n,17n,16n],[39n,14n,16n],[23n,6n,16n],
 [20n,5n,17n],[14n,3n,17n],[6n,1n,17n]];
let V=new Map([[1,1n]]), D=1n, A=1n, B=1n, sum=0n;
const rows=[];
for(let i=0;i<P.length;i++){
 const p=BigInt(P[i]), h=BigInt(d[i]), c=1000n-h;
 let kept=0n, score=0n;
 for(const [j,prob] of V){
  const x=BigInt(j);kept+=x*prob;
  let top=0n;
  for(const [a,b,u] of lines){
   const l=u*(1000n*a*x-b*h*(p-1n));
   if(l>top)top=l;
  }
  score+=prob*top;
 }
 const missing=A*D-kept*B;
 if(missing<0n)throw Error('tail');
 const num=score*B+672000n*missing;
 const den=D*B*272n*c*(p-1n);
 const up=(W*num+den-1n)/den;
 sum+=up;rows.push([P[i],up.toString(),sum.toString()]);
 const N=new Map();
 const w=[(c*p-1000n)*p**BigInt(E)];
 for(let e=1;e<=E;e++)w.push(1000n*(p-1n)*p**BigInt(E-e));
 for(const [j,v] of V)for(let e=0;e<=E;e++){
  const y=j*(e+1);
  if(y<=M)N.set(y,(N.get(y)??0n)+v*w[e]);
 }
 V=N; D*=c*p**BigInt(E+1);
 A*=c*(p-1n)+1000n; B*=c*(p-1n);
}
if(sum>=W)throw Error('over budget');
if(sum!==9967871046n)throw Error('unexpected total');
console.log(rows.at(-1));

~~~

The last row is `[149,"62881631","9967871046"]`. The strict margin is `32128954/10^10`. This schedule does not give a subunit certificate for 33 later primes; a different numerical or structural improvement is needed there.
