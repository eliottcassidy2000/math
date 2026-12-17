# A weighted time cover sharpens the sixteen-runner shape bound

For a putative sixteen-runner counterexample the normalized ellipsoid shape factor is **less than 0.44016**, improving the [integer-lap pocket bound 0.4434](https://github.com/eliottcassidy2000/math/blob/316eda150006b32481c8460f21c0e0fcb8c7aa1e/research/lonely-runner-sixteen-first-lap-integer-pocket-fence.md). The improvement is not another estimate on the first connected slow interval. It comes from simultaneous coverage of **22 named times on many laps**, with an exact multiplicative price for each time. Assuming the lower cases as in the [flag calculation](https://github.com/eliottcassidy2000/math/blob/2a9924cedca1f7e1a2665d4363835eb446efb2ff/research/lonely-runner-sixteen-largest-speed-ellipsoid-flag-bound.md), the log product bound is then below 495.118 (previous first-lap bound 495.249). The 92-prime target **does not change**.

## The weighted cover

Use normalized time x=Mt, where M is the largest speed, and let the 14 other normalized speeds be s_i. In the zero-axis region with max s_i≤3/5, the shape factor is R=15∏φ(s_i), with φ(s)=s^(1/15)/(1+s) and maximum φ_0 at s=1/14. Choose positive rational numbers c_x≥1 for a set of times x where the speed 1 is safe, so that every single speed s∈(0,3/5] obeys

    φ(s)^15 ∏_{x : ||xs|| < 1/16} c_x ≤ φ_0^15.

A counterexample needs at least one of the 14 speeds to be bad at every selected time x. Multiplying the individual inequalities gives

    R^15 ≤ 15^15 φ_0^210 / ∏_x c_x.

This is a multiplicative set-cover certificate: a time may be paid twice, but no time may go unpaid. The [observation/gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes aggregate capacity from the coverage of named slots. The concrete transfer is from [private-time pruning](https://github.com/eliottcassidy2000/math/blob/10a87f48f9844256c008096cad4e512771d51480/research/lonely-runner-squarefree-prime-gate-private-time-pruning.md): retain the named times, but give each speed a scale-dependent budget rather than allowing it a fixed number of reads. The two non-skew regions remain covered by the [original first-lap estimates](https://github.com/eliottcassidy2000/math/blob/b6a283de0051bb25dabb5071b15b439d476929ab/research/lonely-runner-sixteen-remove-ellipsoid-extremizers-first-lap.md), both of which are below 0.421.

## Exact certificate

Each row (k,w) represents time x=k/8 and multiplier c_x=w/10^9. The breakpoints in speed are (16j±1)/(2k). On each open cell the bad-time set is fixed, and the maximum of φ occurs at the projection of 1/14 to its closure. At a shared endpoint the set of strictly bad times is contained in either neighboring set; being exactly 1/16 away is safe. There are 355 cells. No numerical optimizer is used by the replay.

```js
const B=[[19,1423712722],[38,1648055498],[51,1276983776],[59,1134227968],[60,1014814797],[62,1020005982],[65,1014621635],[67,1038861014],[69,1044079469],[71,1026521849],[78,1023987965],[124,1000781501],[133,1004821784],[135,1001571901],[155,1030688114],[158,1004365460],[166,1010332192],[169,1007124019],[174,1003722037],[177,1002267451],[179,1018459037],[191,1007918956]].map(r=>r.map(BigInt));

const F=1000000000n;
const lt=([a,b],[c,d])=>a*d<c*b, eq=([a,b],[c,d])=>a*d===c*b;
const cmp=(a,b)=>lt(a,b)?-1:lt(b,a)?1:0;
const phi15=([a,b])=>[a*b**14n,(a+b)**15n],m=[1n,14n];
const mul=([a,b],[c,d])=>[a*c,b*d];
let E=[[0n,1n],[3n,5n]];
for(const [k,w] of B){
 if(w<F||2n*(k%8n)<1n||2n*(k%8n)>15n)throw Error("grid");
 for(let j=0n;16n*j<=2n*k+1n;j++)for(const e of [-1n,1n]){
  const p=[16n*j+e,2n*k];
  if(lt(E[0],p)&&lt(p,E[1]))E.push(p);
 }
}
E=E.sort(cmp).filter((p,i,a)=>!i||!eq(p,a[i-1]));
let rows=0;
for(let i=1;i<E.length;i++){
 const L=E[i-1],R=E[i],s=[L[0]+R[0],L[1]+R[1]];
 let Q=[1n,1n];
 for(const [k,w] of B){
  let n=2n*k*s[0],d=s[1],r=n%(16n*d);
  if(r<d||r>15n*d)Q=mul(Q,[w,F]);
 }
 const best=lt(m,L)?L:lt(R,m)?R:m;
 if(lt(phi15(m),mul(Q,phi15(best))))throw Error("bad cell "+i);
 rows++;
}
const CW=B.reduce((q,[k,w])=>mul(q,[w,F]),[1n,1n]),p0=phi15(m),T=[44016n,100000n];
const left=[15n**15n*p0[0]**14n,p0[1]**14n];
if(!lt(left,mul(CW,[T[0]**15n,T[1]**15n])))throw Error("global estimate");

if(rows!==355)throw Error("cells");
const Kinv=[12695029890685690413859209216000000000000n,233570089n];
const bnd=mul([Kinv[0]**15n,Kinv[1]**15n],[T[0]**30n,(15n*T[1])**30n]);
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1};
let d=720720n;
for(let n=17;n<=509;n++)if(prime(n))d*=BigInt(n);
if(!lt([d*d,1n],bnd)||!lt(bnd,[(521n*d)**2n,1n]))throw Error("gate bracket");
```

The timing inequality is unconditional. Using it for the lattice product bound retains the earlier conditional flag step. Neither the sixteen-runner conjecture nor the prime-divisibility gates are established here.
