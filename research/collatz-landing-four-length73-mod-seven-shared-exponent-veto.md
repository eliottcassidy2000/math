# Landing 4: a length-73 reverse tape exposes an odd shared-prime conflict

**Result for one tape, not a depth bound.** In the fixed winning length-(32,32) Collatz family, this length-73 competitor at landing 4 passes the 2-adic and 3-adic square tests. Each of 13 and 41 also permits it separately, even on either exact rung branch. They cannot permit it on the **same seed**: their allowed Pell exponents disagree modulo seven. No table-seam condition is used.

The crown's two-shadow proof requires both shores to use one fixed overlap, and the [Gilbreath parity-box proof](https://github.com/eliottcassidy2000/math/blob/4a183928b3f33686d4ddc989a4650a94849884ec/research/gilbreath-four-five-input-parity-box-actual-wall-199999.md) keeps the middle input fixed. Here the retained state is the odd residue of the **same Pell exponent**, not just its dyadic branch. This complements the [5 and 97 veto at length 67](https://github.com/eliottcassidy2000/math/blob/d1a762132f1696a922355a1e8f7db061e2de3fd1/research/collatz-length67-common-exponent-veto-at-5-and-97.md), whose conflict is dyadic.

## Tape and phases

The fixed winning seed is B−5, with B=(8·3²⁰v_e²+92064214136)/14755320499 and u_e+v_e√6=(1+√6)(5+2√6)^e. Landing 4 is 27B/16−7. Reading the reverse tape below from that landing, 0 means double and 1 means (2x−1)/3:
```
0011101011111110001011011011011000110111111011111111111111111111111111000
```
The raw sum of source and landing is (ca·B/16+co)/3⁵⁴ with the coefficients in the replay. On all rungs k≥7, B/16≡0 mod 8 and the odd raw sum is 1 mod 8. It is 1 mod 3 on the two exhibited ternary exponent classes modulo 1235346792567894. They match the integrality classes and respectively the even and odd [exact rung branches](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md). These ternary classes certify separate prime feasibility only. For the simultaneous veto we relax to the necessary integrality condition e≡1 mod 3 and split by parity, which are the only shared digits between those branches and the 13/41 clocks.

| prime | period | even branch | odd branch |
|---|---:|---|---|
| 13 | 7 | 1,2,3 | 1,2,3 |
| 41 | 42 | 4,28,34 | 7,13,25 |

The second row projects into {0,4,6} modulo 7 on both branches. The first projects to {1,2,3}. The fixed-pair integrality modulus and both ternary/dyadic branch moduli have no factor seven. Consequently CRT allows the separate reads, and the collision modulo seven is a genuine joint veto. This only rejects the displayed word, not all length-73 tapes.

## Integer replay
```js

const P=14755320499n,J=3n**20n,K=92064214136n,U=[5n,2n],S=[1n,1n];
const w="0011101011111110001011011011011000110111111011111111111111111111111111000";
const E=[4920977179n,13043710528n,5666050279n,12298637428n],M=P-1n;
const mod=(a,p)=>(a%p+p)%p,g=(a,b)=>b?g(b,a%b):a;
function inv(a,n){let b=n,u=1n,v=0n;for(a=mod(a,n);b;){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error('inverse');return mod(u,n);}
const mul=([a,b],[c,d],p)=>[mod(a*c+6n*b*d,p),mod(a*d+b*c,p)];
function pow(e,p){let v=U,z=[1n,0n];for(;e;e>>=1n,v=mul(v,v,p))if(e&1n)z=mul(z,v,p);return z;}
function sourceB(e,p){const v=mul(S,pow(e,p),p)[1];return mod((8n*J*v*v+K)*inv(P,p),p);}
let c=-7n,H=1n;
for(const ch of w){c=2n*c-(ch==="1"?H:0n);if(ch==="1")H*=3n;}
const ca=27n*(2n**73n+H),co=c-7n*H;
if(w.length!==73||w[0]!=="0"||H!==3n**54n||ca!==1570297906872156572482074147n||co!==-872412358949962423287420663n||27n*2n**73n>=16n*H)throw Error('tape');
if(mod(co*inv(H,8n),8n)!==1n)throw Error('2-adic square');
const T=1235346792567894n,c3=[512671499778466n,1130344896062413n],d3=3n**32n;
const u=pow(T,d3);if(u[0]!==1n||u[1]!==0n||ca%(27n)!==0n)throw Error('period');
for(let i=0;i<2;i++){const c=c3[i],m=3n*H;
 if(mod(ca*sourceB(c,m)*inv(16n,m)+co,m)!==H||!E.some(e=>mod(e-c,g(M,T))===0n))throw Error('ternary lift');
}
const rows=[];
for(const p of [13n,41n]){
 const Q=new Set(Array.from({length:Number(p)},(_,i)=>String(BigInt(i*i)%p)));
 const N=p===13n?7n:42n, inBranch=[[],[]];
 for(let e=0n;e<N;e++){
  const n=mod(ca*sourceB(e,p)*inv(16n,p)+co,p);
  if(!Q.has(String(mod(n*H,p))))continue;
  for(let i=0;i<2;i++){
   // e = c3[i] on the shared digits with this clock. This also fixes mod 3 on the 41 clock.
   if(mod(e-c3[i],g(T,N))===0n)inBranch[i].push(Number(e));
  }
 }
 // Directly verify period; clock at p=13 as specified for (u,v).
 const v=pow(N,p);if(v[0]!==1n||v[1]!==0n)throw Error('clock period');
 rows.push(inBranch);
}
const want=[[[1,2,3],[1,2,3]],[[4,28,34],[7,13,25]]];
if(JSON.stringify(rows)!==JSON.stringify(want))throw Error(JSON.stringify(rows));
for(let i=0;i<2;i++)if(rows[0][i].some(a=>rows[1][i].some(b=>a%7===b%7)))throw Error('shared residue');

```
