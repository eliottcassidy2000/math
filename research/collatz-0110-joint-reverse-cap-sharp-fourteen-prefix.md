# A sharp affine height fence in the joint 0110 inverse test

The [least-gap target-adjacency chart](./collatz-0110-split-target-adjacency-one-residue.md), after the [paired descent trim](./collatz-0110-fifth-split-double-descent-to-depth-30.md), has t=8s, a minimum m=25339+196608s and a second mandatory odd site p=45217+393216s. It has no cycle site in the open gap (x,x+4096), where x=33913+294912s. For every hypothetical positive cycle of this chart, square-marked or not, its largest odd site satisfies

    max odd site ≥ H(m) = (8388608 m − 17216573)/1594323.

In particular it is greater than 5.26m. The certificate uses two backward words of length thirteen in the same marked parameter and is sharp as a fourteen-step local test. It is not a bound for general cycles outside this chart.

## Reverse ternary compiler

Assume all odd sites lie in [m,H(m)). Every inverse move is y→(2^a y−1)/3 with a=1,2,3: for a≥4 and y≥m the predecessor is at least (16m−1)/3, already above H(m). Each cycle odd site is a ternary unit. Split the shared parameter by s=3s′+i, i∈{0,1,2}, before each reverse division. Keep only integral predecessors, drop an output divisible by 3 on the entire cylinder, and drop an affine path whenever its whole cylinder is below m, above the cap, or in the forbidden open gap. The shared parameter and the two named sites stay distinct throughout. The replay below is an overapproximation: a retained path may violate a bound on part of its cylinder, which can only make extinction harder.

The joint residue counts through depth thirteen are

    2,4,6,4,7,3,6,9,3,6,3,3,0.

At depth twelve the remaining s residues modulo 3^12 are 103233,79031,42728. The attempted thirteenth minimum-arm predecessors in the slightly loosened chart use the same aggregate exponent 23 (and 13 divisions by 3); their three affine subtraction constants are 15250493,16036925,17216573. Thus the limiting height fence is a named integer comparison, not just the multiplier 2^23/3^13.

## The local threshold is attained as an inverse prefix

At s=42728 mod 3^14, the following two exact reverse words are integral, consist of ternary units, stay in the closed band [m,H(m)], and avoid the open target gap for every nonnegative cylinder parameter:

    from m: 22122221211321
    from p: 21132112113122.

The minimum arm reaches H(m) exactly at its thirteenth inverse step. This proves local sharpness including the constant, without asserting a genuine cycle. Relaxing the original strict cap to H(m)+1/3^13 leaves just this residue by depth fourteen in the overapproximation.

## Standalone replay

```js
function capTest(C, depth,den=1,sub=0){
 const stats=[];const BB=BigInt(C),DD=BigInt(den),maxA=3;let cur=[{B:25339n,M:196608n,T:33913n,U:294912n, addr:0, p:[[25339n,196608n,""]],q:[[45217n,393216n,""]]}];
 const paths=(ls,i,B,M,T,U)=>{
   const result=[];for(const [y,Y,w] of ls){const y0=y+Y*i, y1=3n*Y;for(let a=1;a<=maxA;a++){
     const f=2n**BigInt(a), n=f*y0-1n;if(n%3n)continue;
     const x=n/3n,X=f*y1/3n;if((x%3n===0n&&X%3n===0n)||(x<B&&X<=M)||(DD*x>=BB*B-BigInt(sub)&&DD*X>=BB*M))continue;
     if(X===U&&x>T&&x<T+4096n)continue;
     result.push([x,X,w+a]);
   }}return result;
 };
 for(let j=1;j<=depth;j++){
   const next=[];let maxW=0;for(const {B,M,T,U,addr,p,q} of cur)for(let i=0n;i<3n;i++){
     const L=B+M*i,S=3n*M,R=T+U*i,V=3n*U;const P=paths(p,i,L,S,R,V);if(!P.length)continue;
     const Q=paths(q,i,L,S,R,V);if(!Q.length)continue;
     next.push({B:L,M:S,T:R,U:V,addr:addr+Number(i)*3**(j-1),p:P,q:Q});maxW=Math.max(maxW,P.length*Q.length);
   }
   cur=next;stats.push([j,cur.length,maxW,cur.length<=10?cur.map(x=>x.addr):null]);if(!cur.length||cur.length>200000)break;
 }
 return stats;
}
const a=capTest(8388608,14,1594323,17216573);
if(a.map(z=>z[1]).join()!=="2,4,6,4,7,3,6,9,3,6,3,3,0")throw Error("strict fence");
const b=capTest(8388608,14,1594323,17216572);
if(b.at(-1)[3].join()!=="42728")throw Error("opened fence");
const R=42728n,K=3n**14n,m=25339n+196608n*R,M=196608n*K,
      x=33913n+294912n*R,X=294912n*K;
let eq=[];
for(const [i,B,D,W] of [[0,m,M,"22122221211321"],[1,45217n+393216n*R,393216n*K,"21132112113122"]]){
 let b=B,d=D;
 for(let j=0;j<W.length;j++){
  const f=2n**BigInt(W[j]),u=f*b-1n,v=f*d;
  if(u%3n||v%3n)throw Error("integrality");
  b=u/3n;d=v/3n;
  if(b%3n===0n||d%3n||b<m||d<M||!(b<=x&&d<=X||b>=x+4096n&&d>=X))throw Error("marked path");
  if(1594323n*b>8388608n*m-17216573n||1594323n*d>8388608n*M)throw Error("height");
  if(1594323n*b===8388608n*m-17216573n&&1594323n*d===8388608n*M)eq.push([i,j+1]);
 }
}
if(JSON.stringify(eq)!=="[[0,13]]")throw Error("exact contact");
```

This complements the [six-halving square-mark rails](./collatz-fifth-split-exact-square-mark-six-halvings-eight-rails.md). Those force a much higher excursion only on a thin square-mark stratum; the two-word bound here requires no square mark.
