# The first live Gilbreath wheel is 137: a synchronous two-arm proof

The [cap-16 live band at 99,991](https://github.com/eliottcassidy2000/math/blob/823ba0ae858c14c1085fc0e88b064401f7d65ffc/research/gilbreath-live-pascal-band-wheel-131-zero-toll.md) has 57 sites, [9533,9590), after 108 proposed appends. Previous work exhibited a zero-toll history surviving through 131 but did not decide all alternatives at 137. [Euler's cap boundary](https://github.com/eliottcassidy2000/math/blob/1897683d93a7f1c307d7615926f8ddab97a5341b/research/euler-gilbreath-wheel137-197-live-band-boundary.md) rules out every cap-16 path at 199, which is a different issue. Keep the fixed 57-site band and count its smallest number of ones among wheel-eligible histories:

| Odd wheel ending at | Exact minimum |
|---|---:|
| 131 | 0 |
| 137, 139, 149, 151 | 1 |
| 157, 163, 167, 173 | 2 |
| 179, 181, 191, 193 | 3 |
| 197 | 4 |

In particular 137 is the first prime that raises this live toll, not just the first to block a particular witness. This does not yet pay the full incoming integer debt (14 guaranteed ones) or extend the complete staircase.

## Why a 57-equation parity bank becomes two path arms

Use the reversing convention of the original phase decoder: coefficient c_k is chronological gap parity h_(107-k), with c_k=0 for k>=108. The residue interval of the band mod 128 is 61 through 117. Fix a proposed pattern of output bits on the band, and XOR it with the fixed v_108 bits to obtain the desired Pascal evaluations.

The 54 rows 64,...,117 are consecutive starting at the dyadic seam. For row 64+r (0<=r<54), the evaluation is the Pascal sum over j subset r of c_j+c_(64+j). Invert this 54-by-54 triangular Pascal matrix over F2; its own inverse is itself. The first 44 coefficients of the inverse therefore prescribe **h_i XOR h_(64+i)** for i=0,...,43. The last ten prescribe h_54,...,h_63. The first three original rows, 61,62,63, are the only remaining independent syndrome checks. They involve only chronological times >=44, since their coefficient indices are all below 64.

The resulting path problem has two synchronized arms of 44 cap-16 wheel edges. The gap between arms has 20 transitions; its final ten parities are fixed. Guess the starting vertex at time 64 among reachable wheel positions. Work backward for the middle bridge, retaining its three-bit syndrome, and forward through the two arms, retaining the second arm's three-bit syndrome. At each paired step require the prescribed XOR. Accept iff the time-44 vertex can connect to the time-64 vertex through a middle bridge whose syndrome completes the target. This is exact: every path gives one pair of arms and its bridge, and every accepted state gives a common wheel path. No enumeration of 2^51 possible zero-pattern histories is necessary.

For wheel 137 and zero target, only 27 possible time-64 anchors are tested after the trivial length trimming, and 13,482 forward pair states survive the recorded transitions. The test excludes zero. A one at relative site 2 and zeros elsewhere is feasible. For 151 a one at relative site 9 is feasible; by monotonicity this proves the full one-toll interval. For 157 all 57 one-site patterns fail; the two-site pattern [50,55] survives through 173. For 179 all 1,596 two-site patterns fail as well; the three-site pattern [4,9,34] is feasible at 193. At 197 all 29,260 three-site patterns fail (with graph and middle-bridge tables cached); monotonicity and the double scan also exclude every smaller toll there. The four-site output [2,9,27,36] has a legal wheel-197 path, so four is exact and cannot pay the required 14 even at the strongest wheel that still has a path. The DP can reconstruct an actual marked path for each feasible syndrome; independent forward evaluation of the returned paths verified exactly the following nonzero sites and eligible ending positions:
```
131 []       -> 101399
137 [2]      -> 101221
151 [9]      -> 101221
157 [2,11]   -> 101209
173 [50,55]  -> 101209
197 [2,9,27,36] -> 101207
```
These are eligible endpoints, not a claim of consecutive primes or even primality at every marked point.

Archive links: [the dyadic Collatz rung fibers](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) emphasize aligning actual paths rather than matching marginal residues; [the BSD two-chart gluing](https://github.com/eliottcassidy2000/math/blob/c98b6dd338a59878760f19682743cd0d457abd3d/research/shannon-bsd-residue-tree-greedy-two-chart-flow-three-chart-matching.md) retains the named seam and one common witness; [the four-interval Gilbreath compiler](https://github.com/eliottcassidy2000/math/blob/1b386e70dd7eafa26f342569f8fb2956333d0ff0/research/gilbreath-five-unit-all-wheel-constant-interval-compiler.md) likewise uses the marked period rather than an unmarked phase count.

## Replay

Use primes, diagonal, and hybrid from the linked [adaptive integer-debt replay](https://github.com/eliottcassidy2000/math/blob/9d418d4669b98497fde7b9db71926b5948d41600/research/euler-gilbreath-adaptive-staircase-integer-debt.md). Then run:

```js
function syndromeData(){
 const [q,A]=diagonal(100000),H=16,r=hybrid(A,H),V=Uint8Array.from(A,a=>a&1);
 const t=r.h,l=r.bands.at(-1)[1],u=A.length;if(q!==99991||t!==108||l!==9533||u!==9590)throw Error('band');
 for(let i=0;i<t;i++){let a=0;for(let j=0;j<V.length;j++){const b=V[j];V[j]=a;a^=b;}}
 const x=Array.from(V.slice(l,u)),v=x.slice(3),mu=Array.from({length:108},(_,t)=>[61,62,63].reduce((a,r,j)=>a|((((107-t)&r)===107-t?1:0)<<j),0));
 for(let k=1;k<64;k*=2)for(let j=0;j<v.length;j++)if(j&k)v[j]^=v[j^k];
 return {paired:v.slice(0,44).reverse(),fixed:v.slice(44).reverse(),mu,target:x[0]+2*x[1]+4*x[2]};
}
function solve(p,{paired,fixed,mu,target}){
 const W=primes(p).slice(1),X=[49995];
 for(let z=49996;z<=49995+108*16;z++)if(W.every(p=>(2*z+1)%p)){if(z-X.at(-1)>16)break;X.push(z);}
 const n=X.length,E=X.map((x,i)=>{let A=[];for(let j=i+1;j<n&&X[j]-x<=16;j++)A.push([j,(X[j]-x)&1]);return A;});
 const F=Array.from({length:n},()=>[]);for(let i=0;i<n;i++)for(const [j,b] of E[i])F[j].push([i,b]);
 let C=new Set([0]);for(let k=0;k<64;k++)C=new Set([...C].flatMap(i=>E[i].map(q=>q[0])));
 let count=0,states=0;const reach=[];for(const z of C){if(z+44>=n)continue;count++;
  const M=Array(21);M[20]=new Map([[8*z,null]]);
  for(let k=19;k>=0;k--){const m=new Map();for(const [v] of M[k+1]){for(const [j,b] of F[v>>3]){
    if(k>=10&&b!==fixed[k-10])continue;const e=(j<<3)|((v&7)^(b?mu[44+k]:0));if(!m.has(e))m.set(e,v);
  }}M[k]=m;}
  if(!M[0].size)continue;
  const Z=Array(45);Z[44]=new Set([...M[0].keys()].map(v=>v>>3));for(let k=43;k>=0;k--)Z[k]=new Set([...Z[k+1]].flatMap(v=>F[v].map(r=>r[0])));
  if(!Z[0].has(0))continue;
  const T=Array(45),init=z*8;T[0]=new Map([[init,null]]);
  for(let k=0;k<44;k++){
   const next=new Map();for(const [key] of T[k]){
    const i=Math.floor((key>>3)/n),j=(key>>3)%n,s=key&7;
    for(const [a,b] of E[i])if(Z[k+1].has(a))for(const [c,d] of E[j])if(c+43-k<n&&(b^d)===paired[k]){
     const v=((a*n+c)<<3)|(s^(d?mu[64+k]:0));if(!next.has(v))next.set(v,key);
    }
   }T[k+1]=next;states+=next.size;if(!next.size)break;
  }
  if(!T[44]?.size)continue;
  for(const key of T[44].keys()){
   const i=Math.floor((key>>3)/n),s=key&7;let v=(i<<3)|(s^target);
   if(!M[0].has(v))continue;
   const A=[],B=[],D=[];let m=key;
   for(let k=44;k>=0;k--){const j=m>>3;A.push(X[Math.floor(j/n)]);B.push(X[j%n]);m=T[k].get(m);}
   for(let k=0;k<=20;k++){D.push(X[v>>3]);v=M[k].get(v);}
   const path=[...A.reverse(),...D.slice(1),...B.reverse().slice(1)];
   return {count,states,n,path,history:path.slice(1).map((p,i)=>(p-path[i])&1).join("")};
  }
 }
 return {count,states,n,path:null};
}
function flip(d,b){d={paired:d.paired.slice(),fixed:d.fixed.slice(),mu:d.mu,target:d.target};if(b<3){d.target^=1<<b;return d;}const i=b-3;for(let k=i;k<=53;k++)if((k&i)===i){if(k<44)d.paired[43-k]^=1;else d.fixed[53-k]^=1;}return d;}
const D=syndromeData(),P=solve(137,D);
if(P.path||P.states!==13482||P.count!==27||!solve(131,D).path)throw Error("zero");
for(const [p,I] of [[137,[2]],[151,[9]],[157,[2,11]],[173,[50,55]],[193,[4,9,34]],[197,[2,9,27,36]]]){
 let d=D;for(const k of I)d=flip(d,k);const r=solve(p,d);
 if(!r.path||r.path.length!==109)throw Error("positive "+p);
}
for(let i=0;i<57;i++){
 if(solve(157,flip(D,i)).path)throw Error("single at 157");
 for(let j=i+1;j<57;j++)if(solve(179,flip(flip(D,i),j)).path)throw Error("double at 179");
}

// Optional longer exhaustive check at the final nontrivial wheel:
let triples=0;
for(let i=0;i<57;i++)for(let j=i+1;j<57;j++)for(let k=j+1;k<57;k++){
 if(solve(197,flip(flip(flip(D,i),j),k)).path)throw Error("triple at 197");
 triples++;
}
if(triples!==29260)throw Error("triple count");
```
