# A quadratic physical gate for Chan–Pak starting boards

[Positive bank gluing](https://github.com/eliottcassidy2000/math/blob/af1ec02231873f8b5c0feab6cd3d3e9aa4ec77b1/research/chanpak_rule90_positive_bank_gluing_not_tournament_20261214.md) can fail the physical maximum test while passing arbitrary finite linear precision. Here we retain the true board's exact total and any prescribed finite number of its largest entries, pass its maximum test and a stronger two-entry test, and still violate a quadratic necessity. The new false board is a coordinatewise congruent perturbation; we do not claim that it also has the previous note's special two-labeling splice form.

## Path insertion with its destination tracked

Let a_v be Hamilton path counts starting at v, H their sum, and suppose all counts are positive and there is more than one vertex. Every v has an in-neighbor, since otherwise Hamilton paths beginning anywhere else could not reach it. For a path beginning at v, move v immediately **after its last in-neighbor** along that path. The succeeding vertex, if any, is an out-neighbor by the choice of last, so the move is legal. The first vertex is now the old second vertex u, necessarily an out-neighbor of v. Recover the original by moving v to the front. Thus
`a_v ≤ Σ_(v→u) a_u`.
In fact this injects each set of paths with first edge v→u into paths starting at that very u.

For the two largest counts A≥B, one of their two vertices loses the edge between them and must pay from the remaining H−A−B weight. Hence `A+2B≤H`, stronger than the maximum bound when B is large. For any subset S of vertices, of total start mass U, multiply each inequality by a_v and sum over S. Each internal edge contributes exactly the product of its two endpoint weights; outward edges contribute at most U(H−U). This gives
`3Σ_(v in S) a_v² + U² ≤ 2HU`.
In particular `3Σ a_v²≤H²`. Equality in the full inequality with positive counts is possible only at order 3: all out-neighbor inequalities would be tight, and summing them around a directed triangle forces no outgoing edge from that triangle to the rest. Positive start counts imply strong connectivity. This is an orientation-free feasibility test on a marked board, not a characterization of the attainable scalars H.

## False boards retaining the heavy coordinates

Use the same genuine one-reversed-arc tournament on n vertices; in decreasing order its heavy entries are P,P/2,…, with P=2^(n−3) and H=2P+1. Fix any desired modulus M and any K≥2. Keep the first K entries exactly; let R=P/2^(K−1). Keep their labels fixed. Below them, replace all but the next entry by their least positive residues mod M, of sum S≤(n−K−1)M. Set that next entry to R+1−S so the total remains exactly H. It too has the correct residue mod M, since the remaining total is fixed. For sufficiently large n, S≤R/8 and the replacement lies between 7R/8 and R, larger than every residue and no larger than the K retained entries. Thus A=P and B=P/2 still pass the pair gate. All entries are positive; every linear read mod M agrees with the genuine board.

The squared contribution of the kept K entries is (4/3)P²−R²/3. The newly concentrated entry alone adds at least (49/64)R². For fixed K,M and large n, this exceeds the quadratic gate by order R², as the gap between H²/3 and (4/3)P² grows only linearly in P. Therefore no tournament realizes the glued vector. For a finite example at order 14 and modulus 7 the positive false board is
`[2048,1024,1002,4,2,1,4,2,1,4,2,1,1,1]`.
It has total 4097 and identical top two entries to the genuine board. But 3Σ a²=18,740,847 > 16,785,409=H². This is a quadratic obstruction that survives keeping the leading measurements exactly; it does not give an absolute shtuka or a proof of the Chan–Pak scalar problem.

Replay: all 33,866 labeled tournaments of orders 2 through 6 (22,890 have all start counts positive), plus 77 retained-prefix false boards at prescribed moduli.

```js

let nCases=0,positive=0;
for(let n=2;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const B=1<<n;
 for(let k=0;k<1<<E.length;k++){
  const out=new Uint8Array(n);E.forEach(([i,j],t)=>{if(k>>t&1)out[i]|=1<<j;else out[j]|=1<<i;});
  const F=new Int32Array(B*n);
  for(let S=1;S<B;S++)for(let i=0;i<n;i++)if(S>>i&1){
   const T=S^(1<<i);if(!T)F[S*n+i]=1;else for(let j=0;j<n;j++)if((T&out[i])>>j&1)F[S*n+i]+=F[T*n+j];
  }
  let A=Array.from(F.slice((B-1)*n));nCases++;
  if(A.some(a=>!a))continue;positive++;
  let H=A.reduce((a,b)=>a+b,0);
  for(let i=0;i<n;i++)if(A[i]>A.reduce((s,a,j)=>s+((out[i]>>j&1)?a:0),0))throw Error("orientation");
  for(let S=1;S<B;S++){
   let u=0,w=0;for(let i=0;i<n;i++)if(S>>i&1){u+=A[i];w+=A[i]**2;}
   if(3*w+u*u>2*H*u)throw Error("quadratic");
  }
 }
}
let boards=0;
for(let K=2;K<=12;K++)for(let M of [2n,3n,7n,8n,28n,98n,1024n]){
 const n=4*K+32,P=1n<<BigInt(n-3),H=2n*P+1n,old=Array.from({length:n},(_,i)=>i<2?1n:1n<<BigInt(i-2)).sort((a,b)=>a>b?-1:a<b?1:0);
 const rem=old.slice(K+1).map(v=>(v-1n)%M+1n),S=rem.reduce((a,b)=>a+b,0n);
 const b=(P>>BigInt(K-1))+1n-S,B=old.slice(0,K).concat(b,rem);
 if(B.some((x,i)=>x<=0n||(x-old[i])%M)||b>old[K-1]||rem.some(x=>x>b)||B.reduce((a,b)=>a+b,0n)!==H)throw Error("splice");
 if(B[0]+2n*B[1]>H||B.reduce((a,b)=>a+3n*b*b,0n)<=H*H)throw Error("physical split");boards++;
}
console.log({nCases,positive,boards});
```
