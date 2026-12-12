# At the optimal abelian degree-nine clock the group is forced to be cyclic

The [nine-mark even abelian minimum](https://github.com/eliottcassidy2000/math/commit/3e9c385cf6c2a37967dc7d25af911718826275d7) is 80. At that order a nine-mark Sidon set exists **only** in the cyclic group. Combined with [Euler's eight-completion census](https://app.slack.com/archives/C0CR5PHT4LR/p1797038539329209), there is exactly one affine geometry, the Bose–Chowla geometry, among all abelian address groups attaining that order.

The possible 2-Sylow groups are \(C_{16},C_8\times C_2,C_4\times C_4,C_4\times C_2^2,C_2^4\). The last has 15 nonzero involutions, more than the seven missing differences allowed. The preceding one is ruled out by [the Walsh occupancy obstruction](https://github.com/eliottcassidy2000/math/commit/a9b4e18fc096abcee54f57ab74fa7c2ba3608dc3). The remaining noncyclic groups are \(C_{40}\times C_2\) and \(C_{20}\times C_4\).

Any nine-mark Sidon set in either group must use a difference of full order (40 or 20), since there are more than seven elements of that order. Translate the tail of that difference to zero and use an automorphism to send it to \((1,0)\). In \(C_{40}\times C_2\), full order means the first coordinate is a unit, so scale it to one and use the parity homomorphism to shear the second coordinate to zero. In \(C_{20}\times C_4\cong C_5\times C_4^2\), full order means a nonzero \(C_5\) coordinate and a primitive vector mod 4. Scale the first, then use an invertible \(2\times2\) matrix over \(\mathbb Z/4\) to send the primitive vector to the desired generator.

The exact replay enumerates all extensions of the forced pair. A pair of marks is read as the unordered type \(\{g,-g\}\) of its group difference. An involution or a repeated type is immediately rejected; these are exactly the forbidden ordered collisions. Remaining marks are added in a fixed total order *after removing the two forced marks from the candidate list*, so no mark preceding the forced \((1,0)\) is accidentally excluded. Neither noncyclic group has a full branch. This concerns abelian Sidon sets, not all possible degree-nine reflection charts.

```javascript

function search(A,B,k=9){
 const N=A*B, key=new Int8Array(N*N),id=(x,y)=>x*B+y,r=[0,B],cand=Array.from({length:N},(_,i)=>i).filter(i=>i!==0&&i!==B);
 for(let u=0;u<N;u++)for(let v=0;v<N;v++){const a=(Math.floor(u/B)-Math.floor(v/B)+A)%A,b=(u%B-v%B+B)%B;
  const p=id(a,b),q=id((A-a)%A,(B-b)%B);key[u*N+v]=p===q?-1:Math.min(p,q);}
 const used=new Uint8Array(N),ct=Array(k+1).fill(0),all=[];
 used[key[B]]=1;
 function go(y){const t=r.length;ct[t]++;if(t===k){all.push(r.slice());return;}
  for(let i=y;i<=cand.length-(k-t);i++){let v=cand[i],D=[],ok=true;
   for(const u of r){let c=key[u*N+v];if(c<0||used[c]){ok=false;break;}used[c]=1;D.push(c);}
   if(ok){r.push(v);go(i+1);r.pop();}
   for(const c of D)used[c]=0;
  }
 }
 go(0);return {A,B,ct,all};
}

for(const [A,B] of [[40,2],[20,4]]){
 const s=search(A,B);
 if(s.all.length)throw Error("unexpected noncyclic witness");
 console.log(A,B,s.ct);
}
// 40 2 [0,0,1,65,1786,23331,117929,125328,4514,0]
// 20 4 [0,0,1,65,1815,24590,124262,148775,7356,0]

```
