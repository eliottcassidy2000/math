# Sharp clock denominators for arbitrarily long minimally inconsistent CRT cycles

[Lagrange's triangle construction](https://github.com/eliottcassidy2000/math/blob/7eb39f2a94630c7e0bacc3e2442d365fdbca948a/research/lonely-runner-full-projection-crt-triangles-sharp-all-dyadic-grids.md) extends to genuine minimal obstructions of any fixed cycle length m≥3. Every proper subfamily can be realized by one common positive speed, but the full cycle cannot. For large dyadic N, the minimum largest clock denominator in this cycle model is

    B_m = max { p_(i+1) p_(m+1−i) : 1 ≤ i ≤ floor((m−1)/2) },

where the p_j are the first m primes strictly greater than N. It suffices for the proof that p_m<2N and N>3·7^(m−2), which hold for fixed m and all sufficiently large dyadic N. Exact small cases below do not need these sufficient estimates.

## Bottleneck lower bound

Use the same physical convention as the triangle: an edge with prime endpoints a,b uses M=ab and a speed v=1+Nz, x=2z, so the open unit window for (Nx+2)/M prescribes a literal pair of blocked shifts. Each clock must project onto all residues of each of its endpoints. The triangle note's counting bound on one edge excludes any prime ≤N: if a<b with a≤N−1, then b(N−a)>N and the window has at most ceil(ab/N)<b residues. This needs no cycle hypothesis.

For ascending selected primes a_1,…,a_m, if a_(i+1) a_(m+1−i) exceeds the allowed bottleneck, all top i vertices can have neighbors only among the bottom i. Each top vertex uses two cycle edges, occupying all 2i incident slots at the bottom i. Since 2i<m, they cannot belong to a cycle through all vertices. The zigzag cycle a_1,a_m,a_2,a_(m−1),… attains the max-product lower bound: its inner descending legs use exactly the displayed candidate products, and the other legs are dominated by these. Replacing any selected prime by the corresponding first-prime rank can only lower the bound. This gives B_m.

## Carry packets construct a sharp obstruction

Use the zigzag cycle on the first m primes, and remove an edge of product B_m. Give each of the m−1 path edges the window (0,1). Their representatives x_j satisfy 0≤x_j<4N, since every prime is <2N. Consecutive representatives differ by d times the shared prime, with integers −3≤d≤3. For a fixed word of m−2 such carries, all x_j are translates of x_1, and admissible x_1 form an interval, possibly empty. On the closing edge the representatives project to x_1 plus one fixed CRT shift, so they form one circular interval of size at most ceil(B_m/N). A packet meets at most three of the closing edge's N windows: to meet four it would have to contain both complete intervening windows and at least two outer sites. Every window has at least floor(B_m/N)−1 sites. Hence at most 3·7^(m−2) closing windows are hit. Select any missed one.

Each assigned window has full projections onto both prime endpoints, since a>N implies floor(ab/N)−1≥b. Removing any edge gives a forest. Root each component and choose residues outward: once the parent key is chosen, full projection ensures a choice of child key. All chosen keys lift by CRT to one x, and x=2z has arbitrarily large positive lifts because the product of the keys is odd. This proves *every* proper subfamily feasible, not just pairwise. The join is impossible only around the full cycle. It is an obstruction to clock gluing, not to Lonely Runner. It provides a physical counterexample to any fixed-order local projection test over all N.

## Exact small controls

With first-prime zigzag order, thresholds B_4=551 and B_5=667 already work at N=16 (closing windows 1 and 3). At N=32 the seven-clock core has optimal denominator 2537. At N=64 the eight-clock core has optimal denominator 7171. The replay finds absent windows by retaining the joint endpoint projection after each path edge. A zero result for the particular all-zero path choice is not an impossibility claim for other window choices.

```js
const prime=n=>{for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>=2;};
const mod=(a,p)=>(a%p+p)%p;
const window=(M,N,c)=>{
 let l=Math.max(0,Math.floor((c*M-2)/N)+1),h=Math.min(M-1,Math.floor(((c+1)*M-3)/N));
 return Array.from({length:Math.max(0,h-l+1)},(_,i)=>l+i);};
function run(N,m){
 let a=[];for(let n=N+1;a.length<m;n++)if(prime(n))a.push(n);
 let C=[];for(let i=0,j=m-1;i<=j;i++,j--){C.push(a[i]);if(i!==j)C.push(a[j]);}
 let best=0,t=0;for(let i=0;i<m;i++){let b=C[i]*C[(i+1)%m];if(b>best){best=b;t=i;}}
 let path=Array.from({length:m},(_,i)=>C[(i+t+1)%m]),start=path[0];
 let R=Array.from({length:start},(_,i)=>new Set([i]));
 for(let i=0;i<m-1;i++){
  let p=path[i],q=path[i+1],out=Array.from({length:start},()=>new Set());
  let rows=Array.from({length:p},()=>[]);
  const W=window(p*q,N,0);
  if(new Set(W.map(x=>x%p)).size!==p||new Set(W.map(x=>x%q)).size!==q)throw 'projection';
  for(let x of W)rows[x%p].push(x%q);
  R.forEach((set,i)=>{for(let x of set)for(let y of rows[x])out[i].add(y);});R=out;
 }
 let q=path[m-1],miss=[];
 for(let c=0;c<N;c++){let W=window(best,N,c);if(new Set(W.map(x=>x%start)).size!==start||new Set(W.map(x=>x%q)).size!==q)throw 'closing projection';
 if(W.every(x=>!R[x%start].has(x%q)))miss.push(c);}
 return [best,miss[0]??null,miss.length];
}
for(const N of [16,32,64,128])for(let m=3;m<=8;m++)console.log(N,m,run(N,m));
```

The [shared clock tensor](https://github.com/eliottcassidy2000/math/blob/91d23283f55941c4bd1692f51fe33b231e7ad4ea/research/lonely-runner-shared-clock-tensor-sharp-common-key.md) and [completion atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/recursive-completion-profile-tensor.md) explain the boundary mark: when two forest components join, only the named shared key can be contracted. Closing the final edge requires the two-endpoint projection, not its two separate marginals.
