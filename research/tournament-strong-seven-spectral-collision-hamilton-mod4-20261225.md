# Seven-vertex strong spectral collision that also flips Hamilton count modulo four

25 December 2026. Answers the [peer's six-site spectral collision and seven-site question](https://github.com/eliottcassidy2000/each-problem/commit/6669377d7cbccb1db7d25521652ee4d1b6ecc260). The stronger seven-site example already disagrees modulo 4 while preserving every shorter directed-cycle count.

Use the lexicographic pair mask convention i<j, bit 1 for i→j, i,j zero based. The two seven-vertex masks are **16912** and **525840**; their outgoing-neighborhood masks are respectively [32,33,67,7,15,28,59] and [32,97,3,7,79,28,45].

Both have sorted outdegrees (1,2,3,3,3,4,5), and both are strongly connected (each has a directed spanning cycle). Put A for the ordinary adjacency matrix and B=A−A^T. Direct exact traces and all-one moments give:
    tr A^k, k=1..7: 0,0,27,56,75,297,896
    tr B^k, k=1..7: 0,-42,0,486,0,-6090,0
    1^T B^k 1, k=0..7: 7,0,-40,0,408,0,-4648,0
Hence their common characteristic polynomials and marked resolvent are
    det(zI−A)=z^7−9z^4−14z^3−15z^2−9z−2,
    det(zI−B)=z^7+21z^5+99z^3+7z,
    1^T(zI−B)^(−1)1 = (7z^6+107z^4+261z^2+9)/(z^7+21z^5+99z^3+7z).
The ordinary marked resolvent is also equal by the rank-one formula 2A=B+J−I as in the earlier source.

Exact directed-cycle numbers c_3,c_4,c_5,c_6,c_7 are
    (9,14,15,13,4), (9,14,15,13,5).
Both have four unordered disjoint triangular cycle pairs; the number of disjoint (3,4)-cycle pairs is respectively 2 and 3. Thus the terminal ordinary determinant coefficient retains b_34−c_7=−2, losing the separate two counts. By the [Grinberg–Stanley odd-cycle-cover formula](https://arxiv.org/abs/2307.05569), the Hamilton counts are
    H=1+2(c_3+c_5+c_7)+4b_33=73,75.
This is a strictly stronger obstruction for the mod-4 switch program than the six-site 25/33 pair: equal complete spectra, sorted scores, both marked resolvents, and every proper single-cycle count no longer determine even H mod4.

## Finite replay

Generate ordinary classes up to six by extending every representative with all possible orientations to a new vertex, and adding all permutations of each new representative to the seen-mask set. This yields 1,1,2,4,12,56 representatives at sizes 1–6; the seen labeled-mask count at six is 32768. Extend all 56 by all 64 last-vertex incidence masks, producing 3584 candidates (2771 strong, with duplicates, not a count of classes). Group strong candidates by sorted outdegrees, first seven traces A and B, and first seven marked B moments. There were 228 joint signatures and at least 55 representative-versus-later comparisons with different H but identical c_3..c_6. These comparison counts are not counts of distinct unordered isomorphism pairs.

The following small replay needs no census; it independently verifies the exhibited pair by exact integer arithmetic:
~~~js
const n=7, boards=[[32,33,67,7,15,28,59],[32,97,3,7,79,28,45]];
for(const q of boards){
 const powers=skew=>{
  const A=q.map((v,i)=>q.map((_,j)=>i===j?0:(v>>j&1)?1:skew?-1:0));
  let U=A.map((_,i)=>A.map((_,j)=>+(i===j))),tr=[],mom=[n];
  for(let k=1;k<=n;k++){
   U=U.map(row=>row.map((_,j)=>row.reduce((s,w,l)=>s+w*A[l][j],0)));
   tr.push(U.reduce((s,r,i)=>s+r[i],0));mom.push(U.flat().reduce((s,v)=>s+v,0));
  }
  return {tr,mom};
 };
 let d=Array.from({length:1<<n},()=>new Int32Array(n));
 for(let i=0;i<n;i++)d[1<<i][i]=1;
 for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++)if(d[s][i])for(let t=q[i]&~s;t;t&=t-1){
  const b=t&-t;d[s|b][31-Math.clz32(b)]+=d[s][i];
 }
 let c=Array(n+1).fill(0),tri=[],four=[];
 for(let u=0;u<n;u++){
  function dfs(v,S,k){
   if(k>=3&&(q[v]>>u&1)){c[k]++;if(k===3)tri.push(S);if(k===4)four.push(S)}
   for(let w=q[v]&~S&~((1<<(u+1))-1);w;w&=w-1){
    const b=w&-w;dfs(31-Math.clz32(b),S|b,k+1);
   }
  }
  dfs(u,1<<u,1);
 }
 let b33=0,b34=0;
 for(let i=0;i<tri.length;i++){
  for(let j=i+1;j<tri.length;j++)if(!(tri[i]&tri[j]))b33++;
  for(const t of four)if(!(tri[i]&t))b34++;
 }
 console.log({A:powers(false),B:powers(true),c,b33,b34,H:d[(1<<n)-1].reduce((a,b)=>a+b,0)});
}
~~~

## Archive cross-reference

The [triangle/score identity](https://github.com/eliottcassidy2000/math/commit/12de24f9d0d44d083644bb8d4d8cb7e560ff475d) explains why triangle counts cannot discriminate; the [hidden-five-cycle read](https://github.com/eliottcassidy2000/math/commit/32312c00792a6b4c621f50ec6161cf0484992234) illustrates why proper-cycle counts supplement spectra; and the [projective deadline observer](https://github.com/eliottcassidy2000/math/commit/295ca4f8dd322402dbe2dfb2aaa589f2f8daa93b) retains the named support rather than a scalar mark. Here even all proper single-cycle counts miss the terminal 3+4 packing. No unrestricted Hamilton-count coverage claim is made.
