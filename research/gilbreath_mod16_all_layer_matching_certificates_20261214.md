# Minimum mod-16 sign certificates are bipartite matchings at every depth

This sharpens the [joint mod-16 gate witness](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md), in its independent frozen-sign model. No dyadic hypothesis or restriction to two selected layers is needed. Multiple named source rows may share the same physical signs.

Subtract the known flat answer and divide by 4 as in the source. Let the residual vector polynomial modulo 4 be
\[
F(m)=-\sum_g L_gm_g+2\sum_{g<h}Q_{gh}m_gm_h.
\]
Here g<h means that g is earlier than h in the backward cone; same-layer coefficients are zero. If g=(a,j), set p_g=binom(a,j). Write S_g for the vector of suffix sums of prescribed signed sources at g, before multiplying by p_g. Thus L_g=p_gS_g mod 4, and for g=(a,j)<h=(b,k) the vector Q_gh reduces p_g binom(b-a,k-j)S_h modulo 2.

## Exact offline answer for a specified board

Fix any sign board b. Let D contain the individually sensitive signs: g is in D iff changing only b_g changes the output vector. Equivalently the sensitivity is
\[
d_g=-L_g+2\sum_{h\ne g}Q_{gh}b_h \pmod 4
\]
up to the unit sign of the toggle; D is the set where this vector is nonzero. Let G be the undirected graph with edges Q_gh≠0, and retain only its vertices outside D. Then the smallest set of physical signs whose actual values certify F(b) has size
\[
|D|+\nu(G-D),
\]
where nu is maximum matching size.

First, every sensitive sign is mandatory, by toggling it alone. For the unread signs write z_g for toggling the actual b_g. The entire polynomial difference is then homogeneous: all its linear terms are zero and its pair coefficients are still 2Q_gh modulo 4, since sign changes of those coefficients are invisible. Therefore another set of reads succeeds iff it covers the remaining edges: leaving both endpoints unread witnesses a change by toggling precisely that pair.

The key is that G-D is **bipartite across all layers**, with left side p_g odd and right side p_g even. Indeed S_h must have an odd component whenever h is the later endpoint of an edge. If p_h were also odd, L_h would have an odd component, and its odd component cannot be canceled by the even correction in d_h. Then h would be in D. The earlier endpoint must have odd p_g because of the factor p_g in the edge. Now apply the bipartite matching/vertex-cover theorem. This also proves that the same bipartition holds as soon as just the odd-linear gates have been read, before any further signs are known.

This is offline certificate complexity: D depends on the complete board. There is also a valid query strategy not given that board in advance. Read all odd-linear gates, then read a minimum cover of the remaining bipartite graph, and finally read only unread signs with surviving nonzero unary corrections. Neither the strategy nor the formula asserts that independent toggles can be realized by actual prime cones.

## Computing the sensitivity without materializing coefficients

In the fully signed board use a forward and a backward pass through the cone: P_g(b) is the signed path sum from the apex up to, but excluding, gate g; S_g(b) is the vector of signed sourced path sums from after that gate down to the source. Both use the same signs from b. In the original transported value a toggle changes only paths through g, multiplies each such path by minus one, and acts on an even source. The difference is therefore plus or minus 4 P_g(b)S_g(b). So D can be computed modulo 4 in O(N^2) operations per marked output, not by forming the quadratic table. The graph afterward only needs bridges whose binomial is odd: at layer difference s there are 2^popcount(s) possible offsets per earlier gate, by Lucas. Summing over s<N gives at most O(N^(2+log_2 3)) candidate edges, since sum_{s<2^d}2^popcount(s)=3^d. Named suffix checks can then discard zero-vector candidates.

## Compare with XOR probes

After making the mandatory individual reads on a specified scalar-output board, the residual top bit, in toggle coordinates, is exactly x^T M y over F2, with M the rectangular matrix from the odd-prefix side to the even-prefix side. The polar form has rank 2 rank(M). In this residual problem the certificate *at the nominated board* costs rank(M) XOR reads: ask for the rank(M) independent components of x^T M, which are all zero there. It cannot cost less, because after k parity observations a leaf containing the nominated board is a linear subspace of codimension at most k in toggle coordinates. If the quadratic vanishes on it, polarization makes it isotropic, and the radical quotient has symplectic dimension 2 rank(M). This is a certificate cost, not worst-case adaptive evaluation. The associated worst-case evaluation uses the one additional read explained in [Euler's parity-probe result](https://github.com/eliottcassidy2000/abstract-structures/blob/561dc5233617a7a8c7e4f05e04e6f1e14c465c42/cards/marked-ray-escape/gilbreath-mod16-top-bit-quadratic-query-rank.md). Matching uses the support of M, whereas XOR certification uses its binary rank; that distinction is necessary.

## Exact numerical examples

Using the prime sign boards supplied in the source, counts (mandatory individual signs, residual maximum matching) are (4,0) and (4,0) for the depth-three full-source examples. The depth-seven named-source pair gives (12,2) and (14,1). Thus the minimal certificate sizes are 14 and 15 on those two boards, against 14 on the flat board of that source. This is a statement about certificates on actual input examples *within* the frozen-sign model. It is not a prime-admissible lower bound. The replay compares the matching formula to exhaustive certificates in 1,200 scalar and vector examples.

The reusable gluing rule is that the two directional classes emerge only after removing individually visible signs; a two-chart reading can then keep just a minimum cover of the cross-comparisons. It is a local digit result, not an absolute shtuka and not a bound on the prime-2 wall.

~~~js
const mod=(x,m)=>((x%m)+m)%m;
const bin=(a,b)=>{if(b<0||b>a)return 0;let z=1;for(let j=1;j<=b;j++)z=z*(a-j+1)/j;return z;};
function chart(W){
 const N=W[0].length-1,G=[],L=[],Q=[];
 const tail=(a,j,w)=>w.reduce((s,u,i)=>s+bin(N-a,i-j)*u,0);
 for(let a=0;a<N;a++)for(let j=0;j<=a;j++){
  const p=bin(a,j),l=W.map(w=>mod(p*tail(a,j,w),4)),row=[];
  for(let k=0;k<G.length;k++){
    let [b,i]=G[k];row[k]=W.map(w=>b<a?mod(bin(b,i)*bin(a-b,j-i)*tail(a,j,w),2):0);
  }G.push([a,j]);L.push(l);Q.push(row);
 }
 return [G,L,Q];
}
function evaluate(chart,B){
 const [G,L,Q]=chart,out=Array(L[0].length).fill(0);
 for(let j=0;j<G.length;j++)if(B>>j&1){
  L[j].forEach((v,k)=>out[k]-=v);
  for(let i=0;i<j;i++)if(B>>i&1)Q[j][i].forEach((v,k)=>out[k]+=2*v);
 }return out.map(v=>mod(v,4)).join();
}
function opt(chart,B){
 const [G,L,Q]=chart,N=G.length,base=evaluate(chart,B),P=G.map((_,i)=>evaluate(chart,B^(1<<i))!==base),mat=new Map(),q=(i,j)=>Q[Math.max(i,j)][Math.min(i,j)];
 for(let i=0;i<N;i++)if(!P[i]&&bin(...G[i])%2===1){
  const seen=new Set();
  function dfs(i){
   for(let j=0;j<N;j++)if(i!==j&&!P[j]&&bin(...G[j])%2===0&&!seen.has(j)&&q(i,j).some(Boolean)){
    seen.add(j);if(!mat.has(j)||dfs(mat.get(j))){mat.set(j,i);return true;}
   }return false;
  }
  dfs(i);
 }return [P.filter(Boolean).length,mat.size];
}
const fix=[
 [[5717,5737,5741,5743,5749],null],
 [[7741,7753,7757,7759,7789],null],
 [[941023,941027,941041,941093,941099,941117,941119,941123,941131],3],
 [[6037639,6037643,6037657,6037693,6037699,6037709,6037711,6037723,6037739],3]
];
function fixture(p,mark){
 let g=p.slice(1).map((x,i)=>(x-p[i])/2),N=g.length-1,B=0,rows=[],y=g;
 while(y.length>1){const d=y.slice(1).map((x,i)=>x-y[i]);rows.push(d);y=d.map(Math.abs);}
 let i=0;for(const row of rows.reverse())for(const v of row)if(v<0)B|=1<<i++;else i++;
 const C=chart([g.map((v,i)=>(mark===null||mark===i)?v*((N-i)%2?-1:1):0)]);
 const fixed=C[1].filter(g=>g.some(Boolean)).length;
 return [opt(C,B),opt(C,0),fixed];
}
console.log(fix.map(x=>fixture(...x)));
let n=0,seed=2531;const random=()=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>13);
for(let d=1;d<=4;d++)for(let j=0;j<20;j++){
 const C=chart(Array.from({length:1+j%3},()=>Array.from({length:d+1},()=>random()%11-5)));
 const m=C[0].length,V=1<<m,F=Array.from({length:V},(_,i)=>evaluate(C,i));
 for(let k=0;k<Math.min(V,25);k++){
  const board=random()%V;let best=m;
  for(let mask=0;mask<V;mask++){
   const size=mask.toString(2).replaceAll('0','').length;if(size>=best)continue;
   const un=V-1-mask;let a=un,good=true;
   while(a){if(F[board^a]!==F[board]){good=false;break;}a=(a-1)&un;}
   if(good)best=size;
  }
  if(opt(C,board).reduce((a,b)=>a+b,0)!==best)throw Error([d,j,board,best]);n++;
 }
}
console.log(n);
~~~
