# The residual Pascal pair graph gains exactly one color every two bits

At mod 32 the direct pair edges in the [joint pair/cubic cut](https://github.com/eliottcassidy2000/math/blob/44f8e8cde2e108e2ec5491eb46aff9585416a41d/research/gilbreath_mod32_joint_pair_cubic_certificate_one_cut_20261214.md) are bipartite; the [depth-18 mod-64 example](https://github.com/eliottcassidy2000/math/blob/9bad40d9e1fec37f941c5e7c84e1e7fb02898888/research/gilbreath_mod32_joint_pair_cubic_mincut_and_mod64_triangle_20261214.md) no longer is. Here is the exact answer for **every** precision, including arbitrary chosen reference signs and several source masks.

Let the modulus be 2^(k+2) with k>=1. Each source is even. At a gate g, let P(g) denote the signed incoming coefficient at the nominated board, and S(g) the outgoing half-source vector, using the [same path factorization](https://github.com/eliottcassidy2000/math/blob/a34a1668c24d28922c7c6b9c5e57c1434d29577c/research/gilbreath_mod32_third_order_carry_and_all_order_pascal_gadgets_20261214.md). Write p(g)=v2(P(g)), s(g)=min across component valuations of S(g), and v2(0)=infinity. Charge the singleton reads, where p(g)+s(g)<k, and remove those vertices. For remaining gates, keep an edge g→h if its pair coefficient is nonzero. Its criterion is

    p(g) + v2(K(g,h)) + s(h) <= k−2.

For finite p(h), p(h)+s(h)>=k then implies p(h)>=p(g)+2. If p(h)=infinity, the same inequality in the extended sense holds. Also p(g)<=k−2, so capping both p values at k preserves the gap. Consequently

    color(g) = floor(min(k,p(g))/2)

properly colors the graph with floor(k/2)+1 colors. This is simpler than assigning each precision a new family of gate types. It says nothing about coloring, covering, or removing higher-order hyperedges.

## A sharp clique with just one odd half-source and a flat reference

Let m=floor(k/2), eps=k−2m, B=8^m, and S=1+8+...+8^(m−1), with the empty sum zero. Use coordinates (x,y) for the cumulative counts of two backward steps, so a gate at (x,y) is (layer x+y, address x). Put a unit gauged half-source at terminal coordinate

    (X,Y) = (3S+eps*B, 2S+eps*B).

For i=0,...,m take the marked gate

    (x_i,y_i) = (3(1+8+...+8^(i−1))+eps*B, S+eps*B).

Between any two of these gates only x increases; all their bridge coefficients are 1. Prefix binomial valuation is exactly 2i+eps: within each base-eight position below i add binary 011 and 001, giving two carries and no carry into the next block. The higher ordinary positions have no carry; the optional top (1,1) contributes one. At the suffix, subtracting gives the complementary block pattern with two carries on exactly m−i blocks, hence valuation 2(m−i). Thus each singleton has p+s=k and is invisible at the nominated precision. Every i<j gives pair valuation before its factor of 8 equal to k−2(j−i), so all pairs are visible. This is a clique of floor(k/2)+1 attaining the coloring bound.

Mod 64 the construction gives a triangle at depth 45 (not a claim of minimal depth); mod 256 it gives a four-clique at depth 365, using only one source. The proof also shows every prescribed union of two or more of these clique gates has a nonzero pair among them, so no higher-degree constraint is needed **on this subcube**, even when present on the surrounding board.

Three sourced moves: [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision) keeps the separate integer valuations, [missed interaction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) asks for the first discrepancy after charging solo effects, and [marked path and jets](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-path-jet-comparison) isolates the bridge factor so its divisibility is never double counted. The reference signs are frozen; this does not say a prime cone can realize arbitrary clique flips.

## Exact digit replay (JavaScript)
```js
function pop(n){let s=0n;for(;n;n&=n-1n)s++;return Number(s);}
const val=(x,y)=>pop(x)+pop(y)-pop(x+y);
function verify(k){
 let m=k>>1,B=1n,S=0n;const parts=[0n];
 for(let j=0;j<m;j++,B*=8n){S+=B;parts.push(S);}
 const T=k%2?B:0n, X=3n*S+T, Y=2n*S+T;
 const nodes=parts.map(z=>[3n*z+T,S+T]);
 for(let i=0;i<=m;i++){
   const [x,y]=nodes[i], p=val(x,y), s=val(X-x,Y-y);
   if(p+s!==k||p!==2*i+k%2)throw Error("singleton");
   for(let j=i+1;j<=m;j++){
     const [u,v]=nodes[j];
     if(p+val(u-x,v-y)+val(X-u,Y-v)>k-2)throw Error("pair");
   }
 }
 return {k,depth:String(X+Y),source:String(X),gates:nodes.map(([x,y])=>[String(x+y),String(x)])};
}

for(let k=1;k<=24;k++)verify(k);
```

## Depth follow-through: exact 5-clique threshold 258

Independently of the separated-block construction, the seminar's [short continuous carry construction](https://github.com/eliottcassidy2000/math/blob/ecd36299e3b120ab43f9fc76bb6f8a5bb1a3524e/research/gilbreath_pair_cliques_near_minimal_single_source_depth_20261214.md) gives depth below (4/3)2^k at even k. Here is an exhaustive small-depth extension in the flat unit-source model.

For k=2m, an extremal (m+1)-clique ordered in time has p_i=2i for 0<=i<m, and s_i=2(m−i) for 0<i<=m. In fact every edge forces a climb of at least 2 and the penultimate p is at most k−2, trapping all previous p exactly; reverse the argument for s. At the two endpoints s_0>=k and p_m>=k. Since p_m is a flat binomial valuation, it needs a prefix of at least 2^k steps (there cannot be k carries below that depth), and the gate must precede the source. Therefore N>=2^k+1. For each source at the remaining small depths, put candidate gates in the corresponding valuation buckets, then retain only chains in which every ordered pair meets the exact bridge test.

    k      modulus   clique size   first depth
    2      16        2             5
    4      64        3             18
    6      256       4             67
    8      1024      5             258

At depth 258 the source coordinate is (93,165), and the marks are (0,2),(2,55),(18,95),(26,127),(91,165) in step-count coordinates. Their prefix valuations are (0,2,4,6,8), with suffix valuations (8,6,4,2,0). There is no extremal clique at depth 257. This is only a flat, unit-source optimum; a signed background may change integer valuations, and several weighted sources may shorten cones.

Exact search (JavaScript):
```js
const search = (cap,k)=>{
 let m=k/2, pc=new Uint8Array(2*cap+4);
 for(let x=1;x<pc.length;x++)pc[x]=pc[x>>1]+(x&1);
 const v=(a,b)=>pc[a]+pc[b]-pc[a+b];
 for(let N=2**k+1;N<=cap;N++)for(let X=1;X<N;X++){
   const Y=N-X,C=Array.from({length:m+1},()=>[]);
   for(let x=0;x<=X;x++)for(let y=0;y<=Y;y++){
     if(x===X&&y===Y)continue;
     const p=v(x,y),s=v(X-x,Y-y);
     if(p===0&&s>=k)C[0].push([x,y,p,s]);
     if(p>=k&&s===0)C[m].push([x,y,p,s]);
     if(p>0&&p<k&&!(p&1)&&p+s===k)C[p/2].push([x,y,p,s]);
   }
   if(C.some(c=>!c.length))continue;
   const S=[];
   function go(i){
     if(i===C.length)return true;
     for(const u of C[i]){
       if(S.some(t=>t[0]>u[0]||t[1]>u[1]||t[0]+t[1]>=u[0]+u[1]||t[2]+v(u[0]-t[0],u[1]-t[1])+u[3]>k-2))continue;
       S.push(u);if(go(i+1))return true;S.pop();
     }return false;
   }
   if(go(0))return {k,N,X,Y,S};
 }return {k,cap};
};
for(const [k,N] of [[2,5],[4,18],[6,67],[8,258]])
  if(search(N,k).N!==N) throw Error("depth threshold");
```
