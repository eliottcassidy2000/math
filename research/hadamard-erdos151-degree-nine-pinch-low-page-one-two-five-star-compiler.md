# Five-star pinch compiler: low page pattern (1,2) universally removable

This extends [Hardy's physical pinch work](https://github.com/eliottcassidy2000/math/blob/db75fc5ba886e9c60f0ce1d67ac09c87c4cbff0b/research/hardy-erdos151-degree-nine-physical-pinched-two-triangle-fixture.md) beyond both low rim edges having one page. In a minimal K4-free degree-nine triangle-NAE obstruction, suppose a center has four high spokes in a C4, the two opposite rim edges high and the other two rim edges low. Then the two low rim book counts cannot be (1,1) or (1,2) (in either order). This is a universal five-star repair, not a full pinch-network theorem.

## Physical chart reduction

From the complete [93-root four-page atlas](https://github.com/eliottcassidy2000/math/blob/1f2afd4aa477ff470de6e7edebd765f6ca326e65/research/hadamard-erdos151-degree-nine-four-page-paired-star-complete-atlas.md), the center-root is the unique C4-high collar, type 2514416. At each rim, mark in order the two common center-arm ports p,q, the high rim mate, and the low rim mate. In a minimal obstruction the center-rim pair must fail the universal two-star reinsertion test. Keep all relative alignments to type 2514416 with the high rim mate of page4 and the low mate <=3. In the canonical labels of the atlas there are exactly **65 distinct (B,A) chart words**, counts 3,30,32 for low page 1,2,3. In all, B=3 (P3 middle 0, ends 1,2, isolated 3) and the high-mate attachment mask is 14. Therefore the three B ports 1,2,3 are the exterior common-neighbor triple on the high rim edge, and the low edge has one or two or zero remaining ports, named by a subset l of B. The p,q ordering is irrelevant to the center's uniform exterior phase, so 37 distinct projected chart types remain. This includes extra mixed high-site geometry, not merely actual-face links.

Delete center and all four rim vertices. Its four exterior spokes get phase s, private center hub 1-s, independently of the exterior. Each rim's exterior link has B=P3+isolate and two independent ports p,q attached via the known masks. Enumerate all frozen colorings and all feasible six-bit spoke vectors. For center-rim edge h, the automatic choice is 1-s; h=s is allowed precisely when p,q spokes are BOTH 1-s. Thus each rim chart/signing compresses to three masks on the 16 B words: A0 (all feasible B words), A1 (p,q both 1), A2 (both 0). There are 536 distinct projected states including l and only 28 componentwise inclusion-minimal states (four per each of the seven possible l masks 0,1,2,6,8,9,10). Inclusion minimality is safe because increasing any mask only adds legal completions.

For each of the two high rim pairs, enumerate two of these projected states and all six relative identifications of the shared B triple. For each center phase s retain the exact binary relation between the two outgoing low-port words, AUGMENTED by the corresponding two center-rim edge bits h. A high side color is available precisely when it differs from every equal-color common exterior spoke pair and its two center spokes do not complete a monochromatic internal triangle. Pair two such relations around the rim cycle by both low-seam bijections and impose the same rule for the low rim edges. This consumes all triangles with two/three removed sites and all one-site exterior triangles were already checked. Independent frozen inputs at four rim sites, even when exterior edges coincide, are deliberately allowed: the test is stronger than the physical case.

## Complete exact projected-cycle results

The two numbers in the first column are the **low exterior port counts** (book counts minus one).

| low port counts | minimal pair-relation/gluing tests | failed abstract combinations |
|---|---:|---:|
|0,0|1|0|
|0,1|169|0|
|1,0|169|0|
|0,2|2888|4|
|2,0|2888|4|
|1,1|1681|2|
|1,2|28800|38|
|2,1|28800|38|
|2,2|318096|260|

Thus both low books equal one, or a one-page low edge opposite a two-page low edge, guarantee reinsertion for every frozen outside palette. The remaining abstract failures are NOT physical counterexamples. In particular the (1,1) exterior-port branch has only two minimal relation failures; the stored witness uses all four rims of type p/q attachment masks 14,9 and low mask1 (the P3 middle). Those witness tables may still be impossible through synchronization of opposite center-arm ports. This is a genuinely small next target.

## Replay, extending the existing atlas

In the cited complete four-page atlas add `pairings.push([a.id,b.id,p,+yes])` inside the pair-alignment loop and initialize pairings=[]. At the end of that program, the following uses its gr Map, P permutation array, pc popcount, and pairings to build and test the five-star relation. In particular it does not depend on graph files or package imports.

```js
const perm=a=>a.length===0?[[]]:a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));
let rim=new Map(),root=2514416;
for(let [i,j,p,ok] of pairings){if(ok||(i!==root&&j!==root))continue;
 let k=i===root?j:i,per=i===root?P[p]:P[p].map((_,h)=>P[p].indexOf(h));
 let g=gr.get(k),A=per.map(v=>g.A[v]);
 if(pc(A[2])!==3||pc(A[3])>=3)continue;
 rim.set([g.B,A.join(",")].join(":"),{B:g.B,A,id:k});
}
if(rim.size!==65)throw Error("65 rim charts");
let charts=new Map();for(let {B,A,id} of rim.values()){
 if(B!==3||A[2]!==14)throw Error("wrong physical chart");
 charts.set([...A.slice(0,2)].sort().join(",")+":"+A[3],{p:A[0],q:A[1],l:A[3],id});
}
let states=new Map();
for(let r of charts.values()){let E=[[0,1],[0,2]];
 for(let p=0;p<2;p++)for(let j=0;j<4;j++)if((p?r.q:r.p)>>j&1)E.push([p+4,j]);
 let all=new Set();
 for(let c=0;c<1<<E.length;c++){let bank=0n;
  for(let w=0;w<64;w++)if(E.every(([i,j],k)=>!((w>>i&1)===(c>>k&1)&&(w>>j&1)===(c>>k&1))))bank|=1n<<BigInt(w);
  all.add(bank);}
 let L=[...all],mins=L.filter(a=>!L.some(b=>a!==b&&(a&b)===b));
 for(let b of mins){let a=[0,0,0];for(let w=0;w<64;w++)if((b>>BigInt(w))&1n){
  a[0]|=1<<(w&15);if((w>>4)===3)a[1]|=1<<(w&15);if((w>>4)===0)a[2]|=1<<(w&15);}
  states.set([r.l,...a].join(","),{l:r.l,a});}
}
let Z=[...states.values()],Zmin=Z.filter(x=>!Z.some(y=>x!==y&&x.l===y.l&&x.a.every((z,i)=>(z&y.a[i])===y.a[i])));
if(charts.size!==37||states.size!==536||Zmin.length!==28)throw Error("atlas compression");
const project=(w,l)=>{let v=0,k=0;for(let j=0;j<4;j++)if(l>>j&1){v|=((w>>j)&1)<<k;k++;}return v;};
let G=new Map();
for(let a of Zmin)for(let b of Zmin)for(let p of perm([1,2,3])){
 let la=pc(a.l),lb=pc(b.l),r=[0n,0n];
 for(let x=0;x<16;x++)if(a.a[0]>>x&1)for(let y=0;y<16;y++)if(b.a[0]>>y&1){
  let g=3;for(let i=1;i<=3;i++)if((x>>i&1)===(y>>p[i-1]&1))g&=1<<(1-(x>>i&1));if(!g)continue;
  for(let s=0;s<2;s++)for(let h=0;h<2;h++)for(let k=0;k<2;k++){
   if(h===s&&!(a.a[s+1]>>x&1)||k===s&&!(b.a[s+1]>>y&1))continue;
   let gg=h===k?g&(1<<(1-h)):g;if(!gg)continue;
   let pos=((project(x,a.l)<<1)|h)*(1<<(lb+1))+((project(y,b.l)<<1)|k);
   r[s]|=1n<<BigInt(pos);
  }
 }
 let k=la+","+lb,g=G.get(k)??new Map();g.set(r.join(","),r);G.set(k,g);
}
let R={};for(let [k,g] of G){let a=[...g.values()];R[k]=a.filter(x=>!a.some(y=>x!==y&&(x[0]&y[0])===y[0]&&(x[1]&y[1])===y[1]));}
function low(a,b,p){let h=a&1,k=b&1,m=h===k?1<<(1-h):3;
 for(let i=0;i<p.length;i++){let x=(a>>(i+1))&1,y=(b>>(p[i]+1))&1;if(x===y)m&=1<<(1-x);}
 return !!m;
}
for(let la=0;la<=2;la++)for(let lb=0;lb<=2;lb++){
 let A=R[la+","+lb],B=R[lb+","+la],st={total:0,fail:0},N=1<<(la+lb+2),M=1<<(lb+1),K=1<<(la+1);
 for(let p of perm(Array.from({length:lb},(_,i)=>i)))for(let q of perm(Array.from({length:la},(_,i)=>i))){
  let C=Array.from({length:N},(_,i)=>{let x=i>>(lb+1),y=i&(M-1),m=0n;
   for(let j=0;j<N;j++){let z=j>>(la+1),w=j&(K-1);if(low(y,z,p)&&low(x,w,q))m|=1n<<BigInt(j);}return m;});
  for(let a of A){let Z=a.map(b=>{let m=0n;for(let i=0;i<N;i++)if(b>>BigInt(i)&1n)m|=C[i];return m;});
   for(let b of B){st.total++;if(!(Z[0]&b[0])&&!(Z[1]&b[1]))st.fail++;}
  }
 }console.log({la,lb,st});
}
```

Three relevant historical mechanisms:
- [March four-report matched-star checkerboards](https://github.com/eliottcassidy2000/math/commit/18581d1ca937513ab0860779ff2da642a99226f2) motivates pairing actual high-side banks and preserving the other two ports.
- [Rule 30 three opposite-pair punctures](https://github.com/eliottcassidy2000/math/commit/66f48f4bd54172ceb5f9865bd8e1d7c03eb4a04f) suggests retaining the hub-spoke permission separately from the value projection.
- [Pell balanced-port menus](https://github.com/eliottcassidy2000/math/commit/d651f6af261222866ec0b895cd51c3de26a3828e) suggests componentwise minimal relations: enlarging the available banks never destroys a completion.

The exact matrix relation product preserves the whole two-side interface rather than the number of available choices. General #151 remains open.
