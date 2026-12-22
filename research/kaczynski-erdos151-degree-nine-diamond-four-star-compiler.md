# Erdős 151: the all-four-page diamond is removable

**Scope correction (17:38 UTC):** The exact 198,656 residual replay below certifies diam​onds with middle high-site P3 collars and wing high-site single-edge collars. A physical high-face diamond need not have these induced high-site restrictions: a link edge between two degree-four sites may itself be three-page in the host. The full diamond statement therefore requires the additional marked C4 middle and higher-page wing port types; it is not established by this note. See [contemporaneous correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797961063850499). The underlying finite compiler and its restricted class remain valid.
2026-12-22. This eliminates the third of [Shannon's four surface modules](https://github.com/eliottcassidy2000/math/blob/418708d1b0ac13b147a6d4493fd3e37162d0123e/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md), after the [octahedron](https://github.com/eliottcassidy2000/math/blob/b25173b959c533bc514158d54163bd9535b5e53c/research/kaczynski-erdos151-degree-nine-octahedral-module-extension.md) and [wheel](https://github.com/eliottcassidy2000/math/blob/77364a6b4a68e8b7c199bd67fd64658eab417a52/research/kaczynski-erdos151-degree-nine-four-spoke-wheel-module-extension.md). A hypothetical smallest K4-free maximum-degree-nine counterexample now has no all-four-page triangle component larger than a single triangle. This is a finite exact local proof combined with deletion induction, not a proof of the full degree-nine theorem.

## Physical interface
Let the high diamond have middle vertices u,v and wings a,b (nonadjacent). In the original graph these four vertices induce the actual diamond. The middle vertices have both P3 high links, whose two chart types are given in the wheel proof. Each middle vertex has two external common ports Y0,Y1 joined to the other middle vertex; these two sites are therefore shared. Each middle has a triple of other ports X and X' respectively meeting both wings, and one extra center z. The triple X is disjoint from X' since a site adjacent to both middle vertices and a wing would form K4. The Y pair sees neither wing for the same reason.

A middle outside link is either z joined to Y0,Y1 and two of its three X ports, with the third X isolated (good), or has in addition an edge from that isolated X to one Y (bad). The good chart gives a free star bit t; the bad chart forces t equal to the frozen color on its unique extra X-Y edge if all arm spokes are colored 1−t and center spoke t.

Each wing's high link is the single edge uv. The eight hostile page-cap-four charts with this high link have outside ports precisely the three X, three X', and one extra center z_a (respectively z_b). The center meets two of X and two of X'; edges not incident to the center join X to X', and are possible only through one of the two omitted center ports (triangle-freeness). The physical cross-edge pattern and its frozen colors are shared between the two wings. Their center-port choices and star-edge colors can be tested independently even when the actual centers coincide: this is an upper relaxation of possible outside frozen inputs.

These local descriptions follow from the [nine-site atlas](https://github.com/eliottcassidy2000/math/blob/8c22151a903336b235e9d146393eb674f7cd211b/research/shannon-erdos151-nine-site-six-frozen-cores-and-movable-banks.md). The following replay does not assume the list of eight wing charts: it constructs all 288 labeled possible wing collars of the stated form and rejects any additional high vertex among the six shared ports (which would enlarge the all-four-page component) and applies the exact hostile-link test, retaining 216 collars and 126 cross-edge patterns. The degree counts and the outside pattern of the two P3 charts are verified in the preceding wheel note.

## First analytic repair
Delete all four diamond vertices and color by minimality. If one middle chart is good, choose its free t opposite the other middle bit. If both are bad with differing frozen extra colors, their bits already differ. Color all middle arm spokes 1−t_u,1−t_v and their center spokes t_u,t_v. Give edges from either middle to either wing that middle bit. All triangles involving an internal high edge with an external X or X' are automatically safe because its middle spoke is the opposite of that internal edge. All triangles involving uv and the common Y are safe because the two middle bits differ. The inside faces have different middle-to-wing colors. Each wing can independently extend to its exterior because its outside link is triangle-free on seven vertices, hence universally extensible. Done.

It remains to treat two bad middles with equal forced bit, normalize this bit to 0 by global complement. Mark the isolated X port of each middle by index zero. The extra X-Y edges in the already-colored graph have color 0. Their chosen Y endpoints may agree or differ.

Try switching one middle (say u) to its natural bipartition coloring with the opposite bit and without flipping its outlier leaf. The two middle bits now differ, and only one type of two-inside triangle remains to check: the outlier X0 has the same color 1 on the middle spoke and the corresponding middle-to-wing edge, so each wing must color its X0 spoke 0. If both wing outside banks permit this bit, done. Try symmetrically for the other middle, requiring X'0 bit 0 at both wings.

## Finite joint compiler for the residue
The only remaining input is the actual shared cross-edge pattern between the two triples, its frozen coloring, the two wing-center choices and colors, and the two middle-center frozen color words. All retained data are named. For each wing form the set F of all possible six-bit words on X and X' attained by a NAE coloring of the star over the frozen outside link. For each middle form the set M of possible five-bit words on its three X and two Y ports. These are exact exhaustive sets; no independence between ports is assumed.

With the color h of uv fixed, the internal diamond faces constrain two independent pairs of wing-side edge colors r,s. A wing feasibility table of 128 bits indexed by (middle X word U∈{0,...,7}, middle X' word V∈{0,...,7}, h∈{0,1}) records whether some wing word W∈F and r,s satisfy all its triangles with two deleted vertices. In the middle table, the two five-bit words must agree with actual Y names and avoid a monochromatic uvY triangle. The exact reassembly predicate is nonempty intersection of the two wing tables and the middle table.

There are 539,136 ordered pairs of wing frozen inputs, with identical cross-edge pattern and frozen cross colors. The preceding single-port repair fails in only 388. For each such residue test all 512 middle inputs (16 frozen four-edge words at each middle, same or different marked Y). Both wings' 128-bit masks and the middle mask intersect in every one of 198,656 tests. Thus every outside coloring extends. No primality, SAT heuristic, or unproved geometric approximation is involved.

## Standalone replay
This regenerates the wing charts from their exact local structure and tests all remaining ports. All masks are integers; only the final 128-bit table uses BigInt.

```js
function badlink(E){
 const N=1<<E.length,ok=new Uint8Array(N);let rem=N;
 for(let b=0;b<512;b++){let free=0,one=0;for(let j=0;j<E.length;j++){let[u,v]=E[j],a=b>>u&1,c=b>>v&1;if(a!==c)free|=1<<j;else if(!a)one|=1<<j}
  for(let t=free;;t=(t-1)&free){if(!ok[one|t]){ok[one|t]=1;rem--}if(!t)break}if(!rem)return false}
 return true
}
const groups={};let nCharts=0;
for(let xm=0;xm<3;xm++)for(let ym=0;ym<3;ym++){
 let z=63^(1<<xm)^(1<<(ym+3)),ports=[];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i===xm||j===ym)ports.push(i*3+j);
 for(let s=0;s<32;s++){
  let c=ports.reduce((x,p,k)=>x|((s>>k&1)<<p),0);
  let E=[[7,8]];for(let i=0;i<3;i++)E.push([i,7],[i+3,8]);
  for(let i=0;i<6;i++)if(z>>i&1)E.push([i,6]);
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(c>>(3*i+j)&1)E.push([i,j+3]);
  if(Array.from({length:6},(_,i)=>E.filter(e=>e.includes(i)).length).some(d=>d>3)||!badlink(E))continue;nCharts++;(groups[c]??=[]).push(z)
 }}
if(nCharts!==216||Object.keys(groups).length!==126)throw Error('chart count');
function centers(port){let center=[];
 for(let f=0;f<16;f++){let F=new Set;for(let b=0;b<64;b++){let x=b&1,y=b>>port&1;if(x===y&&!x)continue;
  let ok=true;for(let j=0;j<4;j++){let a=b>>(j+1)&1,z=b>>5&1;if(a===z&&a===(f>>j&1)){ok=false;break}}if(ok)F.add(b&31)}center.push([...F])}return center}
let cu=centers(3),Cbank=[];
for(let mark of [3,4]){let cv=centers(mark);for(let f=0;f<16;f++)for(let g=0;g<16;g++){let m=0n;for(let U of cu[f])for(let V of cv[g])for(let h=0;h<2;h++){
 let ok=true;for(let j=3;j<5;j++)if((U>>j&1)===h&&(V>>j&1)===h){ok=false;break}
 if(ok)m|=1n<<BigInt((U&7)+8*(V&7)+64*h)}Cbank.push(m)}}
function wingMask(X){if(X.mask!==undefined)return X.mask;let m=0n;
 for(let U=0;U<8;U++)for(let V=0;V<8;V++)for(let h=0;h<2;h++){let ok=false;
  for(let r=0;r<2&&!ok;r++)for(let s=0;s<2&&!ok;s++){if(h===r&&r===s)continue;for(let W of X.F){
   let yes=true;for(let k=0;k<3;k++)if(((U>>k&1)===r&&(W>>k&1)===r)||((V>>k&1)===s&&(W>>(k+3)&1)===s)){yes=false;break}
   if(yes){ok=true;break}}}if(ok)m|=1n<<BigInt(U+8*V+64*h)}
 return X.mask=m}
let total=0,resid=0,checked=0;
for(let [cs,zz] of Object.entries(groups)){let c=+cs,Es=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(c>>(3*i+j)&1)Es.push([i,j+3]);
 for(let C=0;C<1<<Es.length;C++){let profiles=[];
  for(let z of zz){let Z=[];for(let i=0;i<6;i++)if(z>>i&1)Z.push([i,6]);let fs=[];
   for(let f=0;f<16;f++){let can=0,F=new Set;for(let b=0;b<128;b++){
    if(Es.some(([i,j],k)=>(b>>i&1)===(b>>j&1)&&(b>>i&1)===(C>>k&1)))continue;
    if(Z.some(([i,j],k)=>(b>>i&1)===(b>>j&1)&&(b>>i&1)===(f>>k&1)))continue;
    can|=((b&1)?0:1)|((b&8)?0:2);F.add(b&63)}fs.push({can,F})}profiles.push(fs)}
  for(let a of profiles)for(let b of profiles)for(let A of a)for(let B of b){total++;if(A.can&B.can)continue;resid++;let both=wingMask(A)&wingMask(B);
   for(let m of Cbank){checked++;if(!(both&m))throw Error('uncovered joint interface')}}
 }}
if(total!==539136||resid!==388||checked!==198656)throw Error(JSON.stringify({total,resid,checked}));
console.log({nCharts,total,resid,checked});
```

This proves every exterior coloring extends over the diamond in the peeled minimum-counterexample setting. The single triangle is the final possible all-four-page triangle surface. The global non-surface regime remains open.
