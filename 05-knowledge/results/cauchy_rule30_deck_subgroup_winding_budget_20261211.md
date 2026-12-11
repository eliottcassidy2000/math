# Exact deck-subgroup and winding-budget genus on Rule 30 covers

Fix odd width w≥5 and even base height h≥4 in the rectangular checkerboard convention. On an index-d sheared cover keep the checkerboard rotations outside all lifts of the distinguished column. Let G be the marked deck group, v the base time generator in G, r=ord(v), c=d/r. For a **specified** subgroup K≤G and budget B≥0, require a rotation invariant under K and at most B faces whose lifts to the universal lattice do not close. Define

    j = |K ∩ <v>|,    t = |K|/j,    m = hr/j,
    S = 0                                         if m ≡ 2 (mod 4),
        t min(c/t, floor(B/(2t)))                   if m ≡ 0 (mod 4).

Then the exact minimum orientable genus is

    1 + (w+1)hd/4 − S.

In particular a single handle is not always available: subgroup symmetry packages the gains into blocks of t handles, with 2t winding faces per block. This concerns lattice covers of the indicated checkerboard, not the differently defined odd shift in the base spatial identification, and not changes outside the lifted seam.

## Proof

Use the [first-return seam table and winding-free patch](https://github.com/eliottcassidy2000/math/blob/cb2cea6da5266cc5ee81ace731061d6269bfa177/05-knowledge/results/cauchy_rule30_one_column_all_even_genus_phase_defect_20261211.md), [Kaczynski's seam-orbit separation](https://github.com/eliottcassidy2000/math/blob/5bc8e061cf32365046eaeb69efe0bd26a7077850/05-knowledge/results/kaczynski_rule30_sheared_seam_optimal_genus_phases_20261211.md), and [Heraclitus's twisted deck phases](heraclitus_rule30_sheared_seam_twisted_deck_phases_20261211.md). The c independent rings are cosets of <v>, each of physical length n=hr. The stabilizer in K of each ring is K∩<v>, acting by translation by multiples of m. K-orbits of rings have cardinality t. A repair invariant under K is obtained by choosing an m-periodic rotation of one representative ring per orbit and translating it to the other rings. Consistency follows exactly from the m-periodicity; a choice of transport does not impose an additional condition.

There are (6w−14)hd/4 fixed outside squares. The winding-free two-row repair gives 3n seam faces on each ring and reaches the baseline genus 1+(w+1)hd/4. This repair is already invariant under every deck step because h is even. A ring that beats this baseline must contain windings: without winding, the long-loop faces number at most 2n, and every non-loop face is mixed and uses two of the 2n vertical segments. The lifted temporal shifts sum to zero on each ring, so a ring with windings has at least two. The known general upper bound on face count is 3n+2.

If m≡2 mod 4, the rotation descends to the length-m ring, which has at most 3m faces by the odd parity obstruction. Each base face lifts to at most j faces (the exact number for drift a·m is gcd(j,|a|)). So even a winding rotation cannot have more than 3mj=3n faces. If m≡0 mod 4, the period-four alternating optimum is permitted and gives exactly 3n+2 faces, including precisely two windings, at lengths m=4 and above. Because K acts transitively on a packet of t rings, having a winding on any of those rings spends at least 2t on that packet, and the biggest saving is t handles. Choose as many such packets as the budget permits and use the two-row local repair elsewhere. This simultaneously proves the lower bound and attains it.

The relevant statistic is the actual subgroup intersection, not just the order of the subgroup. For G=C₂×C₂, h=6 and fixed v≠0, both order-two subgroups have the same cardinality. For K=<v>, m=6 and no budget helps. For a transverse K, m=12 and t=2; four winding faces buy two handles but three buy none. With no budget restriction and m divisible by four, the known alternating-phase classification gives exactly 4^(c/t) labelled K-invariant minimizers. This is a marked count, not a count up to arbitrary deck relabeling.

## Archive transfers and their boundaries

- [March tournament anti-automorphism equivariance](https://github.com/eliottcassidy2000/math/commit/ac3461fc9d470e8a628fe6df7b1b1e48e8c4cebd): a sign on a stabilizer can forbid a supposedly invariant read. Here the switch under a time step acts on the two exact rotation phases; it is not a formula for tournament counts or path matrices.
- [August quadratic Keller cover](https://github.com/eliottcassidy2000/math/commit/167cb78bf4af4c090bcce6df1ac2b97e3ff): changing representatives does not remove a genuine covering index. Here the precise replacement is the cover degree j and the gcd rule for a face, not an algebraic identification of dynamical systems.
- [October decorated tournament stabilizer](https://github.com/eliottcassidy2000/math/commit/4600b6a22b0db8d61aa202e97f74e8402db0350a): keep the induced stabilizer and the transport on each block, rather than an aggregate group order. Here the four optimal rotation choices per ring are analogous to marked child colors in an ordinary A000568 decomposition. The exact carrier is K∩<v> acting on seam phases. There is no isomorphism of the metagraph with this surface problem, or implication for Pollock representations.

## Exact replay

The replay builds the contracted face permutation directly on group-element/row/dart triples and checks both the subgroup invariance of the constructed rotations and their face and winding counts. It tests all marked time generators and subgroups given by up to two generators in the displayed small groups.

~~~js

const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]],dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1],mod=(a,m)=>(a%m+m)%m;
function trace(p,a){let x=0,y=p,b=a,n=0;do{x+=dx[b];y+=dt[b];n++;b=(b+3)%6;if(!x)return [y-p,b,n];b=R[mod(x-(x>0?1:0),2)+2*mod(y,2)][b];if(n>50)throw Error("escape")}while(1);}
const P=Array.from({length:2},(_,p)=>Array.from({length:6},(_,a)=>trace(p,a)));

const X=[[2,5,4,0,1,3],[3,4,0,5,2,1],[1,5,4,0,3,2],[3,0,5,4,2,1]];
function faces(A){const h=A.length,S=[];let F=0, H={};for(let k=0;k<6*h;k++)if(!S[k]){let i=k,n=0;do{if(S[i])throw Error("perm");S[i]=1;let t=Math.floor(i/6),[d,b,l]=P[t%2][i%6];n+=l;t=mod(t+d,h);i=6*t+A[t][b]}while(i!==k);F++;H[n]=(H[n]||0)+1}return [F,H]}

const Y=[X[0],[4,0,3,5,2,1]];
function fixture(a,b,v,H0,h,B){
 const d=a*b, add=(x,y)=>(x%a+y%a)%a+a*((Math.floor(x/a)+Math.floor(y/a))%b);
 const subgroup=gs=>{const S=[0],Z=new Set(S);for(const x of S)for(const y of gs){const k=add(x,y);if(!Z.has(k)){Z.add(k);S.push(k)}}return S};
 const H=subgroup(H0), V=subgroup([v]), r=V.length, j=V.filter(g=>H.includes(g)).length, t=H.length/j, m=h*r/j, c=d/r;
 const marked=Array(d), want=m%4?0:Math.min(c/t,Math.floor(B/(2*t)));
 let blocks=0;
 for(let rep=0;rep<d;rep++)if(marked[rep]===undefined){
  const wind=blocks++<want;
  for(const k of V.keys())for(const u of H){const z=add(add(rep,V[k]),u), q=wind?(k*h)%4:-1;
   if(marked[z]!==undefined&&marked[z]!==q)throw Error("inconsistent transport");
   marked[z]=q;
  }
 }
 if(blocks!==c/t)throw Error("blocks");
 for(let g=0;g<d;g++)for(const u of H)if(marked[g]!==marked[add(g,u)])throw Error("subgroup invariance");
 const seen=new Uint8Array(d*h*6), id=(g,row,f)=>6*(g*h+row)+f;
 let count=0,winds=0,windSum=0;
 for(let x=0;x<d;x++)for(let y=0;y<h;y++)for(let f=0;f<6;f++){
  const s0=id(x,y,f); if(seen[s0])continue;
  let g=x,t0=y,f0=f,disp=0;
  do{
   const i=id(g,t0,f0);if(seen[i])throw Error("not perm");seen[i]=1;
   const [dt,k]=P[t0%2][f0];disp+=dt;t0+=dt;
   if(t0<0){g=add(g,V[r-1]);t0+=h}
   if(t0>=h){g=add(g,v);t0-=h}
   f0=(marked[g]<0?Y[t0%2]:X[(marked[g]+t0)%4])[k];
  }while(id(g,t0,f0)!==s0);
  if(disp){if(Math.abs(disp)!==h*r)throw Error("not unit wind");winds++}
  windSum+=disp;count++;
 }
 if(count!==3*h*d+2*t*want||winds!==2*t*want||windSum)throw Error(JSON.stringify({a,b,v,H0,h,B,count,winds,windSum,want,t}));
 return want*t;
}
function run(){
 if(fixture(2,2,1,[1],6,4)!==0||fixture(2,2,1,[2],6,4)!==2||fixture(2,2,1,[2],6,3)!==0)throw Error("Klein example");
 let cases=0;
 for(let a=1;a<=4;a++)for(let b=1;b<=4;b++)for(let v=0;v<a*b;v++)for(let g=0;g<a*b;g++)for(let z=g;z<a*b;z++){
  for(const h of [4,6,8,10])for(const B of [0,1,2,3,4,7,12]){
    fixture(a,b,v,[g,z],h,B);cases++;
  }
 }
 return cases;
}

console.log(run()); // 152600 cases
~~~
